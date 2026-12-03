/* Phase 8G: compare full scene transport to independent analytic references.
 * Run from repository root (the tests load the supplied scene files). */
#include "wr_test.h"
#include "wr_render.h"
#include "wr_film.h"
#include "wr_optics.h"
#include <string.h>
#include <stdlib.h>

static int open_exp(const char *name,wr_scene *s,wr_render *r){
 char path[256],err[256]; snprintf(path,sizeof path,"scenes/experiments/%s.scene",name);
 if(!wr_render_load(path,s,r,err,sizeof err)){fprintf(stderr,"%s: %s\n",name,err);return 0;}
 r->direct_wave=1; return 1;
}
static int build(const wr_scene *s,wr_render *r){char err[256]; if(!wr_render_build_wave(s,r,err,sizeof err)){fprintf(stderr,"%s\n",err);return 0;}return 1;}
static double sinc(double x){return fabs(x)<1e-10?1:sin(x)/x;}
/* Disk Fourier transform integrated by Simpson on x=radius*sin(t).
 * Unlike the renderer, it uses no triangle meshes or Kirchhoff patches. */
static double disk(double kx,double rad){double s=0;int n=2048;for(int j=0;j<=n;j++){double t=-WR_PI/2+WR_PI*j/n,c=cos(t);s+=(j==0||j==n?1:j%2?4:2)*2*rad*rad*c*c*cos(kx*rad*sin(t));}return s*WR_PI/(3*n);}
static int aperture(const char *name,int n,double a,double d,double b,double xmax,int circle){
 wr_scene s; wr_render r; if(!open_exp(name,&s,&r))return 0; if(!build(&s,&r))return 0;
 const wr_light *light=&s.lights[r.wave.light]; double worst=0,wm=0;
 for(int l=0;l<r.nlines;l++){
  double lambda=light->spectrum.lambda[l],A=wr_light_line_amplitude(light,l),peak=0,se=0,me=0;
  for(int j=0;j<=120;j++){
   double x=(j-60)*xmax/60,z=.3,dist=hypot(z,x),q=WR_TWO_PI*x/(lambda*dist),F;
   if(circle)F=disk(q,a/2);else {double ss=0;for(int k=0;k<n;k++)ss+=cos(q*(k-(n-1)*.5)*d);F=a*b*sinc(q*a/2)*ss;}
   /* Far-field obliquity and distance, amplitude normalization matched to incident plane wave. */
   double ref=pow(A*F*(1+z/dist)/(2*lambda*dist),2);
   double got=wr_cabs2(wr_render_visible_field(&s,&r,&r.lines[l],wr_v3(x,0,z)));
   double e=fabs(ref-got);peak=fmax(peak,ref);se+=e*e;me=fmax(me,e);
  }
  double rms=sqrt(se/121)/peak;worst=fmax(worst,rms);wm=fmax(wm,me/peak);
  CHECK(peak>0);CHECK(rms<.018);CHECK(me/peak<.06);
 }
 printf("%-20s full-scene absolute intensity, peak-normalized RMS %.6g, max %.6g (%d lines)\n",name,worst,wm,r.nlines);
 wr_render_free(&r);wr_scene_free(&s);return 1;
}
static wr_vec3 rp(wr_vec3 p,wr_vec3 c,wr_vec3 n){return wr_v3_madd(p,n,-2*wr_v3_dot(wr_v3_sub(p,c),n));}
static void reflect(wr_light *l,wr_vec3 c,wr_vec3 n){l->pos=rp(l->pos,c,n);l->dir=wr_v3_madd(l->dir,n,-2*wr_v3_dot(l->dir,n));}
static void interferometer(const char *name,int mach){
 wr_scene s;wr_render r;if(!open_exp(name,&s,&r)){CHECK(0);return;}if(!build(&s,&r)){CHECK(0);return;}
 enum{N=81};wr_cplx full[N],armA[N],armB[N];wr_vec3 pts[N];
 double peak=0;for(int i=0;i<N;i++){pts[i]=wr_v3_madd(r.wave.center,r.wave.u,(i-(N-1)/2)*.000005);full[i]=wr_render_visible_field(&s,&r,&r.lines[0],pts[i]);peak=fmax(peak,wr_cabs2(full[i]));}
 CHECK(peak>.1);size_t cnt=0;for(size_t g=0;g<r.lines[0].n;g++)if(r.lines[0].g[g].final)cnt+=r.lines[0].g[g].n;CHECK(cnt>0);
 double power=r.lines[0].ledger.in;wr_tledger led=r.lines[0].ledger;
 double bal=fabs(power-led.escaped-led.absorbed-led.absorber-led.pruned-led.cut-led.mismatch)/power;CHECK(bal<1e-9);
 int a=wr_scene_find_object(&s,"mirrorA"),b=wr_scene_find_object(&s,"mirrorB"),blk=s.objects[r.wave.screen_obj].material;
 int ma=s.objects[a].material,mb=s.objects[b].material;
 s.objects[b].material=blk;if(!build(&s,&r)){CHECK(0);return;}
 for(int i=0;i<N;i++)armA[i]=wr_render_visible_field(&s,&r,&r.lines[0],pts[i]);
 s.objects[b].material=mb;s.objects[a].material=blk;if(!build(&s,&r)){CHECK(0);return;}
 for(int i=0;i<N;i++)armB[i]=wr_render_visible_field(&s,&r,&r.lines[0],pts[i]);
 s.objects[a].material=ma;
 /* Independent unfolded Gaussian beam reference, with actual path transforms.
  * Intermediate tube propagation neglects a small amount of diffraction. */
 double L=.0015,alpha=.0025;wr_vec3 zero=wr_v3(0,0,0),nbs=wr_v3_normalize(wr_v3(-1,0,1));
 wr_light la=s.lights[r.wave.light],lb=la;
 reflect(&la,zero,nbs);
 if(mach){reflect(&la,wr_v3(0,0,L),nbs);wr_vec3 n=wr_v3(-sin(WR_PI/4+alpha),0,cos(WR_PI/4+alpha));reflect(&lb,wr_v3(L,0,0),n);reflect(&lb,wr_v3(L,0,L),nbs);}
 else {reflect(&la,wr_v3(0,0,L),wr_v3(0,0,-1));reflect(&lb,wr_v3(L,0,0),wr_v3(-cos(alpha),0,-sin(alpha)));reflect(&lb,zero,nbs);}
 double coh=0,refpeak=0,se=0,cmin=0,cmax=0,ap=0,bp=0;
 for(int i=0;i<N;i++){
  wr_cplx a1=armA[i],b1=armB[i],sum=wr_cadd(a1,b1);coh=fmax(coh,wr_cabs(wr_csub(sum,full[i]))/sqrt(peak));
  double cross=wr_cabs2(full[i])-wr_cabs2(a1)-wr_cabs2(b1);cmin=fmin(cmin,cross);cmax=fmax(cmax,cross);ap=fmax(ap,wr_cabs2(a1));bp=fmax(bp,wr_cabs2(b1));
  wr_cplx ref=wr_cscale(wr_cadd(wr_light_field(&la,pts[i],0),wr_light_field(&lb,pts[i],0)),.5);double I=wr_cabs2(ref);refpeak=fmax(refpeak,I);se+=pow(I-wr_cabs2(full[i]),2);
 }
 double rms=sqrt(se/N)/refpeak;
 printf("%-20s %zu final patches, ledger %.3g, superposition %.3g, signed cross term [%g,%g], unfolded Gaussian RMS %.6g\n",name,cnt,bal,coh,cmin,cmax,rms);
 CHECK(ap>.05&&bp>.05);CHECK(coh<1e-8);CHECK(cmin<-.02&&cmax>.02);CHECK(rms<.12);
 wr_render_free(&r);wr_scene_free(&s);
}
int main(void){
 CHECK(aperture("single_slit",1,20e-6,0,100e-6,.015,0));
 CHECK(aperture("triple_slit",3,20e-6,100e-6,100e-6,.015,0));
 CHECK(aperture("diffraction_grating",7,8e-6,40e-6,100e-6,.018,0));
 CHECK(aperture("circular_aperture",1,50e-6,0,0,.012,1));
 interferometer("michelson",0);interferometer("mach_zehnder",1);
 double worst=0,errbare=0;
 for(int i=0;i<=20;i++)for(int j=0;j<=10;j++){
  double lambda=(400+15*i)*1e-9,d=(100+40*j)*1e-9;
  double R=wr_film_reflectance_angle(1.38,2.4,d,lambda,1),R0=wr_layer_reflectance(wr_layer_airy(1,1.38,2.4,d,lambda));worst=fmax(worst,fabs(R-R0));
  double c=.05+.95*j/10,t=sqrt(1-(1-c*c)/(2.4*2.4));double rs=(c-2.4*t)/(c+2.4*t),rp=(2.4*c-t)/(2.4*c+t);double rb=(rs*rs+rp*rp)*.5;
  errbare=fmax(errbare,fabs(wr_film_reflectance_angle(1.38,2.4,0,lambda,c)-rb));double v=wr_film_reflectance_angle(1.38,2.4,d,lambda,c);CHECK(isfinite(v)&&v>=0&&v<=1);
 }
 printf("thin film: normal-incidence Airy max error %.3g; zero-thickness oblique Fresnel max error %.3g\n",worst,errbare);CHECK(worst<1e-12);CHECK(errbare<1e-12);
 TEST_REPORT("experiments");
}
