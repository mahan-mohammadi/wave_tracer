/* Independent separable Fresnel reference, finite rectangular apertures.
 * Compare absolute intensity, not separately normalized curves. */
#include "wr_test.h"
#include "wr_kirchhoff.h"
#include "wr_optics.h"
#include <stdlib.h>
static wr_cplx integral(double x,double c,double a,double l,double z) {
    double re=0,im=0; int n=8192;
    for(int j=0;j<=n;j++) { double q=c-a/2+a*j/n, phase=WR_PI*(x-q)*(x-q)/(l*z); double w=j==0||j==n?1:j%2?4:2; re+=w*cos(phase); im+=w*sin(phase); }
    return wr_c(re*a/(3*n),im*a/(3*n));
}
int main(void) {
    const double l=550e-9,z=.5,a=.0003,b=.002,d=.0015;
    double prev=1e9;
    for(int n=8;n<=64;n*=2) {
        int ny=n,nz=4*n; size_t count=2*(size_t)ny*nz;
        wr_source *s=calloc(count,sizeof *s); if(!s)return 2;
        size_t j=0;
        for(int side=-1;side<=1;side+=2)for(int iy=0;iy<ny;iy++)for(int iz=0;iz<nz;iz++) {
            s[j++]=(wr_source){.pos=wr_v3(side*d/2-a/2+(iy+.5)*a/ny,-b/2+(iz+.5)*b/nz,0),.m=wr_v3(0,0,1),.s=wr_v3(0,0,1),.area=a*b/(ny*nz),.u=wr_c(1,0)};
        }
        double sum=0,peak=0,maxerr=0;
        for(int i=0;i<=120;i++) {
            double x=(i-60)*.000025;
            wr_cplx u=wr_cadd(integral(x,-d/2,a,l,z),integral(x,d/2,a,l,z));
            double ref=wr_cabs2(wr_cmul(u,integral(0,0,b,l,z)))/(l*z*l*z);
            double got=wr_cabs2(wr_kirchhoff_point(s,count,wr_v3(x,0,z),WR_TWO_PI/l,NULL));
            double e=fabs(ref-got); sum+=e*e; peak=fmax(peak,ref); maxerr=fmax(maxerr,e);
        }
        double rms=sqrt(sum/121)/peak; printf("near field %zu patches: normalized RMS %.9g max %.9g\n",count,rms,maxerr/peak); CHECK(rms<prev); prev=rms; free(s);
    }
    CHECK(prev<.001); TEST_REPORT("nearfield");
}
