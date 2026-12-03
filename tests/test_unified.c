#include "wr_test.h"
#include "wr_render.h"
#include "wr_optics.h"
#include <stdlib.h>
#include <string.h>
static int parse(const char *txt,wr_scene *s,wr_render *r){char e[256]; int ok=wr_render_parse(txt,".",s,r,e,sizeof e); if(!ok) fprintf(stderr,"%s\n",e);return ok;}
int main(void){
    wr_scene s; wr_render r;
    const char *empty="material blk absorber\nplane recv material blk point 0 0 1 normal 0 0 -1\npbr recv diffuse 1 1 1\n";
    const char *blocked="material blk absorber\nplane recv material blk point 0 0 1 normal 0 0 -1\nsphere block material blk center 0 0 0.5 radius 0.1\npbr recv diffuse 1 1 1\n";
    wr_source q[2]={{.pos={0,0,0},.m={0,0,1},.s={0,0,1},.area=1e-8,.u={1,0}}, {.pos={0,0,0},.m={0,0,1},.s={0,0,1},.area=1e-8,.u={1,0}}};
    wr_tgroup g={.src=q,.n=2,.final=1,.medium=0,.k=WR_TWO_PI/500e-9}; wr_transport t={.g=&g,.n=1};
    wr_vec3 p=wr_v3(0,0,1); CHECK(parse(empty,&s,&r));
    wr_cplx a=wr_render_visible_field(&s,&r,&t,p), b=wr_transport_field(&t,0,p,NULL);
    CHECK(wr_cabs2(a)>0); CHECK_NEAR(wr_cabs2(a),wr_cabs2(b),1e-14);
    q[1].u=wr_c(-1,0); CHECK_NEAR(wr_cabs2(wr_render_visible_field(&s,&r,&t,p)),0,1e-20); q[1].u=wr_c(1,0);
    wr_render_free(&r);wr_scene_free(&s); CHECK(parse(blocked,&s,&r)); CHECK_NEAR(wr_cabs2(wr_render_visible_field(&s,&r,&t,p)),0,1e-20);wr_render_free(&r);wr_scene_free(&s);
    /* Near planar rectangular emitter: independent numerical quadrature of radiance. */
    const char *lamp="material blk absorber\nplane floor material blk point 0 0 0 normal 0 1 0\nmesh lamp material blk box -0.5 1 -0.5 0.5 1.01 0.5\npbr floor diffuse 0.6 0.6 0.6\npbr lamp emissive 10 10 10\ndepth 2\n";
    CHECK(parse(lamp,&s,&r)); CHECK(r.nlamps==1);
    unsigned long long rng=17; double acc=0,ref=0; int N=200000,M=300;
    for(int i=0;i<N;i++) acc+=wr_render_radiance(&s,&r,wr_ray_make(wr_v3(.8,.5,0),wr_v3(-.8,-.5,0)),&rng).x/N;
    for(int j=0;j<M;j++)for(int i=0;i<M;i++){double x=(i+.5)/M-.5,z=(j+.5)/M-.5;ref+=6/(WR_PI*pow(1+x*x+z*z,2)*M*M);}
    printf("mesh lamp MIS: %.8g vs quadrature %.8g, rel error %.4g\n",acc,ref,fabs(acc/ref-1)); CHECK(fabs(acc/ref-1)<.025);
    wr_render_free(&r);wr_scene_free(&s);
    /* The original scene is loaded with a tiny diagnostic cache, then compare the same sample directly. */
    char err[256]; CHECK(wr_render_load("scenes/double_slit.scene",&s,&r,err,sizeof err));
    r.wave.nu=9;r.wave.nv=3; CHECK(wr_render_build_wave(&s,&r,err,sizeof err));
    wr_vec3 c,d; CHECK(wr_render_wave_at(&s,&r,r.wave.center,&c));r.direct_wave=1;CHECK(wr_render_wave_at(&s,&r,r.wave.center,&d));
    printf("original scene center cache/direct: %.8g %.8g / %.8g %.8g\n",c.x,c.y,d.x,d.y);
    CHECK(c.y>0);CHECK_NEAR(c.y,d.y,1e-6*fmax(1,d.y));
    printf("source positions shared across spectral lines: %d\n",r.shared_visibility);
    CHECK(r.shared_visibility); r.shared_visibility=0; wr_vec3 slow; CHECK(wr_render_wave_at(&s,&r,r.wave.center,&slow));
    CHECK_NEAR(slow.x,d.x,1e-12*fmax(1,d.x)); CHECK_NEAR(slow.y,d.y,1e-12*fmax(1,d.y)); CHECK_NEAR(slow.z,d.z,1e-12*fmax(1,d.z));r.direct_wave=0;
    CHECK(wr_wave_cache_save(&r,"build/unified-test.cache")); CHECK(wr_wave_cache_load(&r,"build/unified-test.cache"));r.cache_key^=1; CHECK(!wr_wave_cache_load(&r,"build/unified-test.cache")); remove("build/unified-test.cache");
    wr_render_free(&r);wr_scene_free(&s);
    TEST_REPORT("unified");
}
