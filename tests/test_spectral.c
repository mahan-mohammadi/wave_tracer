#include "wr_test.h"
#include "wr_render.h"
#include <stdlib.h>
#include <omp.h>
#include <string.h>
int main(void) {
    char err[256]; wr_scene s; wr_render r;
    for(int i=400;i<=700;i++) {
        double l=i*1e-9;
        CHECK_NEAR(wr_rgb_spectrum(wr_v3(.4,.4,.4),l),.4,1e-12);
        double v=wr_rgb_spectrum(wr_v3(.2,.8,.5),l); CHECK(v>=.2-1e-12 && v<=.8+1e-12);
    }
    CHECK_NEAR(wr_rgb_spectrum(wr_v3(.2,.8,.5),460e-9),.5,1e-12);
    CHECK_NEAR(wr_rgb_spectrum(wr_v3(.2,.8,.5),550e-9),.8,1e-12);
    CHECK_NEAR(wr_rgb_spectrum(wr_v3(.2,.8,.5),610e-9),.2,1e-12);
    const char *txt="camera pinhole position 0 0 0 look_at 0 0 1 up 0 1 0 vfov_deg 20 size 1 1\nsky 0.3 0.6 0.9\n";
    CHECK(wr_render_parse(txt,".",&s,&r,err,sizeof err));
    r.spectral_mode=1;r.spp=200000; double rgb[3],rgb2[3];
    CHECK(wr_render_image(&s,&r,rgb,err,sizeof err));
    double X=0,Y=0,Z=0,norm=0;
    for(int i=0;i<30000;i++){double l=(400+(i+.5)*.01)*1e-9,x,y,z;wr_cie_xyz(l,&x,&y,&z);double v=wr_rgb_spectrum(r.sky,l);X+=v*x;Y+=v*y;Z+=v*z;norm+=y;}
    wr_vec3 ref=wr_xyz_to_srgb_linear(X/norm,Y/norm,Z/norm);
    printf("spectral sky MC %.6f %.6f %.6f vs quadrature %.6f %.6f %.6f\n",rgb[0],rgb[1],rgb[2],ref.x,ref.y,ref.z);
    CHECK_NEAR(rgb[0],ref.x,.012);CHECK_NEAR(rgb[1],ref.y,.012);CHECK_NEAR(rgb[2],ref.z,.012);
    wr_render_free(&r);wr_scene_free(&s);
    CHECK(wr_render_load("scenes/double_slit.scene",&s,&r,err,sizeof err));
    r.wave.nu=9;r.wave.nv=3;r.spectral_mode=1; CHECK(wr_render_build_wave(&s,&r,err,sizeof err));
    double maxerr=0;
    for(int l=0;l<r.nlines;l++){double a,b;r.direct_wave=0;CHECK(wr_wave_line_at(&s,&r,r.wave.center,l,&a));r.direct_wave=1;CHECK(wr_wave_line_at(&s,&r,r.wave.center,l,&b));CHECK_NEAR(a,b,1e-6*fmax(1,b));maxerr=fmax(maxerr,fabs(a-b));}
    printf("spectral line cache/direct maximum absolute difference %.9g\n",maxerr);
    r.direct_wave=0; CHECK(wr_wave_cache_save(&r,"build/spectral-test.cache"));
    double a,b;CHECK(wr_wave_line_at(&s,&r,r.wave.center,0,&a));CHECK(wr_wave_cache_load(&r,"build/spectral-test.cache"));CHECK(wr_wave_line_at(&s,&r,r.wave.center,0,&b));CHECK_NEAR(a,b,1e-12);
    remove("build/spectral-test.cache");
    /* Thread-count reproducibility on actual scene. */
    s.camera.width=8;s.camera.height=5;r.spp=16;r.depth=3;double im1[120],im2[120];omp_set_num_threads(1);CHECK(wr_render_image(&s,&r,im1,err,sizeof err));omp_set_num_threads(4);CHECK(wr_render_image(&s,&r,im2,err,sizeof err));CHECK(memcmp(im1,im2,sizeof im1)==0);
    for(int i=0;i<120;i++) CHECK(isfinite(im1[i]));
    (void)rgb2;wr_render_free(&r);wr_scene_free(&s); TEST_REPORT("spectral");
}
