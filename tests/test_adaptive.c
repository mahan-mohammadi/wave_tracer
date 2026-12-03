#include "wr_test.h"
#include "wr_render.h"
#include <stdlib.h>
#include <string.h>
int main(void) {
 char err[256]; wr_scene s; wr_render r;
 CHECK(wr_render_load("scenes/double_slit.scene",&s,&r,err,sizeof err));
 r.wave.nu=32; r.wave.nv=16; r.spectral_mode=1;
 CHECK(wr_render_build_wave(&s,&r,err,sizeof err));
 size_t n=(size_t)r.wave.nu*r.wave.nv*r.wave.spectral_lines;
 float *ref=malloc(n*sizeof(float)); CHECK(ref!=NULL); if(!ref)return 1;
 memcpy(ref,r.wave.spectral,n*sizeof(float)); r.adaptive_tol=.005;
 CHECK(wr_render_build_wave(&s,&r,err,sizeof err));
 double maxerr=0,peak=0; for(size_t i=0;i<n;i++){peak=fmax(peak,ref[i]);maxerr=fmax(maxerr,fabs(ref[i]-r.wave.spectral[i]));}
 printf("adaptive small grid: %zu / %d exact, global peak-normalized max error %.8g\n",r.wave_evaluations,r.wave.nu*r.wave.nv,maxerr/peak);
 CHECK(r.wave_evaluations<=512); CHECK(maxerr/peak<.03);
 CHECK(wr_wave_cache_save(&r,"build/adaptive-test.cache"));
 CHECK(wr_wave_cache_load(&r,"build/adaptive-test.cache"));
 r.adaptive_tol=.01; CHECK(!wr_wave_cache_load(&r,"build/adaptive-test.cache"));
 r.adaptive_tol=0; CHECK(!wr_wave_cache_load(&r,"build/adaptive-test.cache"));
 remove("build/adaptive-test.cache"); free(ref);wr_render_free(&r);wr_scene_free(&s); TEST_REPORT("adaptive");
}
