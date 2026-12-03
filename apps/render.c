/* Unified renderer CLI; see usage below. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include "wr_render.h"
#include "wr_optics.h"

int main(int argc, char **argv)
{
    if (argc < 3) { fprintf(stderr, "usage: %s scene out.ppm [--spp N] [--size W H] [--exposure X] [--depth N] [--cache FILE] [--integrator rgb|spectral] [--wave cached|direct|adaptive] [--cache-step METRES] [--wave-tol FRACTION] [--view PX PY PZ TX TY TZ VFOV_DEG]\n", argv[0]); return 2; }
    char err[256]; wr_scene s; wr_render r;
    if (!wr_render_load(argv[1], &s, &r, err, sizeof err)) { fprintf(stderr, "scene error: %s\n", err); return 1; }
    int W = 0, H = 0, adaptive=0; double tol=.005; const char *cachef = NULL;
    double view[7]={0}; int have_view=0;
    for (int i = 3; i < argc; i++) {
        if (!strcmp(argv[i], "--spp") && i + 1 < argc) r.spp = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--size") && i + 2 < argc) { W = atoi(argv[++i]); H = atoi(argv[++i]); }
        else if (!strcmp(argv[i], "--exposure") && i + 1 < argc) r.exposure = atof(argv[++i]);
        else if (!strcmp(argv[i], "--integrator") && i+1<argc) { const char *m=argv[++i]; if(!strcmp(m,"spectral")) r.spectral_mode=1; else if(!strcmp(m,"rgb")) r.spectral_mode=0; else { fprintf(stderr,"integrator must be rgb or spectral\n"); return 2; } }
        else if (!strcmp(argv[i], "--wave") && i+1<argc) { const char *m=argv[++i]; if(!strcmp(m,"direct")) {r.direct_wave=1;adaptive=0;} else if(!strcmp(m,"cached")) {r.direct_wave=0;adaptive=0;} else if(!strcmp(m,"adaptive")) {r.direct_wave=0;adaptive=1;} else { fprintf(stderr,"wave mode must be cached, direct or adaptive\n"); return 2; } }
        else if (!strcmp(argv[i], "--wave-tol") && i+1<argc) tol=atof(argv[++i]);
        else if (!strcmp(argv[i], "--cache-step") && i+1<argc) { double step=atof(argv[++i]); double nu=ceil(2*r.wave.hu/step),nv=ceil(2*r.wave.hv/step); if(!r.have_wave || !(step>0) || !isfinite(step) || !(nu>=2 && nv>=1 && nu*nv<=4e6)) { fprintf(stderr,"invalid cache step\n"); return 2; } r.wave.step=step; r.wave.nu=(int)nu; r.wave.nv=(int)nv; }
        else if (!strcmp(argv[i], "--cache") && i + 1 < argc) cachef = argv[++i];
        else if (!strcmp(argv[i], "--view") && i+7<argc) {
            for(int j=0;j<7;j++){char *end;view[j]=strtod(argv[++i],&end);if(*end||!isfinite(view[j])){fprintf(stderr,"invalid view parameter\n");return 2;}} have_view=1;
        }
        else if (!strcmp(argv[i], "--depth") && i + 1 < argc) r.depth = atoi(argv[++i]);
        else { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; }
    }
    if(!isfinite(tol) || tol<=0 || tol>1) {fprintf(stderr,"invalid wave tolerance\n");return 2;}
    r.adaptive_tol=adaptive?tol:0;
    if (!s.has_camera || r.spp<1 || r.depth<1 || W<0 || H<0 || ((W==0)!=(H==0)) || !isfinite(r.exposure) || r.exposure<=0) { fprintf(stderr,"invalid camera or render settings\n"); return 2; }
    if (W > 0 && s.has_camera) { double ar = (double)W / H; s.camera.width = W; s.camera.height = H; (void)ar; s.camera.tan_half_h = s.camera.tan_half_v * ar; }
    if(have_view && !wr_camera_pinhole(&s.camera,wr_v3(view[0],view[1],view[2]),wr_v3(view[3],view[4],view[5]),wr_v3(0,1,0),view[6]*WR_PI/180,s.camera.width,s.camera.height)) {fprintf(stderr,"invalid view camera\n");return 2;}
    double t0 = omp_get_wtime();
    if (r.direct_wave) cachef=NULL;
    if (r.have_wave && cachef && wr_wave_cache_load(&r, cachef)) printf("wave cache loaded from %s (peak luminance %.3g W/m^2)\n", cachef, r.wave.peak_Y);
    else if (r.have_wave) {
        if (!wr_render_build_wave(&s, &r, err, sizeof err)) { fprintf(stderr, "wave error: %s\n", err); return 1; }
        if (cachef && !wr_wave_cache_save(&r, cachef)) fprintf(stderr,"warning: cannot save wave cache %s\n",cachef);
        if(adaptive) printf("adaptive exact evaluations %zu / %zu\n",r.wave_evaluations,(size_t)r.wave.nu*r.wave.nv);
        if(r.direct_wave) printf("direct wave evaluation enabled\n");
        else printf("wave cache %dx%d, peak luminance %.3g W/m^2, %.1f s\n", r.wave.nu, r.wave.nv, r.wave.peak_Y, omp_get_wtime()-t0);
    }
    int w = s.camera.width, h = s.camera.height;
    double *rgb = malloc((size_t)w * h * 3 * sizeof *rgb);
    if (!rgb) { fprintf(stderr,"out of memory\n"); return 1; }
    t0 = omp_get_wtime();
    if (!wr_render_image(&s, &r, rgb, err, sizeof err)) { fprintf(stderr, "render error: %s\n", err); return 1; }
    printf("rendered %dx%d at %d spp in %.1f s\n", w, h, r.spp, omp_get_wtime()-t0);
    if (!wr_render_write_ppm(rgb, w, h, r.exposure, argv[2])) { fprintf(stderr, "cannot write %s\n", argv[2]); return 1; }
    free(rgb); wr_render_free(&r); wr_scene_free(&s);
    return 0;
}
