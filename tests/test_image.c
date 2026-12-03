/* Validation: camera images on a measurement screen (Phase 5f; include/wr_image.h).
 *
 * 1. Geometry: pixel centres, footprint areas and the tiling of the screen (orthographic and pinhole), invalid pixels, rejected input.
 * 2. Detector model: a pixel averages INTENSITY over its footprint. For I = 1 + cos(2 pi x / P) and a pixel of width w the exact
 *    pixel value is 1 + sinc(w/P) cos(2 pi x_c / P); nsub = 1 gives the point sample, nsub = 64 the box average. No fringe code.
 * 3. Energy: the integral of I over the image of a Gaussian beam (exact source field) equals pi w(z)^2 A^2 / 2.
 * 4. Scene: the double slit of test_transport.c (two openings, plane wave) seen by an orthographic camera on a screen 0.5 m
 *    behind it, against the separable Fresnel quadrature averaged over each pixel footprint with a fine grid.
 * 5. Near-field: a mirror lit by a 60 um Gaussian beam, image of the reflected beam 20 um above it by the receiver-local
 *    transport, against the exact image beam averaged over each pixel.
 * 6. PPM output (header, size, values) and thread independence of the image.
 */
#define _XOPEN_SOURCE 700
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include "wr_test.h"
#include "wr_image.h"
#include "wr_optics.h"

static const double LAM = 0.5e-6;

/* ---- callbacks for the analytic tests ---- */
static int cb_linear(void *u, const wr_vec3 *p, size_t n, double *I, char *e, size_t el)
{ (void)u; (void)e; (void)el; for (size_t i = 0; i < n; i++) I[i] = 10.0 + 1e3 * p[i].x + 2e3 * p[i].y; return 1; }
static int cb_one(void *u, const wr_vec3 *p, size_t n, double *I, char *e, size_t el)
{ (void)u; (void)p; (void)e; (void)el; for (size_t i = 0; i < n; i++) I[i] = 1.0; return 1; }
static int cb_fringe(void *u, const wr_vec3 *p, size_t n, double *I, char *e, size_t el)
{ double P = *(double *)u; (void)e; (void)el; for (size_t i = 0; i < n; i++) I[i] = 1.0 + cos(WR_TWO_PI * p[i].x / P); return 1; }
static int cb_gauss(void *u, const wr_vec3 *p, size_t n, double *I, char *e, size_t el)
{ const wr_light *l = u; (void)e; (void)el; for (size_t i = 0; i < n; i++) I[i] = wr_cabs2(wr_light_field(l, p[i], 0)); return 1; }
static int cb_fail(void *u, const wr_vec3 *p, size_t n, double *I, char *e, size_t el)
{ (void)u; (void)p; (void)n; (void)I; snprintf(e, el, "boom"); return 0; }
static int cb_neg(void *u, const wr_vec3 *p, size_t n, double *I, char *e, size_t el)
{ (void)u; (void)p; (void)e; (void)el; for (size_t i = 0; i < n; i++) I[i] = -1.0; return 1; }

static double sinc(double u) { return u == 0.0 ? 1.0 : sin(WR_PI * u) / (WR_PI * u); }

/* ---- scene helpers (as in test_transport.c) ---- */
static void rect_mesh(wr_mesh *m, double x0, double x1, double y0, double y1, double z, int nx, int ny)
{
    m->nv = (size_t)(nx + 1) * (ny + 1); m->nt = (size_t)nx * ny * 2;
    m->v = malloc(m->nv * sizeof *m->v); m->idx = malloc(3 * m->nt * sizeof *m->idx);
    for (int j = 0; j <= ny; j++)
        for (int i = 0; i <= nx; i++)
            m->v[(size_t)j * (nx + 1) + i] = wr_v3(x0 + (x1 - x0) * i / nx, y0 + (y1 - y0) * j / ny, z);
    size_t t = 0;
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) {
            uint32_t a = (uint32_t)(j * (nx + 1) + i), b = a + 1, c = b + (uint32_t)(nx + 1), d = a + (uint32_t)(nx + 1);
            m->idx[3 * t] = a; m->idx[3 * t + 1] = b; m->idx[3 * t + 2] = c; t++;
            m->idx[3 * t] = a; m->idx[3 * t + 1] = c; m->idx[3 * t + 2] = d; t++;
        }
}
static int mat(wr_scene *s, wr_material m) { char e[100]; return wr_scene_add_material(s, &m, e, sizeof e); }

static wr_cplx fres1d(double x, double a, double k, double z, double lam)
{
    const int n = 2000; double h = a / n; wr_cplx s = wr_c(0, 0);
    for (int i = 0; i <= n; i++) {
        double xp = -a / 2 + i * h, w = (i == 0 || i == n) ? 1.0 : ((i & 1) ? 4.0 : 2.0);
        s = wr_cadd(s, wr_cscale(wr_cexp_i(k * (x - xp) * (x - xp) / (2 * z)), w));
    }
    return wr_cmul(wr_cscale(s, h / 3.0), wr_cscale(wr_cexp_i(-WR_PI / 4), 1.0 / sqrt(lam * z)));
}

int main(void)
{
    char err[300];

    /* ===== 1. geometry ===== */
    {
        const int W = 8, H = 4; const double p = 50e-6;
        wr_camera c;
        CHECK(wr_camera_orthographic(&c, wr_v3(0, 0, 1), wr_v3(0, 0, 0), wr_v3(0, 1, 0), p * H, W, H));
        wr_screen sc = wr_screen_make(wr_v3(0, 0, 0), wr_v3(0, 0, 2.0));      /* non-unit normal is normalised */
        wr_image im;
        CHECK(wr_image_render(&im, &c, &sc, 1, cb_linear, NULL, err, sizeof err));
        double e_val = 0, e_area = 0;
        for (int j = 0; j < H; j++)
            for (int i = 0; i < W; i++) {
                double xc = (i + 0.5 - 0.5 * W) * p, yc = (0.5 * H - j - 0.5) * p;
                e_val = fmax(e_val, fabs(im.I[j * W + i] - (10.0 + 1e3 * xc + 2e3 * yc)));
                e_area = fmax(e_area, fabs(im.area[j * W + i] - p * p) / (p * p));
            }
        printf("image: orthographic %dx%d, pixel %.0f um: pixel-centre mapping error %.1e (linear field, exact), area error %.1e\n", W, H, p * 1e6, e_val, e_area);
        CHECK(e_val < 1e-12 && e_area < 1e-12 && im.n_invalid == 0);
        wr_image_free(&im);
        CHECK(wr_image_render(&im, &c, &sc, 3, cb_one, NULL, err, sizeof err));
        CHECK_NEAR(im.integral, W * H * p * p, 1e-18); CHECK_NEAR(im.min, 1.0, 1e-15); CHECK_NEAR(im.max, 1.0, 1e-15);
        wr_image_free(&im);

        /* pinhole facing the screen: the pixel quadrilaterals tile the screen rectangle exactly */
        const double D = 0.4, vf = 2.0 * atan(0.7e-3 / D);
        wr_camera pc;
        CHECK(wr_camera_pinhole(&pc, wr_v3(0, 0, 0.5), wr_v3(0, 0, 0.1), wr_v3(0, 1, 0), vf, 24, 16));
        wr_screen sp = wr_screen_make(wr_v3(0, 0, 0.1), wr_v3(0, 0, 1));
        CHECK(wr_image_render(&im, &pc, &sp, 2, cb_one, NULL, err, sizeof err));
        double want = 4.0 * D * D * pc.tan_half_v * pc.tan_half_h;
        double amin = INFINITY, amax = 0;
        for (int i = 0; i < 24 * 16; i++) { amin = fmin(amin, im.area[i]); amax = fmax(amax, im.area[i]); }
        printf("image: pinhole, sum of pixel areas %.9e m^2 vs rectangle 4 D^2 tan_h tan_v = %.9e (rel. %.1e); pixel area varies %.1e relative\n",
               im.integral, want, fabs(im.integral / want - 1.0), amax / amin - 1.0);
        CHECK(fabs(im.integral / want - 1.0) < 1e-12 && amax > amin);
        wr_image_free(&im);

        /* a screen the rays never meet (parallel to the view direction) and the rejected inputs */
        wr_screen par = wr_screen_make(wr_v3(0, 0, 0), wr_v3(1, 0, 0));
        CHECK(wr_image_render(&im, &c, &par, 1, cb_one, NULL, err, sizeof err));
        CHECK(im.n_invalid == W * H && im.integral == 0.0);
        wr_image_free(&im);
        wr_screen behind = wr_screen_make(wr_v3(0, 0, 5), wr_v3(0, 0, 1));
        CHECK(wr_image_render(&im, &c, &behind, 1, cb_one, NULL, err, sizeof err) && im.n_invalid == W * H);
        wr_image_free(&im);
        wr_camera tl;
        CHECK(wr_camera_thin_lens(&tl, wr_v3(0, 0, 1), wr_v3(0, 0, 0), wr_v3(0, 1, 0), 0.1, 1e-3, 1.0, 8, 4));
        CHECK(!wr_image_render(&im, &tl, &sc, 1, cb_one, NULL, err, sizeof err));
        printf("image: thin lens with aperture rejected: \"%s\"\n", err);
        CHECK(!wr_image_render(&im, &c, &sc, 0, cb_one, NULL, err, sizeof err));
        CHECK(!wr_image_render(&im, &c, &sc, 1, cb_fail, NULL, err, sizeof err) && strstr(err, "boom"));
        CHECK(!wr_image_render(&im, &c, &sc, 1, cb_neg, NULL, err, sizeof err));
    }

    /* ===== 2. the detector averages intensity over the pixel ===== */
    {
        const int W = 16; const double w = 0.25e-3, P = 1.0e-3;
        wr_camera c; wr_image a, b;
        CHECK(wr_camera_orthographic(&c, wr_v3(0, 0, 1), wr_v3(0, 0, 0), wr_v3(0, 1, 0), w, W, 1));
        wr_screen sc = wr_screen_make(wr_v3(0, 0, 0), wr_v3(0, 0, 1));
        double Pp = P;
        CHECK(wr_image_render(&a, &c, &sc, 1, cb_fringe, &Pp, err, sizeof err));
        CHECK(wr_image_render(&b, &c, &sc, 64, cb_fringe, &Pp, err, sizeof err));
        double e1 = 0, e64 = 0, d = 0, vamp = 0;
        for (int i = 0; i < W; i++) {
            double xc = (i + 0.5 - 0.5 * W) * w;
            double box = 1.0 + sinc(w / P) * cos(WR_TWO_PI * xc / P), pt = 1.0 + cos(WR_TWO_PI * xc / P);
            e1 = fmax(e1, fabs(a.I[i] - pt)); e64 = fmax(e64, fabs(b.I[i] - box)); d = fmax(d, fabs(box - pt));
        }
        /* contrast from the image alone: neighbouring pixels are a quarter period apart (w = P/4), so (I_i - 1, I_i+1 - 1) =
         * V (cos phi, -sin phi) and the amplitude is sqrt of the sum of squares; the mean level of the image is 1 */
        for (int i = 0; i + 1 < W; i++) vamp += sqrt(pow(b.I[i] - 1.0, 2.0) + pow(b.I[i + 1] - 1.0, 2.0));
        double V = vamp / (W - 1);
        printf("image: fringes P = %.2f mm seen by %.2f mm pixels: nsub 1 vs point sample %.1e, nsub 64 vs 1 + sinc(w/P) cos %.1e (they differ by %.3f); contrast from the image %.4f vs sinc(w/P) = %.4f\n",
               P * 1e3, w * 1e3, e1, e64, d, V, sinc(w / P));
        /* the midpoint rule's own error: relative (2 pi w / P)^2 / (24 nsub^2) = 2.5e-5 for the sinc factor */
        CHECK(e1 < 1e-12 && e64 < 3e-5 && d > 0.05 && fabs(V - sinc(w / P)) < 5e-5);
        wr_image_free(&a); wr_image_free(&b);
    }

    /* ===== 3. energy: the integral of I over a Gaussian beam ===== */
    {
        const double w0 = 100e-6, z = 0.1, A = 1.0;
        wr_light g = wr_light_gaussian("g", wr_v3(0, 0, 0), wr_v3(0, 0, 1), w0, LAM, A);
        const double zR = WR_PI * w0 * w0 / LAM, wz = w0 * sqrt(1.0 + z * z / (zR * zR));
        const double D = 0.4, half = 0.64e-3, vf = 2.0 * atan(half / D);
        wr_camera c; CHECK(wr_camera_pinhole(&c, wr_v3(0, 0, z + D), wr_v3(0, 0, z), wr_v3(0, 1, 0), vf, 64, 64));
        wr_screen sc = wr_screen_make(wr_v3(0, 0, z), wr_v3(0, 0, 1));
        wr_image im;
        CHECK(wr_image_render(&im, &c, &sc, 16, cb_gauss, &g, err, sizeof err));   /* nsub 2 leaves the midpoint error 9e-4 at the peak */
        /* the power of a Gaussian beam does not change with z: pi w0^2 A^2 / 2 (peak A^2 (w0/w)^2 times pi w^2 / 2) */
        double P0 = WR_PI * w0 * w0 * A * A / 2.0, Ipk = A * A * (w0 / wz) * (w0 / wz);
        /* brightest pixel is the square [0, p]^2 (the grid centre is a pixel corner); exact box average of exp(-2 rho^2 / w^2) */
        double pxs = 2.0 * half / 64.0, mx = wz * sqrt(WR_PI / 8.0) / pxs * erf(sqrt(2.0) * pxs / wz), Ipix = Ipk * mx * mx;
        printf("image: Gaussian beam w0 = %.0f um, z = %.0f mm (w = %.1f um), 64x64 pixels (nsub 16) over +-%.1f w: integral %.6e vs pi w0^2 A^2 / 2 = %.6e (rel. %.1e), brightest pixel %.6f vs exact box average %.6f\n",
               w0 * 1e6, z * 1e3, wz * 1e6, half / wz, im.integral, P0, fabs(im.integral / P0 - 1.0), im.max, Ipix);
        CHECK(fabs(im.integral / P0 - 1.0) < 1e-4); CHECK(fabs(im.max / Ipix - 1.0) < 5e-5);
        wr_image_free(&im);
    }

    /* ===== 4. the double slit, seen by a camera ===== */
    {
        const double a = 20e-6, d = 100e-6, b = 400e-6, z = 0.5, k = WR_TWO_PI / LAM;
        wr_scene s; CHECK(wr_scene_init(&s));
        wr_mesh m1, m2; rect_mesh(&m1, -d / 2 - a / 2, -d / 2 + a / 2, -b / 2, b / 2, 0.0, 20, 400); rect_mesh(&m2, d / 2 - a / 2, d / 2 + a / 2, -b / 2, b / 2, 0.0, 20, 400);
        CHECK(wr_scene_add_mesh(&s, "slit1", 0, &m1, err, sizeof err) >= 0); CHECK(wr_scene_add_mesh(&s, "slit2", 0, &m2, err, sizeof err) >= 0);
        wr_light pw = wr_light_plane_wave("pw", wr_v3(0, 0, 0), wr_v3(0, 0, 1), LAM, 1.0);
        CHECK(wr_scene_add_light(&s, &pw, err, sizeof err) >= 0);
        wr_tsurface ts[2] = { wr_tsurface_make(0, wr_v3(-d / 2, 0, 0), 1e-3), wr_tsurface_make(1, wr_v3(d / 2, 0, 0), 1e-3) };
        wr_tparams par = wr_tparams_default(1.6e-6);
        wr_transport tr; CHECK(wr_transport_build(&s, 0, 0, ts, 2, &par, &tr, err, sizeof err));
        wr_image_transport_ctx ctx = { &tr, 0 };

        const int W = 12; const double pw_ = 250e-6;
        wr_camera c; CHECK(wr_camera_orthographic(&c, wr_v3(0, 0, 1), wr_v3(0, 0, z), wr_v3(0, 1, 0), pw_, W, 1));
        wr_screen sc = wr_screen_make(wr_v3(0, 0, z), wr_v3(0, 0, 1));

        /* reference: separable Fresnel quadrature, averaged over each pixel footprint on a 40 x 10 midpoint grid */
        double ref[12];
        for (int i = 0; i < W; i++) {
            double sum = 0; int cnt = 0;
            for (int sy = 0; sy < 10; sy++)
                for (int sx = 0; sx < 40; sx++) {
                    double x = (i - 0.5 * W + (sx + 0.5) / 40.0) * pw_, y = (-0.5 + (sy + 0.5) / 10.0) * pw_;
                    wr_cplx u = wr_cmul(wr_cexp_i(k * z), wr_cmul(fres1d(y, b, k, z, LAM), wr_cadd(fres1d(x + d / 2, a, k, z, LAM), fres1d(x - d / 2, a, k, z, LAM))));
                    sum += wr_cabs2(u); cnt++;
                }
            ref[i] = sum / cnt;
        }
        double peak = 0; for (int i = 0; i < W; i++) peak = fmax(peak, ref[i]);
        wr_image im1, im4, im8, im8b;
        CHECK(wr_image_render(&im1, &c, &sc, 1, wr_image_transport_fn, &ctx, err, sizeof err));
        CHECK(wr_image_render(&im4, &c, &sc, 4, wr_image_transport_fn, &ctx, err, sizeof err));
        CHECK(wr_image_render(&im8, &c, &sc, 8, wr_image_transport_fn, &ctx, err, sizeof err));
        double e1 = 0, e4 = 0, e8 = 0;
        for (int i = 0; i < W; i++) {
            e1 = fmax(e1, fabs(im1.I[i] - ref[i])); e4 = fmax(e4, fabs(im4.I[i] - ref[i])); e8 = fmax(e8, fabs(im8.I[i] - ref[i]));
        }
        printf("image: double slit (a = 20 um, d = 100 um, z = 500 mm) on 12 pixels of %.0f um, error / peak vs pixel-averaged Fresnel quadrature: nsub 1 %.1e, nsub 4 %.1e, nsub 8 %.1e\n",
               pw_ * 1e6, e1 / peak, e4 / peak, e8 / peak);
        printf("   (point sampling misses the pixel average; the midpoint rule converges as nsub grows, the remainder at nsub 8 is the transport's own error)\n");
        CHECK(e8 < 1e-3 * peak); CHECK(e4 > 2.0 * e8); CHECK(e1 > 3.0 * e4);
        wr_image_free(&im1);

        omp_set_num_threads(1);
        CHECK(wr_image_render(&im8b, &c, &sc, 8, wr_image_transport_fn, &ctx, err, sizeof err));
        omp_set_num_threads(omp_get_num_procs() > 0 ? omp_get_num_procs() : 1);
        printf("image: same image on 1 thread vs all threads: bitwise identical: %s\n", memcmp(im8.I, im8b.I, W * sizeof(double)) == 0 ? "yes" : "NO");
        CHECK(memcmp(im8.I, im8b.I, W * sizeof(double)) == 0);
        wr_image_free(&im4); wr_image_free(&im8); wr_image_free(&im8b);
        wr_transport_free(&tr); wr_scene_free(&s);
    }

    /* ===== 5. near field through the receiver-local transport ===== */
    {
        wr_scene s; CHECK(wr_scene_init(&s));
        int mi = mat(&s, wr_material_mirror("mirror"));
        CHECK(wr_scene_add_plane(&s, "mirror", mi, wr_v3(0, 0, 0), wr_v3(0, 0, 1), err, sizeof err) >= 0);
        wr_light bm = wr_light_gaussian("b", wr_v3(0, 0, 0), wr_v3(0, 0, -1), 60e-6, LAM, 1.0);
        CHECK(wr_scene_add_light(&s, &bm, err, sizeof err) >= 0);
        wr_light img = wr_light_gaussian("i", wr_v3(0, 0, 0), wr_v3(0, 0, 1), 60e-6, LAM, 1.0);
        const double zs = 20e-6; const int W = 12; const double p = 12e-6;
        int obj = 0; wr_tparams par = wr_tparams_default(0.35e-6);
        wr_window win = wr_window_make(wr_v3(0, 0, 1), 20.5e-6, zs);
        wr_image_local_ctx lc = { &s, 0, 0, &obj, 1, &par, &win, 0 };
        wr_camera c; CHECK(wr_camera_orthographic(&c, wr_v3(0, 0, 1e-3), wr_v3(0, 0, zs), wr_v3(0, 1, 0), p * W, W, W));
        wr_screen sc = wr_screen_make(wr_v3(0, 0, zs), wr_v3(0, 0, 1));
        wr_image im;
        CHECK(wr_image_render(&im, &c, &sc, 2, wr_image_local_fn, &lc, err, sizeof err));
        double e = 0, pk = 0;
        for (int j = 0; j < W; j++)
            for (int i = 0; i < W; i++) {
                double sum = 0;
                for (int sy = 0; sy < 8; sy++)
                    for (int sx = 0; sx < 8; sx++) {
                        wr_vec3 q = wr_v3((i - 0.5 * W + (sx + 0.5) / 8.0) * p, (0.5 * W - j - 1 + (sy + 0.5) / 8.0) * p, zs);
                        sum += wr_cabs2(wr_light_field(&img, q, 0));      /* |-E_image|^2 */
                    }
                double r = sum / 64.0; pk = fmax(pk, r);
                e = fmax(e, fabs(im.I[j * W + i] - r));
            }
        printf("image: reflected 60 um Gaussian beam 20 um above a mirror, 12x12 pixels of %.0f um, local transport (nsub 2, %.2f um pitch): error / peak vs exact image beam %.1e, integral %.4e\n",
               p * 1e6, par.pitch * 1e6, e / pk, im.integral);
        CHECK(e < 1e-2 * pk);
        wr_image_free(&im); wr_scene_free(&s);
    }

    /* ===== 6. PPM output ===== */
    {
        const int N = 64;
        wr_camera c; CHECK(wr_camera_orthographic(&c, wr_v3(0, 0, 1), wr_v3(0, 0, 0), wr_v3(0, 1, 0), 4e-3, N, N));
        wr_screen sc = wr_screen_make(wr_v3(0, 0, 0), wr_v3(0, 0, 1));
        double P = 0.5e-3; wr_image im;
        CHECK(wr_image_render(&im, &c, &sc, 2, cb_fringe, &P, err, sizeof err));
        CHECK(wr_image_write_ppm(&im, "build/image_fringes.ppm", 0.0, 1));
        FILE *fp = fopen("build/image_fringes.ppm", "rb"); CHECK(fp != NULL);
        if (fp) {
            char hdr[32] = {0}; int w = 0, h = 0, mx = 0;
            CHECK(fscanf(fp, "%2s %d %d %d", hdr, &w, &h, &mx) == 4); CHECK(strcmp(hdr, "P6") == 0 && w == N && h == N && mx == 255);
            fgetc(fp);
            unsigned char *buf = malloc((size_t)N * N * 3); CHECK(fread(buf, 1, (size_t)N * N * 3, fp) == (size_t)N * N * 3);
            int g0 = 0, g1 = 255, gray = 1, levels = 0; int seen[256] = {0};
            for (int i = 0; i < N * N; i++) { if (buf[3 * i] != buf[3 * i + 1] || buf[3 * i] != buf[3 * i + 2]) gray = 0; if (buf[3 * i] > g0) g0 = buf[3 * i]; if (buf[3 * i] < g1) g1 = buf[3 * i]; if (!seen[buf[3 * i]]) { seen[buf[3 * i]] = 1; levels++; } }
            /* 8 pixels per period, phases (2i+1) 22.5 degrees: four distinct levels, the brightest is the image maximum (white = max) */
            CHECK(gray && g0 == 255 && g1 > 0 && g1 < 100 && levels == 4); CHECK(fgetc(fp) == EOF);
            free(buf); fclose(fp);
        }
        CHECK(!wr_image_write_ppm(&im, "build/no_such_dir/x.ppm", 0.0, 0));
        printf("image: PPM written to build/image_fringes.ppm (P6 %dx%d, grey, sRGB-encoded for display; the stored image stays linear)\n", N, N);
        wr_image_free(&im);
    }

    TEST_REPORT("image");
}
