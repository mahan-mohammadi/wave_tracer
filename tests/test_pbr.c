/* Phase 5h tests: conventional shading against closed forms, wave irradiance cache against Fresnel quadrature, and the
 * roadmap's Phase 4 checks (camera independence, wavelength dependence, closing a slit, screen material, mirror). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
#include "wr_test.h"
#include "wr_render.h"
#include "wr_optics.h"

static char err[256];
static int load(const char *txt, wr_scene *s, wr_render *r) { int ok = wr_render_parse(txt, ".", s, r, err, sizeof err); if (!ok) printf("parse error: %s\n", err); return ok; }

static wr_vec3 mean_radiance(const wr_scene *s, const wr_render *r, wr_vec3 o, wr_vec3 d, int n)
{
    unsigned long long st = 99; wr_vec3 acc = wr_v3_zero();
    for (int i = 0; i < n; i++) acc = wr_v3_add(acc, wr_render_radiance(s, r, wr_ray_make(o, d), &st));
    return wr_v3_scale(acc, 1.0 / n);
}

static wr_cplx fres1d(double x, double a, double k, double z, double lam)
{
    const int n = 2000; double h = a / n; wr_cplx s = wr_c(0, 0);
    for (int i = 0; i <= n; i++) {
        double xp = -a / 2 + i * h, w = (i == 0 || i == n) ? 1.0 : ((i & 1) ? 4.0 : 2.0);
        s = wr_cadd(s, wr_cscale(wr_cexp_i(k * (x - xp) * (x - xp) / (2 * z)), w));
    }
    return wr_cmul(wr_cscale(s, h / 3.0), wr_cscale(wr_cexp_i(-WR_PI / 4), 1.0 / sqrt(lam * z)));
}

/* slit mesh file (two triangles) written to /tmp */
/* distance between the two maxima next to the central one, halved (parabolic peak interpolation) */
static double fringe_period(const double *v, int nu, double dx, double hu)
{
    double xs[64]; int nm = 0;
    for (int i = 1; i < nu - 1 && nm < 64; i++) if (v[i] > v[i - 1] && v[i] >= v[i + 1]) {
        double den = v[i - 1] - 2 * v[i] + v[i + 1], off = den != 0 ? 0.5 * (v[i - 1] - v[i + 1]) / den : 0;
        xs[nm++] = -hu + (i + 0.5 + off) * dx;
    }
    int c = 0; for (int i = 0; i < nm; i++) if (fabs(xs[i]) < fabs(xs[c])) c = i;
    return (c >= 1 && c + 1 < nm) ? (xs[c + 1] - xs[c - 1]) / 2.0 : -1.0;
}

static void write_slit(const char *path, double x0, double x1, double y0, double y1)
{
    FILE *f = fopen(path, "w"); fprintf(f, "v %.9g %.9g 0\nv %.9g %.9g 0\nv %.9g %.9g 0\nv %.9g %.9g 0\nf 1 2 3\nf 1 3 4\n", x0, y0, x1, y0, x1, y1, x0, y1); fclose(f);
}

/* double slit scene text: lines = list of wavelengths in metres (equal weights), nslits 1 or 2, screen albedo */
static void slit_scene(char *buf, size_t n, double lam, int nslits, double albedo, double step, double half_u)
{
    const double a = 20e-6, d = 100e-6, b = 400e-6;
    write_slit("/tmp/pbr_s1.obj", -d / 2 - a / 2, -d / 2 + a / 2, -b / 2, b / 2);
    write_slit("/tmp/pbr_s2.obj", d / 2 - a / 2, d / 2 + a / 2, -b / 2, b / 2);
    snprintf(buf, n,
        "material blk absorber\n"
        "mesh s1 material vacuum obj /tmp/pbr_s1.obj\nmesh s2 material vacuum obj /tmp/pbr_s2.obj\n"
        "mesh card material blk box -0.05 -0.01 0.5 0.05 0.01 0.502\n"
        "mesh mir material blk box -0.1 -0.01 0.45 -0.098 0.01 0.55\n"
        "light plane_wave beam direction 0 0 1 position 0 0 -0.01 wavelength %.9g amplitude 1\n"
        "pbr s1 virtual\npbr s2 virtual\npbr card wave_screen %g %g %g\npbr mir mirror\n"
        "depth 4\nspp 1\n"
        "wave light beam screen card center 0 0 0.5 normal 0 0 1 u 1 0 0 half %g 0.0001 step %g irradiance 1 pitch 1.6e-6 surfaces s1 %s\n",
        lam, albedo, albedo, albedo, half_u, step, nslits == 2 ? "s2" : "");
}

int main(void)
{
    /* ---------- 1. colour ---------- */
    {
        double x, y, z; wr_cie_xyz(555e-9, &x, &y, &z);
        CHECK_NEAR(y, 1.0, 0.02);
        wr_vec3 w = wr_xyz_to_srgb_linear(0.95047, 1.0, 1.08883);
        CHECK_NEAR(w.x, 1.0, 2e-3); CHECK_NEAR(w.y, 1.0, 2e-3); CHECK_NEAR(w.z, 1.0, 2e-3);
        printf("colour: ybar(555 nm) = %.4f, D65 white -> linear sRGB (%.4f, %.4f, %.4f)\n", y, w.x, w.y, w.z);
    }
    /* ---------- 2. furnace tests: a convex object in a uniform white sky ---------- */
    {
        const char *mats[] = { "pbr s diffuse 0.5 0.5 0.5", "pbr s glass 1.5", "pbr s metal 1 1 1 rough 0.3", "pbr s plastic 0.8 0.8 0.8 rough 0.3" };
        double lo[] = { 0.5, 0.995, 0.90, 0.80 }, hi[] = { 0.5 + 1e-9, 1.0 + 1e-9, 1.0 + 1e-9, 1.0 + 1e-9 };
        for (int m = 0; m < 4; m++) {
            char txt[400]; snprintf(txt, sizeof txt, "material blk absorber\nmaterial gl constant 1.5\nsphere s material %s center 0 0 0 radius 1\n%s\nsky 1 1 1\ndepth 60\n", m == 1 ? "gl" : "blk", mats[m]);
            wr_scene s; wr_render r; CHECK(load(txt, &s, &r));
            wr_vec3 L = mean_radiance(&s, &r, wr_v3(0.2, 0.1, 5), wr_v3(0, 0, -1), 20000);
            printf("furnace: %-34s radiance %.5f (expected in [%.3f, 1])\n", mats[m] + 6, L.x, lo[m]);
            CHECK(L.x >= lo[m] - 1e-9 && L.x <= hi[m]); CHECK_NEAR(L.x, L.y, 1e-9);
            wr_render_free(&r); wr_scene_free(&s);
        }
    }
    /* ---------- 3. next-event estimation against the closed form  L = rho Le R^2 / h^2 ---------- */
    {
        const char *txt = "material blk absorber\nplane floor material blk point 0 0 0 normal 0 1 0\nsphere lamp material blk center 0 1 0 radius 0.1\n"
                          "pbr floor diffuse 0.6 0.6 0.6\npbr lamp emissive 10 10 10\ndepth 1\n";
        wr_scene s; wr_render r; CHECK(load(txt, &s, &r));
        wr_vec3 L = mean_radiance(&s, &r, wr_v3(0.5, 0.5, 0), wr_v3(-0.5, -0.5, 0), 2000);
        double ex = 0.6 * 10 * 0.01 / 1.0;
        printf("lamp: diffuse plane under a sphere light: %.6f vs rho Le R^2/h^2 = %.6f (rel. %.1e)\n", L.x, ex, fabs(L.x / ex - 1));
        CHECK(fabs(L.x / ex - 1) < 1e-3);
        /* shadow: a blocker between lamp and point */
        wr_render_free(&r); wr_scene_free(&s);
        const char *txt2 = "material blk absorber\nplane floor material blk point 0 0 0 normal 0 1 0\nsphere lamp material blk center 0 1 0 radius 0.1\nsphere blk1 material blk center 0 0.5 0 radius 0.2\n"
                           "pbr floor diffuse 0.6 0.6 0.6\npbr lamp emissive 10 10 10\npbr blk1 diffuse 0.1 0.1 0.1\ndepth 1\n";
        CHECK(load(txt2, &s, &r));
        wr_vec3 Ls = mean_radiance(&s, &r, wr_v3(0.5, 0.5, 0), wr_v3(-0.5, -0.5, 0), 500);
        printf("lamp: same point with a blocker on the axis: %.3e (must be 0)\n", Ls.x);
        CHECK(Ls.x == 0.0);
        wr_render_free(&r); wr_scene_free(&s);
    }
    /* ---------- 4. wave irradiance cache vs the Fresnel quadrature (single line, shape of the pattern) ---------- */
    const double LAM = 500e-9, z = 0.5, a = 20e-6, d = 100e-6, b = 400e-6, k = WR_TWO_PI / LAM;
    char txt[2400];
    {
        slit_scene(txt, sizeof txt, LAM, 2, 0.8, 1e-4, 0.01);
        wr_scene s; wr_render r; CHECK(load(txt, &s, &r)); CHECK(wr_render_build_wave(&s, &r, err, sizeof err));
        int nu = r.wave.nu; double dx = 2 * r.wave.hu / nu, worst = 0, peak = 0; double *ref = malloc(nu * sizeof *ref), *sim = malloc(nu * sizeof *sim);
        for (int i = 0; i < nu; i++) {
            double x = -r.wave.hu + (i + 0.5) * dx;
            wr_cplx u = wr_cmul(wr_cexp_i(k * z), wr_cmul(fres1d(0.5 * dx * 0 + 0.0, b, k, z, LAM), wr_cadd(fres1d(x + d / 2, a, k, z, LAM), fres1d(x - d / 2, a, k, z, LAM))));
            ref[i] = wr_cabs2(u); wr_vec3 E; wr_wave_irradiance(&r, wr_v3(x, 0, 0.5), &E); sim[i] = E.y;   /* G channel: 500 nm is inside the gamut for G */
            if (ref[i] > peak) peak = ref[i];
        }
        double smax = 0; for (int i = 0; i < nu; i++) if (sim[i] > smax) smax = sim[i];
        for (int i = 0; i < nu; i++) worst = fmax(worst, fabs(sim[i] / smax - ref[i] / peak));
        printf("wave cache: %d samples over +-%.0f mm, pattern (G channel, normalised) vs Fresnel quadrature: max difference %.2e\n", nu, r.wave.hu * 1e3, worst);
        CHECK(worst < 1e-2);
        free(ref); free(sim); wr_render_free(&r); wr_scene_free(&s);
    }
    /* ---------- 5. Phase 4 required tests ---------- */
    {
        slit_scene(txt, sizeof txt, LAM, 2, 0.8, 1e-4, 0.01);
        wr_scene s; wr_render r; CHECK(load(txt, &s, &r)); CHECK(wr_render_build_wave(&s, &r, err, sizeof err));
        wr_vec3 p = wr_v3(0.0013, 0, 0.5), E; CHECK(wr_wave_irradiance(&r, p, &E));
        /* (a) camera independence: the radiance of the screen point from different directions is the same Lambertian value */
        wr_vec3 tgt = wr_v3(0.0013, 0, 0.5), o1 = wr_v3(0.02, 0.01, 0.3), o2 = wr_v3(-0.03, 0.02, 0.2);
        wr_vec3 L1 = mean_radiance(&s, &r, o1, wr_v3_sub(tgt, o1), 1), L2 = mean_radiance(&s, &r, o2, wr_v3_sub(tgt, o2), 1);
        printf("camera independence: radiance of one screen point from two cameras: (%.6e, %.6e) vs rho E / pi = %.6e\n", L1.y, L2.y, 0.8 * E.y / WR_PI);
        CHECK_NEAR(L1.y, L2.y, 1e-12 * L1.y + 1e-300); CHECK_NEAR(L1.y, 0.8 * E.y / WR_PI, 1e-9 * L1.y);
        /* (b) mirror: the same point seen in the mirror strip at x = -0.099 (normal +-x) equals the direct value */
        wr_vec3 o3 = wr_v3(-0.02, 0.0, 0.45), hitm = wr_v3(-0.098, 0.0, 0.0);   /* aim at the mirror's mirror image of the point */
        wr_vec3 img = wr_v3(-0.196 - 0.0013, 0, 0.5);                           /* image of p across x = -0.098 */
        (void)hitm; wr_vec3 L3 = mean_radiance(&s, &r, o3, wr_v3_sub(img, o3), 1);
        printf("mirror: screen point seen in the mirror: %.6e vs direct %.6e\n", L3.y, L1.y);
        CHECK_NEAR(L3.y, L1.y, 1e-9 * L1.y);
        /* (c) screen material changes the radiance by the albedo ratio and leaves the incident field alone */
        wr_scene s2; wr_render r2; slit_scene(txt, sizeof txt, LAM, 2, 0.4, 1e-4, 0.01); CHECK(load(txt, &s2, &r2)); CHECK(wr_render_build_wave(&s2, &r2, err, sizeof err));
        wr_vec3 E2; wr_wave_irradiance(&r2, p, &E2); wr_vec3 L4 = mean_radiance(&s2, &r2, o1, wr_v3_sub(tgt, o1), 1);
        printf("screen material: albedo 0.8 -> 0.4: incident E %.6e -> %.6e, radiance ratio %.6f\n", E.y, E2.y, L4.y / L1.y);
        CHECK_NEAR(E2.y, E.y, 1e-12 * E.y); CHECK_NEAR(L4.y / L1.y, 0.5, 1e-9);
        wr_render_free(&r2); wr_scene_free(&s2);
        /* (d) wavelength: fringe period scales with lambda. Measured on the cache and on the Fresnel quadrature by the same
               peak finder (maxima are pulled toward the axis by the single-slit envelope, ~1.3% here, so lambda z / d is only the
               leading term) */
        double per[2], lam2[2] = { 500e-9, 650e-9 };
        for (int w = 0; w < 2; w++) {
            wr_scene sw; wr_render rw; slit_scene(txt, sizeof txt, lam2[w], 2, 0.8, 5e-5, 0.0095); CHECK(load(txt, &sw, &rw)); CHECK(wr_render_build_wave(&sw, &rw, err, sizeof err));
            int nu = rw.wave.nu; double dx = 2 * rw.wave.hu / nu; double *v = malloc(nu * sizeof *v), *q = malloc(nu * sizeof *q); double kw = WR_TWO_PI / lam2[w];
            for (int i = 0; i < nu; i++) {
                double x = -rw.wave.hu + (i + 0.5) * dx; wr_vec3 e; wr_wave_irradiance(&rw, wr_v3(x, 0, 0.5), &e); v[i] = e.x + e.y + e.z;
                q[i] = wr_cabs2(wr_cmul(fres1d(0.0, b, kw, z, lam2[w]), wr_cadd(fres1d(x + d / 2, a, kw, z, lam2[w]), fres1d(x - d / 2, a, kw, z, lam2[w]))));
            }
            double pc = fringe_period(v, nu, dx, rw.wave.hu), pq = fringe_period(q, nu, dx, rw.wave.hu);
            per[w] = pc;
            printf("wavelength: %.0f nm: fringe period %.4f mm from the cache, %.4f mm from the quadrature, lambda z / d = %.4f mm\n", lam2[w] * 1e9, pc * 1e3, pq * 1e3, lam2[w] * z / d * 1e3);
            CHECK(fabs(pc / pq - 1) < 2e-3); CHECK(fabs(pc / (lam2[w] * z / d) - 1) < 3e-2);
            free(v); free(q); wr_render_free(&rw); wr_scene_free(&sw);
        }
        CHECK(fabs(per[1] / per[0] / 1.3 - 1) < 5e-3);
        /* (e) closing one slit removes the interference term: no fringe maxima remain in the central lobe */
        {
            wr_scene s1; wr_render r1; slit_scene(txt, sizeof txt, LAM, 1, 0.8, 5e-5, 0.0095); CHECK(load(txt, &s1, &r1)); CHECK(wr_render_build_wave(&s1, &r1, err, sizeof err));
            int nu = r1.wave.nu; double dx = 2 * r1.wave.hu / nu, vmax = 0, vmin = 1e300; int nmax = 0; double *v = malloc(nu * sizeof *v);
            for (int i = 0; i < nu; i++) { wr_vec3 e; wr_wave_irradiance(&r1, wr_v3(-r1.wave.hu + (i + 0.5) * dx, 0, 0.5), &e); v[i] = e.y; }
            for (int i = 1; i < nu - 1; i++) if (v[i] > v[i - 1] && v[i] >= v[i + 1]) nmax++;
            for (int i = 0; i < nu; i++) { if (v[i] > vmax) vmax = v[i]; if (v[i] < vmin) vmin = v[i]; }
            printf("one slit closed: %d local maxima in +-%.1f mm (two slits give ~8), min/max over the window %.3f\n", nmax, r1.wave.hu * 1e3, vmin / vmax);
            CHECK(nmax <= 1);
            free(v); wr_render_free(&r1); wr_scene_free(&s1);
        }
        /* (f) the same image from 1 and 4 threads, bit for bit */
        {
            wr_camera cam; CHECK(wr_camera_pinhole(&cam, wr_v3(0.02, 0.01, 0.3), wr_v3(0, 0, 0.5), wr_v3(0, 1, 0), 0.3, 24, 16)); s.camera = cam; s.has_camera = 1; r.spp = 3;
            double *a1 = malloc(24 * 16 * 3 * sizeof(double)), *a4 = malloc(24 * 16 * 3 * sizeof(double));
            omp_set_num_threads(1); CHECK(wr_render_image(&s, &r, a1, err, sizeof err));
            omp_set_num_threads(4); CHECK(wr_render_image(&s, &r, a4, err, sizeof err));
            printf("render: image identical on 1 and 4 threads: %s\n", memcmp(a1, a4, 24 * 16 * 3 * sizeof(double)) == 0 ? "yes" : "NO");
            CHECK(memcmp(a1, a4, 24 * 16 * 3 * sizeof(double)) == 0); free(a1); free(a4);
        }
        wr_render_free(&r); wr_scene_free(&s);
    }
    TEST_REPORT("pbr");
}
