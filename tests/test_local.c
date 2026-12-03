#define _XOPEN_SOURCE 700
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include "wr_test.h"
#include "wr_local.h"
#include "wr_film.h"
#include "wr_optics.h"

static const double LAM = 0.5e-6;


/* Geometric-optics reference for the bowl: follow the specular ray from the sphere point Q (found by Newton iteration) to the
 * receiver; phase = incident plane wave at Q plus the path to the receiver, amplitude from the tube area (radial and azimuthal
 * spreading), coefficient = glass|air|glass film reflection at the thickness at Q (wr_layer_airy). Neglects diffraction and the
 * slight tilt difference between the two beams of the film. */
static double zsph(double q, double R, double g0) { return g0 + R - sqrt(R * R - q * q); }
static wr_cplx bowl_ref(double x, double zr, double R, double g0, double ng, double lam)
{
    double kg = ng * WR_TWO_PI / lam, q = x;
    for (int it = 0; it < 80; it++) {
        double zp = q / sqrt(R * R - q * q), c = 1 + zp * zp, dz = -1 + 2 / c;
        double xh = q + (zr - zsph(q, R, g0)) / dz * (-2 * zp / c);
        if (fabs(xh - x) < 1e-15) break;
        q -= 0.5 * (xh - x);
    }
    double zp = q / sqrt(R * R - q * q), c = 1 + zp * zp, dz = -1 + 2 / c, zs = zsph(q, R, g0), sl = (zr - zs) / dz;
    double hq = 1e-9, q2 = q + hq, zp2 = q2 / sqrt(R * R - q2 * q2), c2 = 1 + zp2 * zp2;
    double xh2 = q2 + (zr - zsph(q2, R, g0)) / (-1 + 2 / c2) * (-2 * zp2 / c2);
    double amp = 1.0 / sqrt(fabs((xh2 - x) / hq) * fabs(x / q));
    wr_rt r = wr_layer_airy(ng, 1.0, ng, zs, lam);
    return wr_cscale(wr_cmul(r.r, wr_cexp_i(wr_wrap_phase(kg * (-zs + sl)))), amp);
}

static int mat(wr_scene *s, wr_material m) { char e[100]; return wr_scene_add_material(s, &m, e, sizeof e); }

int main(void)
{
    char err[300];
    const double k = WR_TWO_PI / LAM;

    /* ---- 1. the taper -------------------------------------------------------------------------------------------- */
    {
        CHECK(wr_taper(0.0, 5.0, 10.0) == 1.0 && wr_taper(5.0, 5.0, 10.0) == 1.0 && wr_taper(10.0, 5.0, 10.0) == 0.0 && wr_taper(12.0, 5.0, 10.0) == 0.0);
        double prev = 1.0, sym = 0.0; int mono = 1;
        for (int i = 1; i < 100; i++) {
            double w = wr_taper(5.0 + 5.0 * i / 100.0, 5.0, 10.0);
            if (!(w <= prev && w >= 0.0 && w <= 1.0)) mono = 0;
            prev = w;
        }
        for (int i = 1; i < 50; i++) sym = fmax(sym, fabs(wr_taper(5.0 + 5.0 * i / 100.0, 5.0, 10.0) + wr_taper(10.0 - 5.0 * i / 100.0, 5.0, 10.0) - 1.0));
        double d1 = (wr_taper(5.0 + 1e-3, 5.0, 10.0) - 1.0) / 1e-3, d2 = (wr_taper(10.0 - 1e-3, 5.0, 10.0)) / 1e-3;
        printf("window: taper is monotone from 1 to 0: %s, w(u) + w(1-u) = 1 to %.1e, slope at both ends %.1e / %.1e (smooth: all derivatives vanish there)\n", mono ? "yes" : "NO", sym, d1, d2);
        CHECK(mono && sym < 1e-14 && fabs(d1) < 1e-6 && fabs(d2) < 1e-6 && fabs(wr_taper(7.5, 5.0, 10.0) - 0.5) < 1e-14);
    }

    /* ---- 2. a plane wave through an open disk: the exact field above is exp(ikz); window vs hard cut -------------- */
    {
        const double z = 20e-6, h = 0.35e-6;
        printf("window: plane wave through an open disk, receiver z = %.0f um above, pitch %.2f um: |E - exp(ikz)|\n", z * 1e6, h * 1e6);
        printf("   rho_w (um)   zones N = rho_w^2/(lambda z)   sources   tapered window   hard cut-off\n");
        double e_small = 0, e_big = 0, hard_min = 1e9;
        for (int i = 0; i < 5; i++) {
            double rw = (6.0 + 6.0 * i) * 1e-6;
            wr_patchset ps; wr_patchset_init(&ps);
            CHECK(wr_patch_sample_disk(&ps, wr_v3(0, 0, 0), wr_v3(0, 0, 1), 1.2 * rw, h));
            wr_source *src = malloc(ps.n * sizeof *src);
            for (size_t q = 0; q < ps.n; q++) src[q] = wr_source_open(&ps.p[q], wr_v3(0, 0, 1), wr_c(1, 0));
            wr_vec3 P = wr_v3(0, 0, z); wr_cplx ex = wr_cexp_i(k * z);
            double et = wr_cabs(wr_csub(wr_kirchhoff_point_window(src, ps.n, P, k, wr_v3(0, 0, 1), 0.5 * rw, rw, NULL), ex));
            double eh = wr_cabs(wr_csub(wr_kirchhoff_point_window(src, ps.n, P, k, wr_v3(0, 0, 1), 0.999 * rw, rw, NULL), ex));
            printf("   %6.0f      %8.1f                       %6zu     %.2e         %.2e\n", rw * 1e6, rw * rw / (LAM * z), ps.n, et, eh);
            if (i == 0) e_small = et;
            if (i == 3) e_big = et;
            if (i >= 1) hard_min = fmin(hard_min, eh);
            free(src); wr_patchset_free(&ps);
        }
        printf("   the hard cut-off keeps an O(1) error however large the window (circular-aperture oscillation); the tapered one reaches the pitch floor (step^2/24 of Kirchhoff)\n");
        CHECK(e_small > 0.1); CHECK(e_big < 5e-3); CHECK(hard_min > 0.5);
    }

    /* ---- 3. the 5c wall: receiver above a mirror lit by a 60 um Gaussian beam, against the exact image beam ------- */
    {
        wr_scene s; CHECK(wr_scene_init(&s));
        int mi = mat(&s, wr_material_mirror("mirror"));
        CHECK(wr_scene_add_plane(&s, "mirror", mi, wr_v3(0, 0, 0), wr_v3(0, 0, 1), err, sizeof err) >= 0);
        wr_light b = wr_light_gaussian("b", wr_v3(0, 0, 0), wr_v3(0, 0, -1), 60e-6, LAM, 1.0);
        CHECK(wr_scene_add_light(&s, &b, err, sizeof err) >= 0);
        wr_light img = wr_light_gaussian("i", wr_v3(0, 0, 0), wr_v3(0, 0, 1), 60e-6, LAM, 1.0);
        int obj = 0;
        printf("window: receivers above a mirror lit by a 60 um Gaussian beam (the 5c near-field wall: the full sum needed 1,027,136 patches at 20 um)\n");
        printf("   z (um)  rho_w (um)  zones N  pitch (um)  sources   error vs exact image beam   phase step\n");
        struct { double z, rw, h; } cfg[] = { {5e-6, 12e-6, 0.2e-6}, {20e-6, 10e-6, 0.35e-6}, {20e-6, 20.5e-6, 0.35e-6}, {20e-6, 20.5e-6, 0.7e-6},
                                              {100e-6, 14e-6, 0.35e-6}, {100e-6, 33e-6, 0.35e-6}, {100e-6, 33e-6, 1.0e-6} };
        double e_main = 1, e_few = 0, e_coarse = 0, e_z5 = 1, e_z100 = 1; size_t n_main = 0;
        for (int c = 0; c < 7; c++) {
            wr_tparams par = wr_tparams_default(cfg[c].h);
            wr_window w = wr_window_make(wr_v3(0, 0, 1), cfg[c].rw, cfg[c].z);
            wr_vec3 P[3] = { wr_v3(20e-6, 0, cfg[c].z), wr_v3(0, 30e-6, cfg[c].z), wr_v3(-45e-6, 10e-6, cfg[c].z) }; wr_cplx E[3]; wr_localstats st;
            CHECK(wr_local_field(&s, 0, 0, &obj, 1, &par, &w, 0, P, 3, E, &st, err, sizeof err));
            double e = 0.0;
            for (int q = 0; q < 3; q++) { wr_cplx ex = wr_cscale(wr_light_field(&img, P[q], 0), -1.0); e = fmax(e, wr_cabs(wr_csub(E[q], ex)) / wr_cabs(ex)); }
            printf("   %5.0f    %6.1f     %6.1f     %.2f      %6zu        %.2e               %.2f\n", cfg[c].z * 1e6, cfg[c].rw * 1e6, cfg[c].rw * cfg[c].rw / (LAM * cfg[c].z), cfg[c].h * 1e6, st.max_sources, e, st.max_phase_step);
            if (c == 2) { e_main = e; n_main = st.max_sources; }
            if (c == 1) e_few = e;
            if (c == 3) e_coarse = e;
            if (c == 0) e_z5 = e;
            if (c == 5) e_z100 = e;
        }
        printf("   at 20 um the window gives %.1e with %zu sources, where the full sum gave 2.9e-3 with 1,027,136 patches (and 1.9 with 256,855 at 0.7 um); too few zones (N = 6) and too coarse a pitch (step > pi) fail visibly\n", e_main, n_main);
        CHECK(e_main < 5e-3); CHECK(e_few > 5.0 * e_main); CHECK(e_coarse > 0.1); CHECK(e_z5 < 2e-2); CHECK(e_z100 < 5e-3); CHECK(n_main < 3e4);

        /* thread independence and error reporting */
        wr_tparams par = wr_tparams_default(0.5e-6); wr_window w = wr_window_make(wr_v3(0, 0, 1), 15e-6, 20e-6);
        wr_vec3 P[6]; for (int q = 0; q < 6; q++) P[q] = wr_v3(10e-6 * q, 5e-6 * q, 20e-6);
        wr_cplx E1[6], E4[6];
        omp_set_num_threads(1); CHECK(wr_local_field(&s, 0, 0, &obj, 1, &par, &w, 0, P, 6, E1, NULL, err, sizeof err));
        omp_set_num_threads(4); CHECK(wr_local_field(&s, 0, 0, &obj, 1, &par, &w, 0, P, 6, E4, NULL, err, sizeof err));
        omp_set_num_threads(omp_get_num_procs() > 0 ? omp_get_num_procs() : 1);
        printf("window: 6 receivers on 1 thread vs 4 threads: bitwise identical: %s\n", memcmp(E1, E4, sizeof E1) == 0 ? "yes" : "NO");
        CHECK(memcmp(E1, E4, sizeof E1) == 0);
        wr_window bad = w; bad.radius = 0.0;
        CHECK(!wr_local_field(&s, 0, 0, &obj, 1, &par, &bad, 0, P, 1, E1, NULL, err, sizeof err));
        bad = w; bad.taper = 1.0; CHECK(!wr_local_field(&s, 0, 0, &obj, 1, &par, &bad, 0, P, 1, E1, NULL, err, sizeof err));
        int badobj = 7; CHECK(!wr_local_field(&s, 0, 0, &badobj, 1, &par, &w, 0, P, 1, E1, NULL, err, sizeof err));
        wr_scene_free(&s);
    }

    /* ---- 4. Newton's rings: a spherical bowl (R = 0.3 m) of air between two pieces of the same glass ----------------- */
    {
        const double R = 0.3, a = 1.2e-3, g0 = 0.25e-6, zr = 35e-6, ng = 1.5;
        wr_mesh gap; CHECK(wr_mesh_make_gap(R, a, g0, 240, &gap, err, sizeof err));
        double vol = wr_mesh_volume(&gap), vex = g0 * 4 * a * a + 8 * a * a * a * a / 3.0 / (2 * R);
        printf("newton: air gap mesh: %zu triangles, closed and outward wound: %s, volume %.5e m^3 (integral of the sphere sag %.5e)\n", gap.nt, wr_mesh_is_closed_oriented(&gap) ? "yes" : "NO", vol, vex);
        CHECK(wr_mesh_is_closed_oriented(&gap) && fabs(vol / vex - 1.0) < 1e-3);
        wr_scene s; CHECK(wr_scene_init(&s));
        int g = mat(&s, wr_material_constant("glass", ng, 0.0)), air = mat(&s, wr_material_constant("air", 1.0, 0.0));
        CHECK(wr_scene_set_ambient(&s, g, err, sizeof err) == 0);
        CHECK(wr_scene_add_mesh(&s, "gap", air, &gap, err, sizeof err) >= 0);
        wr_light pw = wr_light_plane_wave("pw", wr_v3(0, 0, 0), wr_v3(0, 0, -1), LAM, 1.0);
        CHECK(wr_scene_add_light(&s, &pw, err, sizeof err) >= 0);
        int obj = 0;
        wr_tparams par = wr_tparams_default(0.35e-6); par.max_depth = 6; par.prune = 1e-8;
        wr_window w = wr_window_make(wr_v3(0, 0, 1), 20e-6, zr);
        enum { NR = 48 };
        wr_vec3 P[NR]; wr_cplx E[NR]; double rr[NR];
        for (int i = 0; i < NR; i++) { rr[i] = 1.0e-3 * sqrt((i + 0.5) / NR); P[i] = wr_v3(rr[i], 0, zr); }
        wr_localstats st;
        double t0 = omp_get_wtime();
        CHECK(wr_local_field(&s, 0, 0, &obj, 1, &par, &w, g, P, NR, E, &st, err, sizeof err));
        double dt = omp_get_wtime() - t0;
        double worst = 0.0, worstI = 0.0, Imax = 0.0;
        double I[NR], Iref[NR];
        for (int i = 0; i < NR; i++) {
            wr_cplx ref = bowl_ref(rr[i], zr, R, g0, ng, LAM);
            worst = fmax(worst, wr_cabs(wr_csub(E[i], ref)));
            I[i] = wr_cabs2(E[i]); Iref[i] = wr_cabs2(ref); Imax = fmax(Imax, Iref[i]);
            worstI = fmax(worstI, fabs(I[i] - Iref[i]));
        }
        printf("newton: plane wave in glass (n = 1.5), air gap from a sphere R = %.1f m (vertex gap %.2f um), %d receivers %.0f um above, window %.0f um (%.0f zones), pitch %.2f um\n",
               R, g0 * 1e6, NR, zr * 1e6, w.radius * 1e6, w.radius * w.radius / (LAM * zr), par.pitch * 1e6);
        printf("   field vs closed-form glass|air|glass reflection (specular ray from the sphere, film coefficient from wr_layer_airy): worst |E - E_ref| = %.2e (|r| up to %.3f); worst intensity difference %.2e of the peak\n",
               worst, sqrt(Imax), worstI / Imax);
        printf("   up to %zu sources per receiver, worst phase step %.2f, max_spread %.1e; %.1f s for %d receivers (the full sum over this region would need ~3e8 patches)\n", st.max_sources, st.max_phase_step, st.max_spread, dt, NR);
        CHECK(worst < 2.5e-3); CHECK(worstI / Imax < 5e-3);


        /* picture: the measured radial profile rotated about the axis (the four-azimuth check below supports the symmetry) */
        {
            enum { M = 256 };
            FILE *f = fopen("build/newton_transport_rings.ppm", "wb");
            if (f) {
                fprintf(f, "P6\n%d %d\n255\n", M, M);
                for (int iy = 0; iy < M; iy++)
                    for (int ix = 0; ix < M; ix++) {
                        double x = (ix + 0.5) / M * 2e-3 - 1e-3, y = (iy + 0.5) / M * 2e-3 - 1e-3, r2 = x * x + y * y, v = 0.0;
                        if (r2 <= 1e-6) {
                            int j = 0; while (j < NR - 2 && rr[j + 1] * rr[j + 1] < r2) j++;
                            double u = (r2 - rr[j] * rr[j]) / (rr[j + 1] * rr[j + 1] - rr[j] * rr[j]);
                            v = sqrt(fmax(0.0, I[j] + u * (I[j + 1] - I[j])) / Imax);
                        }
                        unsigned char c = (unsigned char)(255.0 * fmin(1.0, v));
                        fputc(c, f); fputc(c, f); fputc(c, f);
                    }
                fclose(f);
            }
        }

        /* ring radii: dark rings where 2 t = m lambda, i.e. t = m lambda / 2, sphere r^2 = 2 R s - s^2 with s = t - g0 */
        double ring_err = 0.0; int nfound = 0;
        printf("   dark rings from the minima of |E|^2 (parabolic refinement in r^2) vs the exact sphere, 2 t = m lambda:\n   m   r_dark theory (um)   r from the field (um)   difference (um)\n");
        for (int m = 2; m <= 7; m++) {
            double sdark = m * LAM / 2.0 - g0, r_th = sqrt(2 * R * sdark - sdark * sdark);
            int best = -1;
            for (int i = 1; i < NR - 1; i++) if (I[i] <= I[i - 1] && I[i] <= I[i + 1] && fabs(rr[i] - r_th) < 0.5 * 1e-3 * 1e-1 * 3.0 + 40e-6 && (best < 0 || fabs(rr[i] - r_th) < fabs(rr[best] - r_th))) best = i;
            if (best < 0) { printf("   %d   %.1f                 not found\n", m, r_th * 1e6); continue; }
            double x0 = rr[best - 1] * rr[best - 1], x1 = rr[best] * rr[best], x2 = rr[best + 1] * rr[best + 1];
            double y0 = I[best - 1], y1 = I[best], y2 = I[best + 1];
            double d01 = (y1 - y0) / (x1 - x0), d12 = (y2 - y1) / (x2 - x1), c2 = (d12 - d01) / (x2 - x0);
            double xm = c2 > 0.0 ? 0.5 * (x0 + x1) - d01 / (2.0 * c2) : x1, rm = sqrt(xm);
            printf("   %d   %.1f                 %.1f                  %+.2f\n", m, r_th * 1e6, rm * 1e6, (rm - r_th) * 1e6);
            ring_err = fmax(ring_err, fabs(rm - r_th)); nfound++;
        }
        CHECK(nfound >= 5); CHECK(ring_err < 1.5e-6);

        /* axisymmetry: the same radius at other azimuths gives the same field (up to the grid of the mesh) */
        double r0 = 0.6e-3, zs0 = g0 + R - sqrt(R * R - r0 * r0);
        wr_vec3 Q[4]; wr_cplx F[4];
        for (int q = 0; q < 4; q++) Q[q] = wr_v3(r0 * cos(0.7 + q * 1.9), r0 * sin(0.7 + q * 1.9), zr);
        CHECK(wr_local_field(&s, 0, 0, &obj, 1, &par, &w, g, Q, 4, F, NULL, err, sizeof err));
        wr_cplx ref = bowl_ref(r0, zr, R, g0, ng, LAM); (void)zs0;
        double wa = 0.0;
        for (int q = 0; q < 4; q++) wa = fmax(wa, wr_cabs(wr_csub(F[q], ref)));
        printf("newton: four azimuths at r = %.1f mm: worst |E - E_ref| = %.2e (|E_ref| = %.3f)\n", r0 * 1e3, wa, wr_cabs(ref));
        CHECK(wa < 2.5e-3);
        wr_scene_free(&s);
    }
    TEST_REPORT("local");
}
