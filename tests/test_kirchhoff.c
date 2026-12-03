#include <stdlib.h>
#include <omp.h>
#include "wr_test.h"
#include "wr_kirchhoff.h"
#include "wr_fres.h"
#include "wr_propagate.h"
#include "wr_optics.h"

static wr_source *open_sources(const wr_patchset *ps, wr_vec3 dir)
{
    wr_source *s = malloc(ps->n * sizeof *s);
    for (size_t i = 0; i < ps->n; i++) s[i] = wr_source_open(&ps->p[i], dir, wr_c(1.0, 0.0));
    return s;
}

/* Separable paraxial Fresnel field of a rectangular aperture of side a under a unit plane wave:
 * U = exp(ikz) F(x) F(y), F(x) = (i lambda z)^(-1/2) Int exp(i k (x - x')^2 / 2z) dx'  (Simpson, 2000 panels). */
static wr_cplx fresnel_1d(double x, double a, double k, double z, double lam)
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
    const double lam = 0.5e-6, k = WR_TWO_PI / lam;

    /* 1. Circular aperture, plane wave, on axis: exact closed form of THIS kernel,
     *    U = exp(ikz) - (1 + z/R)/2 exp(ikR), R = sqrt(z^2 + a^2)
     *    (Kirchhoff = average of Rayleigh-Sommerfeld I [exp(ikz) - z/R exp(ikR)] and II [exp(ikz) - exp(ikR)]).
     *    Covers the near field (1/(kr) term), Fresnel zones, and converges as h^2; the phase-step
     *    diagnostic must predict the error (observed: error ~ step^2 / 24 of the incident amplitude). */
    {
        const double a = 100e-6, zs[3] = {0.5e-3, 5e-3, 50e-3};
        double hs[5] = {8e-6, 4e-6, 2e-6, 1e-6, 0.5e-6};
        for (int iz = 0; iz < 3; iz++) {
            double z = zs[iz], R = sqrt(z * z + a * a), prev = 0.0;
            wr_cplx ex = wr_csub(wr_cexp_i(k * z), wr_cscale(wr_cexp_i(k * R), 0.5 * (1.0 + z / R)));
            printf("kirchhoff: disk a = 100 um, z = %.1f mm, exact |U| = %.6f\n", z * 1e3, wr_cabs(ex));
            for (int ih = 0; ih < 5; ih++) {
                wr_patchset ps; wr_patchset_init(&ps);
                CHECK(wr_patch_sample_disk(&ps, wr_v3(0, 0, 0), wr_v3(0, 0, 1), a, hs[ih]));
                wr_source *s = open_sources(&ps, wr_v3(0, 0, 1));
                wr_kdiag d; wr_cplx u = wr_kirchhoff_point(s, ps.n, wr_v3(0, 0, z), k, &d);
                double err = wr_cabs(wr_csub(u, ex));
                printf("   h = %.1f um  patches %6zu  error %.2e  max phase step %.2f\n", hs[ih] * 1e6, ps.n, err, d.max_phase_step);
                if (d.max_phase_step <= 2.5) CHECK(err < d.max_phase_step * d.max_phase_step / 12.0 + 1e-6);
                if (d.max_phase_step > WR_PI) CHECK(err > 0.3);          /* diagnostic flags results that really are wrong */
                if (d.max_phase_step < 0.6 && prev > 0.0) CHECK(prev / err > 3.3 && prev / err < 4.7);   /* second order */
                if (d.max_phase_step < 0.6) prev = err;
                if (d.max_phase_step < 0.15) CHECK(err < 1e-3);
                free(s); wr_patchset_free(&ps);
            }
        }
    }

    /* 2. Square aperture (a = 24 um), z = 5 mm: three independent methods. Kirchhoff patch sum from a
     *    triangle mesh, angular-spectrum propagation (Phase 2, FFT based), separable Fresnel quadrature. */
    {
        const double a = 24e-6, z = 5e-3; const size_t N = 1024; const double dx = 2e-6;
        wr_field *f = wr_field_create(N, N, dx, dx); wr_fft2_plan *pl = wr_fft2_plan_create(N, N);
        CHECK(f && pl);
        for (size_t iy = 0; iy < N; iy++)
            for (size_t ix = 0; ix < N; ix++)
                if (fabs(wr_field_x(f, ix)) < a / 2 && fabs(wr_field_y(f, iy)) < a / 2) *wr_field_at(f, ix, iy) = wr_c(1, 0);
        CHECK(wr_propagate_asm_bl(f, pl, lam, 1.0, z) == 0);

        wr_vec3 q[4] = {wr_v3(-a / 2, -a / 2, 0), wr_v3(a / 2, -a / 2, 0), wr_v3(a / 2, a / 2, 0), wr_v3(-a / 2, a / 2, 0)};
        wr_triangle t1 = wr_triangle_make(q[0], q[1], q[2]), t2 = wr_triangle_make(q[0], q[2], q[3]);
        wr_patchset ps; wr_patchset_init(&ps);
        CHECK(wr_patch_sample_triangle(&ps, &t1, 1e-6) && wr_patch_sample_triangle(&ps, &t2, 1e-6));
        CHECK_NEAR(wr_patchset_area(&ps) / (a * a), 1.0, 1e-13);
        wr_source *s = open_sources(&ps, wr_v3(0, 0, 1));
        enum { W = 60 };
        wr_vec3 *pts = malloc(sizeof(wr_vec3) * W * W); size_t *id = malloc(sizeof(size_t) * W * W); size_t np = 0;
        for (size_t iy = N / 2 - W / 2; iy < N / 2 + W / 2; iy++)
            for (size_t ix = N / 2 - W / 2; ix < N / 2 + W / 2; ix++) { pts[np] = wr_v3(wr_field_x(f, ix), wr_field_y(f, iy), z); id[np++] = iy * N + ix; }
        wr_cplx *out = malloc(np * sizeof *out); wr_kdiag d;
        wr_kirchhoff_points(s, ps.n, pts, np, k, out, &d);
        double pk = 0, eKF = 0, eAF = 0, eKA = 0;
        for (size_t i = 0; i < np; i++) {
            wr_cplx ref = wr_cmul(wr_cexp_i(k * z), wr_cmul(fresnel_1d(pts[i].x, a, k, z, lam), fresnel_1d(pts[i].y, a, k, z, lam)));
            wr_cplx asm_ = f->data[id[i]];
            pk  = fmax(pk, wr_cabs(ref));
            eKF = fmax(eKF, wr_cabs(wr_csub(out[i], ref)));
            eAF = fmax(eAF, wr_cabs(wr_csub(asm_, ref)));
            eKA = fmax(eKA, wr_cabs(wr_csub(out[i], asm_)));
        }
        printf("kirchhoff: square aperture 24 um, z = 5 mm, %zu points, peak |U| = %.4f, phase step %.2f\n", np, pk, d.max_phase_step);
        printf("   Kirchhoff vs Fresnel %.2e (%.3f%% of peak), ASM vs Fresnel %.2e (%.3f%%), Kirchhoff vs ASM %.2e (%.3f%%)\n",
               eKF, 100 * eKF / pk, eAF, 100 * eAF / pk, eKA, 100 * eKA / pk);
        CHECK(eKF < 2e-3 * pk); CHECK(eAF < 5e-3 * pk); CHECK(eKA < 6e-3 * pk);
        free(pts); free(id); free(out); free(s); wr_patchset_free(&ps); wr_field_destroy(f); wr_fft2_plan_destroy(pl);
    }

    /* 3. Linearity (split source set), order independence, thread-count independence (bit identical). */
    {
        wr_patchset ps; wr_patchset_init(&ps);
        CHECK(wr_patch_sample_disk(&ps, wr_v3(0, 0, 0), wr_v3(0, 0, 1), 60e-6, 2e-6));
        wr_source *s = open_sources(&ps, wr_v3(0.3, 0, sqrt(1 - 0.09)));
        wr_vec3 pts[7]; wr_cplx a1[7], a2[7], b[7], c[7];
        for (int i = 0; i < 7; i++) pts[i] = wr_v3(1e-4 * i - 2e-4, 5e-5 * i, 4e-3 + 1e-4 * i);
        size_t half = ps.n / 2;
        omp_set_num_threads(1); wr_kirchhoff_points(s, ps.n, pts, 7, k, a1, NULL);
        omp_set_num_threads(4); wr_kirchhoff_points(s, ps.n, pts, 7, k, a2, NULL);
        wr_kirchhoff_points(s, half, pts, 7, k, b, NULL);
        wr_kirchhoff_points(s + half, ps.n - half, pts, 7, k, c, NULL);
        double lin = 0; int same = 1;
        for (int i = 0; i < 7; i++) {
            lin = fmax(lin, wr_cabs(wr_csub(a1[i], wr_cadd(b[i], c[i]))) / wr_cabs(a1[i]));
            if (a1[i].re != a2[i].re || a1[i].im != a2[i].im) same = 0;
        }
        printf("kirchhoff: linearity (A+B vs A U B) %.1e relative, 1 vs 4 threads bit-identical: %s\n", lin, same ? "yes" : "NO");
        CHECK(lin < 1e-14); CHECK(same);
        free(s); wr_patchset_free(&ps);
    }

    /* 4. Physical optics reflection: point source and receiver above a flat mirror patch of half-size L,
     *    each patch re-radiating r(theta_i) * incident field in the mirror direction. Nothing about the
     *    specular direction or image position is in the code. Reference: image source r(theta_spec) exp(ikD)/D.
     *    (a) ideal mirror with a hard edge: differs from the image source by EDGE DIFFRACTION (a real effect
     *        of a finite mirror; 6-19% here, shrinking with L but oscillating), so only a loose check;
     *    (a') the same mirror with a Gaussian amplitude taper exp(-rho^2/w^2) (no edge): the stationary-phase
     *        integral is then known in closed form, image * Prod_{x,y} (1 + 2i/(H_i w^2))^(-1/2), with
     *        H_x = 2 k cos^2(theta)/R, H_y = 2 k/R the Hessian of the path length (R = one leg): strict check;
     *    (b) dielectric n = 1.5, s-polarization at 30 deg, compared with the mirror result (edge diffraction
     *        cancels in the ratio): |U_d / U_m| = |r_s|;
     *    (c) p-polarization at Brewster's angle nearly vanishes. */
    {
        const double H = 10e-3, L = 0.25e-3, hh = 0.6e-6, nt = 1.5;
        double angs[2] = {30.0 * WR_PI / 180.0, atan(nt)};
        for (int ia = 0; ia < 2; ia++) {
            double th = angs[ia], x0 = H * tan(th);
            wr_vec3 S = wr_v3(-x0, 0, H), P = wr_v3(x0, 0, H);
            wr_vec3 q[4] = {wr_v3(-L, -L, 0), wr_v3(L, -L, 0), wr_v3(L, L, 0), wr_v3(-L, L, 0)};
            wr_triangle t1 = wr_triangle_make(q[0], q[1], q[2]), t2 = wr_triangle_make(q[0], q[2], q[3]);
            wr_patchset ps; wr_patchset_init(&ps);
            CHECK(wr_patch_sample_triangle(&ps, &t1, hh) && wr_patch_sample_triangle(&ps, &t2, hh));
            wr_source *sm = malloc(ps.n * sizeof *sm), *sd = malloc(ps.n * sizeof *sd), *sa = malloc(ps.n * sizeof *sa);
            const double wt = 0.08e-3;
            wr_pol pol = ia == 0 ? WR_POL_S : WR_POL_P;
            for (size_t i = 0; i < ps.n; i++) {
                wr_vec3 dv = wr_v3_sub(ps.p[i].pos, S); double r = wr_v3_len(dv); wr_vec3 dir = wr_v3_scale(dv, 1.0 / r);
                wr_cplx uinc = wr_cscale(wr_cexp_i(k * r), 1.0 / r);
                wr_fresnel fr; wr_fres_eval(1.0, wr_c(nt, 0.0), -wr_v3_dot(dir, ps.p[i].n), &fr);
                sm[i] = wr_source_reflected(&ps.p[i], dir, uinc, wr_c(-1.0, 0.0));
                sd[i] = wr_source_reflected(&ps.p[i], dir, uinc, wr_fres_r(&fr, pol));
                double rho2 = ps.p[i].pos.x * ps.p[i].pos.x + ps.p[i].pos.y * ps.p[i].pos.y;
                sa[i] = wr_source_reflected(&ps.p[i], dir, uinc, wr_c(-exp(-rho2 / (wt * wt)), 0.0));
            }
            wr_kdiag dg; wr_cplx um = wr_kirchhoff_point(sm, ps.n, P, k, &dg), ud = wr_kirchhoff_point(sd, ps.n, P, k, NULL);
            wr_fresnel fs; wr_fres_eval(1.0, wr_c(nt, 0.0), cos(th), &fs);
            double D = 2.0 * sqrt(x0 * x0 + H * H);
            wr_cplx img_m = wr_cscale(wr_cexp_i(k * D), -1.0 / D);
            wr_cplx img_d = wr_cmul(wr_fres_r(&fs, pol), wr_cscale(wr_cexp_i(k * D), 1.0 / D));
            printf("kirchhoff: PO mirror, theta %.1f deg, %zu patches, phase step %.2f\n", th * 180 / WR_PI, ps.n, dg.max_phase_step);
            printf("   ideal mirror: |U|D = %.4f (image 1), phase error %.4f rad, relative error %.2e\n",
                   wr_cabs(um) * D, wr_carg(wr_cdiv(um, img_m)), wr_cabs(wr_csub(um, img_m)) / wr_cabs(img_m));
            CHECK(dg.max_phase_step < 0.5);
            CHECK(wr_cabs(wr_csub(um, img_m)) / wr_cabs(img_m) < 0.25);
            {
                double Rl = sqrt(x0 * x0 + H * H), Hx = 2 * k * cos(th) * cos(th) / Rl, Hy = 2 * k / Rl;
                wr_cplx cx = wr_cdiv(wr_c(1, 0), wr_csqrt(wr_c(1.0, 2.0 / (Hx * wt * wt))));
                wr_cplx cy = wr_cdiv(wr_c(1, 0), wr_csqrt(wr_c(1.0, 2.0 / (Hy * wt * wt))));
                wr_cplx want = wr_cmul(img_m, wr_cmul(cx, cy)), ua = wr_kirchhoff_point(sa, ps.n, P, k, NULL);
                double e = wr_cabs(wr_csub(ua, want)) / wr_cabs(want);
                printf("   tapered mirror (w = 80 um): |U|/|image| = %.5f, closed-form %.5f, relative error %.2e\n",
                       wr_cabs(ua) / wr_cabs(img_m), wr_cabs(want) / wr_cabs(img_m), e);
                CHECK(e < 3e-3);
            }
            if (ia == 0) {
                double ratio = wr_cabs(ud) / wr_cabs(um), want = wr_cabs(wr_fres_r(&fs, pol));
                printf("   dielectric s: |U_d|/|U_m| = %.5f, |r_s| = %.5f, phase difference vs image %.4f rad\n",
                       ratio, want, wr_carg(wr_cdiv(ud, img_d)));
                CHECK_NEAR(ratio, want, 2e-3 * want);
                CHECK(fabs(wr_carg(wr_cdiv(ud, img_d))) < 0.08);
            } else {
                double ratio = wr_cabs(ud) / wr_cabs(um);
                printf("   Brewster p: |r_p| at the specular angle = %.1e, |U_d|/|U_m| = %.4f\n", wr_cabs(wr_fres_r(&fs, pol)), ratio);
                CHECK(ratio < 0.02);
            }
            free(sm); free(sd); free(sa); wr_patchset_free(&ps);
        }
    }
    TEST_REPORT("kirchhoff");
}
