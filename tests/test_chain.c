#define _XOPEN_SOURCE 700
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "wr_test.h"
#include "wr_transport.h"
#include "wr_sceneio.h"
#include "wr_film.h"
#include "wr_optics.h"

static const double LAM = 0.5e-6;

static int mat(wr_scene *s, wr_material m) { char e[100]; return wr_scene_add_material(s, &m, e, sizeof e); }
static int add_light(wr_scene *s, wr_light l) { char e[100]; return wr_scene_add_light(s, &l, e, sizeof e); }
static double rel(wr_cplx a, wr_cplx b) { return wr_cabs(wr_csub(a, b)) / wr_cabs(b); }

/* air | slab (complex index n, thickness d) | air at normal incidence: reflected amplitude measured at the top surface */
static wr_cplx slab_r(double lam, wr_cplx n, double d)
{
    double k = WR_TWO_PI / lam;
    wr_cplx one = wr_c(1, 0), r12 = wr_cdiv(wr_csub(one, n), wr_cadd(one, n)), r21 = wr_cscale(r12, -1.0);
    wr_cplx t12 = wr_cdiv(wr_c(2, 0), wr_cadd(one, n)), t21 = wr_cdiv(wr_cscale(n, 2.0), wr_cadd(one, n));
    wr_cplx e = wr_cexp_i(0.0);
    wr_cplx ph = wr_cmul(wr_c(0, 2 * k * d), n);                        /* i 2 k n d */
    double mag = exp(ph.re); e = wr_cscale(wr_cexp_i(ph.im), mag);
    wr_cplx num = wr_cmul(wr_cmul(t12, t21), wr_cmul(r21, e));         /* r23 = r21 */
    wr_cplx den = wr_csub(one, wr_cmul(wr_cmul(r21, r21), e));
    return wr_cadd(r12, wr_cdiv(num, den));
}

static wr_vec3 refl_pt(wr_vec3 p, wr_vec3 p0, wr_vec3 n) { return wr_v3_madd(p, n, -2.0 * wr_v3_dot(wr_v3_sub(p, p0), n)); }
static wr_vec3 refl_dir(wr_vec3 d, wr_vec3 n) { return wr_v3_madd(d, n, -2.0 * wr_v3_dot(d, n)); }

static void slab_scene(wr_scene *s, double d, double nre, double kap)
{
    char err[100];
    wr_scene_init(s);
    int g = mat(s, wr_material_constant("glass", nre, kap));
    wr_mesh box; wr_mesh_make_box(wr_v3(-3e-3, -3e-3, -d), wr_v3(3e-3, 3e-3, 0.0), &box);
    wr_scene_add_mesh(s, "slab", g, &box, err, sizeof err);
    add_light(s, wr_light_gaussian("beam", wr_v3(0, 0, 0), wr_v3(0, 0, -1), 60e-6, LAM, 1.0));
}

int main(void)
{
    char err[300];
    const double k = WR_TWO_PI / LAM;

    /* ---- 1. small pieces: splitter material, complex-index Fresnel, ball-clipped sampler, kernel guard ------ */
    {
        wr_scene s;
        CHECK(wr_scene_parse("material bs splitter 0.3\nplane p material bs point 0 0 0 normal 0 0 1\n", NULL, &s, err, sizeof err));
        int m = wr_scene_find_material(&s, "bs");
        CHECK(m >= 0 && s.materials[m].surface == WR_SURF_SPLITTER && s.materials[m].reflectance == 0.3);
        wr_scene_free(&s);
        CHECK(!wr_scene_parse("material bs splitter 1.5\n", NULL, &s, err, sizeof err));
        CHECK(!wr_scene_parse("material bs splitter 0\n", NULL, &s, err, sizeof err));
        wr_fresnel a, b;
        CHECK(wr_fres_eval(1.0, wr_c(1.5, 0.2), 0.6, &a) && wr_fres_eval_c(wr_c(1.0, 0.0), wr_c(1.5, 0.2), 0.6, &b));
        CHECK(wr_cabs(wr_csub(a.rs, b.rs)) < 1e-15 && wr_cabs(wr_csub(a.tp, b.tp)) < 1e-15 && fabs(a.Tp - b.Tp) < 1e-15);
        wr_cplx ni = wr_c(1.5, 0.01), nt = wr_c(1.0, 0.0);                  /* normal incidence from an absorbing medium: exact */
        CHECK(wr_fres_eval_c(ni, nt, 1.0, &b));
        CHECK(wr_cabs(wr_csub(b.rs, wr_cdiv(wr_csub(ni, nt), wr_cadd(ni, nt)))) < 1e-15);
        CHECK(wr_cabs(wr_csub(b.rp, b.rs)) < 1e-15);

        wr_triangle t = wr_triangle_make(wr_v3(0, 0, 0), wr_v3(2e-3, 0, 0), wr_v3(0, 3e-3, 1e-3));
        wr_patchset full, ball; wr_patchset_init(&full); wr_patchset_init(&ball);
        wr_vec3 c = wr_v3(0.4e-3, 0.7e-3, 0.2e-3); double R = 0.3e-3;
        CHECK(wr_patch_sample_triangle(&full, &t, 20e-6) && wr_patch_sample_triangle_ball(&ball, &t, 20e-6, c, R));
        size_t cnt = 0; double ar = 0, ab = 0;
        for (size_t i = 0; i < full.n; i++) if (wr_v3_len2(wr_v3_sub(full.p[i].pos, c)) <= R * R) { cnt++; ar += full.p[i].area; }
        for (size_t i = 0; i < ball.n; i++) ab += ball.p[i].area;
        printf("chain: ball-clipped sampler keeps %zu of %zu patches, same set as filtering the full sampling: %s\n", ball.n, full.n, (cnt == ball.n && fabs(ar - ab) < 1e-20) ? "yes" : "NO");
        CHECK(cnt == ball.n && cnt > 100 && fabs(ar - ab) < 1e-20);
        wr_patchset_free(&full); wr_patchset_free(&ball);

        wr_source src; wr_patch p = { wr_v3(0, 0, 0), wr_v3(0, 0, 1), 1e-12 };
        src = wr_source_open(&p, wr_v3(0, 0, 1), wr_c(1, 0));
        CHECK(wr_cabs(wr_kirchhoff_point(&src, 1, wr_v3(0, 0, 1e-3), k, NULL)) > 0.0);
        CHECK(wr_cabs(wr_kirchhoff_point(&src, 1, wr_v3(0, 0, -1e-3), k, NULL)) == 0.0);   /* behind the radiating side */
    }

    /* ---- 2. A path chain that never meets a second surface equals the one-bounce transport exactly ---------- */
    {
        wr_scene s; CHECK(wr_scene_init(&s));
        int g = mat(&s, wr_material_constant("glass", 1.5, 0.0));
        wr_scene_add_plane(&s, "iface", g, wr_v3(0, 0, 0), wr_v3(0, 0, 1), err, sizeof err);
        add_light(&s, wr_light_gaussian("beam", wr_v3(0, 0, 0), wr_v3(sin(0.5), 0, -cos(0.5)), 60e-6, LAM, 1.0));
        wr_tsurface ts = wr_tsurface_make(0, wr_v3(0, 0, 0), 0.15e-3);
        wr_tparams p1 = wr_tparams_default(1e-6), p5 = p1; p5.max_depth = 5;
        wr_transport a, b; CHECK(wr_transport_build(&s, 0, 0, &ts, 1, &p1, &a, err, sizeof err) && wr_transport_build(&s, 0, 0, &ts, 1, &p5, &b, err, sizeof err));
        wr_vec3 P = wr_v3(3e-3 * sin(0.5), 0, 3e-3 * cos(0.5));
        wr_cplx ua = wr_transport_field(&a, 0, P, NULL), ub = wr_transport_field(&b, 0, P, NULL);
        printf("chain: max_depth 5 vs 1 on a single interface: field difference %.1e, ledger escaped/in = %.15f (max_spread %.1e)\n",
               wr_cabs(wr_csub(ua, ub)), b.ledger.escaped / b.ledger.in, b.max_spread);
        CHECK(wr_cabs(wr_csub(ua, ub)) == 0.0);
        CHECK(fabs(b.ledger.escaped / b.ledger.in - 1.0) < 1e-13);
        wr_transport_free(&a); wr_transport_free(&b); wr_scene_free(&s);
    }

    /* ---- 3. Fabry-Perot / thin film as a scene: glass slab, Gaussian beam, thickness scan --------------------- */
    {
        const double nre = 1.5, D = 3e-3;
        printf("chain: glass slab n = 1.5, normal incidence, Gaussian beam w0 = 60 um, field 3 mm above vs r_total(d) x image beam\n");
        double worst = 0.0, wled = 0.0, wmis = 0.0;
        for (int i = 0; i < 6; i++) {
            double d = 20e-6 + (LAM / (2 * nre)) * i / 6.0;                 /* one fringe period in 6 steps */
            wr_scene s; slab_scene(&s, d, nre, 0.0);
            wr_tsurface ts = wr_tsurface_make(0, wr_v3(0, 0, 0), 0.2e-3); wr_tparams par = wr_tparams_default(1.0e-6); par.max_depth = 14;
            wr_transport tr; CHECK(wr_transport_build(&s, 0, 0, &ts, 1, &par, &tr, err, sizeof err));
            wr_light img = wr_light_gaussian("img", wr_v3(0, 0, 0), wr_v3(0, 0, 1), 60e-6, LAM, 1.0);
            wr_cplx rt = slab_r(LAM, wr_c(nre, 0), d), rf = wr_layer_airy(1.0, nre, 1.0, d, LAM).r;
            CHECK(wr_cabs(wr_csub(rt, rf)) < 1e-13);                         /* my closed form agrees with the Phase 3 one */
            double e = 0.0;
            wr_vec3 P[3] = { wr_v3(0, 0, D), wr_v3(40e-6, 0, D), wr_v3(0, -50e-6, 2 * D) };
            for (int q = 0; q < 3; q++) {                                  /* scale by |r12| so a zero of r_total (anti-reflection thickness) is not divided by */
                wr_cplx F = wr_light_field(&img, P[q], 0);
                e = fmax(e, wr_cabs(wr_csub(wr_transport_field(&tr, 0, P[q], NULL), wr_cmul(rt, F))) / (0.2 * wr_cabs(F)));
            }
            worst = fmax(worst, e);
            wled = fmax(wled, fabs(tr.ledger.escaped + tr.ledger.cut + tr.ledger.pruned - tr.ledger.in) / tr.ledger.in);
            wmis = fmax(wmis, fabs(tr.ledger.mismatch) / tr.ledger.in);
            printf("   d = %.4f um: |r_total|^2 = %.4f, error %.2e, ledger: escaped %.6f cut %.1e pruned %.1e\n", d * 1e6, wr_cabs2(rt), e,
                   tr.ledger.escaped / tr.ledger.in, tr.ledger.cut / tr.ledger.in, tr.ledger.pruned / tr.ledger.in);
            wr_transport_free(&tr); wr_scene_free(&s);
        }
        printf("   worst field error (relative to |r_12| times the beam) %.2e, worst ledger imbalance %.1e, worst interface flux mismatch %.1e\n", worst, wled, wmis);
        CHECK(worst < 3e-3); CHECK(wled < 1e-10); CHECK(wmis < 1e-13);
    }

    /* ---- 4. Slab: coherent reflected and transmitted POWER from the fields vs the Phase 3 R and T -------------- */
    {
        const double nre = 1.5;
        for (int i = 0; i < 3; i++) {
            double d = 20e-6 + (LAM / (2 * nre)) * i / 4.0;
            wr_scene s; slab_scene(&s, d, nre, 0.0);
            wr_tsurface ts = wr_tsurface_make(0, wr_v3(0, 0, 0), 0.2e-3); wr_tparams par = wr_tparams_default(1.0e-6); par.max_depth = 14;
            wr_transport tr; CHECK(wr_transport_build(&s, 0, 0, &ts, 1, &par, &tr, err, sizeof err));
            enum { NR = 32 };
            double drho = 200e-6 / NR, PR = 0, PT = 0;
            for (int q = 0; q <= NR; q++) {
                double rho = q * drho, w = (q == 0 || q == NR) ? 1.0 : ((q & 1) ? 4.0 : 2.0);
                double fr = wr_cabs2(wr_transport_field(&tr, 0, wr_v3(rho, 0, 3e-3), NULL));
                double ft = wr_cabs2(wr_transport_field(&tr, 0, wr_v3(rho, 0, -d - 3e-3), NULL));
                PR += w * WR_TWO_PI * rho * fr * drho / 3.0; PT += w * WR_TWO_PI * rho * ft * drho / 3.0;
            }
            double Pin = WR_PI * 60e-6 * 60e-6 / 2.0;
            wr_rt x = wr_layer_airy(1.0, nre, 1.0, d, LAM);
            double Rw = wr_layer_reflectance(x), Tw = wr_layer_transmittance(x, 1.0, 1.0);
            printf("chain: slab d = %.4f um, coherent power from the field: R = %.5f (Airy %.5f), T = %.5f (Airy %.5f), R+T = %.5f\n", d * 1e6, PR / Pin, Rw, PT / Pin, Tw, (PR + PT) / Pin);
            CHECK(fabs(PR / Pin - Rw) < 2e-3); CHECK(fabs(PT / Pin - Tw) < 2e-3); CHECK(fabs((PR + PT) / Pin - 1.0) < 2e-3);
            wr_transport_free(&tr); wr_scene_free(&s);
        }
    }

    /* ---- 5. Absorbing slab (kappa = 0.002): phase and decay along the legs, complex-index Fabry-Perot -------- */
    {
        const double d = 40e-6; double worst = 0.0;
        wr_cplx n = wr_c(1.5, 0.002);
        for (int i = 0; i < 2; i++) {
            double dd = d + (LAM / 3.0) * i / 2.0;
            wr_scene s; slab_scene(&s, dd, 1.5, 0.002);
            wr_tsurface ts = wr_tsurface_make(0, wr_v3(0, 0, 0), 0.2e-3); wr_tparams par = wr_tparams_default(1.0e-6); par.max_depth = 14;
            wr_transport tr; CHECK(wr_transport_build(&s, 0, 0, &ts, 1, &par, &tr, err, sizeof err));
            wr_light img = wr_light_gaussian("img", wr_v3(0, 0, 0), wr_v3(0, 0, 1), 60e-6, LAM, 1.0);
            wr_cplx rt = slab_r(LAM, n, dd);
            wr_vec3 P = wr_v3(0, 0, 3e-3);
            double e = rel(wr_transport_field(&tr, 0, P, NULL), wr_cmul(rt, wr_light_field(&img, P, 0)));
            worst = fmax(worst, e);
            double lost = tr.ledger.absorbed / tr.ledger.in;
            double bal = fabs(tr.ledger.escaped + tr.ledger.cut + tr.ledger.pruned + tr.ledger.absorbed + tr.ledger.absorber + tr.ledger.mismatch - tr.ledger.in) / tr.ledger.in;
            printf("chain: absorbing slab d = %.3f um: |r_total|^2 = %.5f, field error %.2e, absorbed along legs (incoherent paths) %.4f of the power, ledger identity %.1e, interface flux mismatch %.1e\n",
                   dd * 1e6, wr_cabs2(rt), e, lost, bal, tr.ledger.mismatch / tr.ledger.in);
            CHECK(lost > 0.05 && bal < 1e-10);
            wr_transport_free(&tr); wr_scene_free(&s);
        }
        CHECK(worst < 3e-3);
    }

    /* ---- 6. Michelson interferometer built from a splitter, two mirrors and a Gaussian beam -------------------- */
    {
        const double R = 0.5, LA = 0.4e-3, D = 1.5e-3, w0 = 60e-6, zR = WR_PI * w0 * w0 / LAM;
        wr_vec3 nbs = wr_v3_normalize(wr_v3(-1, 1, 0)), nA = wr_v3(0, -1, 0);
        wr_cplx rbs = wr_c(0, sqrt(R)), tbs = wr_c(sqrt(1 - R), 0);
        /* The chain follows the two arms as plane-wave tubes (no diffraction over the 2 L = 0.8 mm of the arms), only the
         * last leg D is diffracted; the unfolded Gaussian beam diffracts over 2 L + D. The two differ by the known
         * factor (1 + (z_ref/zR)^2) / (1 + (D/zR)^2) in intensity (beam width), which is what the test expects. */
        double fac = (1 + (2 * LA + D) * (2 * LA + D) / (zR * zR)) / (1 + D * D / (zR * zR));
        printf("chain: Michelson (splitter R = 0.5, arms 0.4 mm, Gaussian beam w0 = 60 um, ports 1.5 mm from the splitter), mirror B moved by delta\n");
        printf("   delta/lambda   I(port 1)   reference    I(port 2)   reference    I1 + I2\n");
        double I1[5], I2[5], wr_ = 0.0, wl = 0.0, wm = 0.0, ratio_lo = 1e9, ratio_hi = 0.0;
        for (int i = 0; i < 5; i++) {
            double delta = LAM * i / 16.0, LB = LA + delta;
            wr_scene s; CHECK(wr_scene_init(&s));
            int mb = mat(&s, wr_material_splitter("bs", R)), mm = mat(&s, wr_material_mirror("mirror"));
            CHECK(wr_scene_add_plane(&s, "bs", mb, wr_v3(0, 0, 0), nbs, err, sizeof err) >= 0);
            CHECK(wr_scene_add_plane(&s, "mirrorA", mm, wr_v3(0, LA, 0), nA, err, sizeof err) >= 0);
            CHECK(wr_scene_add_plane(&s, "mirrorB", mm, wr_v3(LB, 0, 0), wr_v3(-1, 0, 0), err, sizeof err) >= 0);
            CHECK(add_light(&s, wr_light_gaussian("beam", wr_v3(0, 0, 0), wr_v3(1, 0, 0), w0, LAM, 1.0)) >= 0);
            wr_tsurface ts = wr_tsurface_make(0, wr_v3(0, 0, 0), 0.17e-3); wr_tparams par = wr_tparams_default(1.0e-6); par.max_depth = 6;
            wr_transport tr; CHECK(wr_transport_build(&s, 0, 0, &ts, 1, &par, &tr, err, sizeof err));
            wr_vec3 P1 = wr_v3(0, -D, 0), P2 = wr_v3(-D, 0, 0);
            I1[i] = wr_cabs2(wr_transport_field(&tr, 0, P1, NULL)); I2[i] = wr_cabs2(wr_transport_field(&tr, 0, P2, NULL));
            wr_vec3 o = wr_v3(0, 0, 0), dd = wr_v3(1, 0, 0), nB = wr_v3(-1, 0, 0);
            wr_vec3 pA = refl_pt(refl_pt(o, o, nbs), wr_v3(0, LA, 0), nA), dA = refl_dir(refl_dir(dd, nbs), nA);
            wr_vec3 pA2 = refl_pt(pA, o, nbs), dA2 = refl_dir(dA, nbs);
            wr_vec3 pB = refl_pt(o, wr_v3(LB, 0, 0), nB), dB = refl_dir(dd, nB);
            wr_vec3 pB1 = refl_pt(pB, o, nbs), dB1 = refl_dir(dB, nbs);
            wr_light lA = wr_light_gaussian("a", pA, dA, w0, LAM, 1.0), lA2 = wr_light_gaussian("a2", pA2, dA2, w0, LAM, 1.0);
            wr_light lB = wr_light_gaussian("b", pB, dB, w0, LAM, 1.0), lB1 = wr_light_gaussian("b1", pB1, dB1, w0, LAM, 1.0);
            wr_cplx cA1 = wr_cmul(wr_cmul(rbs, wr_c(-1, 0)), tbs), cB1 = wr_cmul(wr_cmul(tbs, wr_c(-1, 0)), rbs);
            wr_cplx cA2 = wr_cmul(wr_cmul(rbs, wr_c(-1, 0)), rbs), cB2 = wr_cmul(wr_cmul(tbs, wr_c(-1, 0)), tbs);
            double r1 = wr_cabs2(wr_cadd(wr_cmul(cA1, wr_light_field(&lA, P1, 0)), wr_cmul(cB1, wr_light_field(&lB1, P1, 0))));
            double r2 = wr_cabs2(wr_cadd(wr_cmul(cA2, wr_light_field(&lA2, P2, 0)), wr_cmul(cB2, wr_light_field(&lB, P2, 0))));
            double ref1 = r1 * fac, ref2 = r2 * fac;
            wr_ = fmax(wr_, fmax(fabs(I1[i] - ref1), fabs(I2[i] - ref2)) / (r1 + r2));
            if (I1[i] > 1e-3) { ratio_lo = fmin(ratio_lo, I1[i] / r1); ratio_hi = fmax(ratio_hi, I1[i] / r1); }
            wl = fmax(wl, fabs(tr.ledger.escaped + tr.ledger.cut + tr.ledger.pruned - tr.ledger.in) / tr.ledger.in);
            wm = fmax(wm, fabs(tr.ledger.mismatch) / tr.ledger.in);
            printf("   %.4f        %.6f    %.6f     %.6f    %.6f     %.6f\n", delta / LAM, I1[i], r1, I2[i], r2, I1[i] + I2[i]);
            wr_transport_free(&tr); wr_scene_free(&s);
        }
        double smin = 1e9, smax = 0.0;
        for (int i = 0; i < 5; i++) { double sm = I1[i] + I2[i]; smin = fmin(smin, sm); smax = fmax(smax, sm); }
        double mn = I1[4], V1 = (I1[0] - mn) / (I1[0] + mn);
        printf("   the table's 'reference' is the exact unfolded Gaussian beam; transport / reference = %.5f at every delta (spread %.1e), expected %.5f from the neglected diffraction over the arms\n",
               0.5 * (ratio_lo + ratio_hi), (ratio_hi - ratio_lo) / ratio_lo, fac);
        printf("   worst |I - I_ref x factor| / (I1 + I2) = %.2e; I1 + I2 varies by %.2e over the scan (two ports conserve power); visibility at port 1 = %.5f; ledger imbalance %.1e, flux mismatch %.1e\n",
               wr_, (smax - smin) / smax, V1, wl, wm);
        CHECK(wr_ < 1e-3); CHECK((smax - smin) / smax < 2e-3); CHECK(V1 > 0.999); CHECK(wl < 1e-10); CHECK(wm < 1e-13);
        CHECK((ratio_hi - ratio_lo) / ratio_lo < 1e-3); CHECK(fabs(0.5 * (ratio_lo + ratio_hi) / fac - 1.0) < 5e-4);
        CHECK(I1[0] > 100 * I2[0]);                                         /* bright and dark port at delta = 0 */
    }

    /* ---- 7. Michelson with a tilted mirror: straight fringes across the output beam ------------------------------ */
    {
        const double R = 0.5, LA = 0.3e-3, D = 1.2e-3, w0 = 100e-6, zR = WR_PI * w0 * w0 / LAM, alpha = 3e-3;
        wr_vec3 nbs = wr_v3_normalize(wr_v3(-1, 1, 0)), nA = wr_v3(0, -1, 0), nB = wr_v3(-cos(alpha), -sin(alpha), 0);
        wr_cplx rbs = wr_c(0, sqrt(R)), tbs = wr_c(sqrt(1 - R), 0);
        double fac = (1 + (2 * LA + D) * (2 * LA + D) / (zR * zR)) / (1 + D * D / (zR * zR));
        wr_scene s; CHECK(wr_scene_init(&s));
        int mb = mat(&s, wr_material_splitter("bs", R)), mm = mat(&s, wr_material_mirror("mirror"));
        CHECK(wr_scene_add_plane(&s, "bs", mb, wr_v3(0, 0, 0), nbs, err, sizeof err) >= 0);
        CHECK(wr_scene_add_plane(&s, "mirrorA", mm, wr_v3(0, LA, 0), nA, err, sizeof err) >= 0);
        CHECK(wr_scene_add_plane(&s, "mirrorB", mm, wr_v3(LA, 0, 0), nB, err, sizeof err) >= 0);
        CHECK(add_light(&s, wr_light_gaussian("beam", wr_v3(0, 0, 0), wr_v3(1, 0, 0), w0, LAM, 1.0)) >= 0);
        wr_tsurface ts = wr_tsurface_make(0, wr_v3(0, 0, 0), 0.3e-3); wr_tparams par = wr_tparams_default(1.0e-6); par.max_depth = 6;
        wr_transport tr; CHECK(wr_transport_build(&s, 0, 0, &ts, 1, &par, &tr, err, sizeof err));
        wr_vec3 o = wr_v3(0, 0, 0), dd = wr_v3(1, 0, 0);
        wr_vec3 pA = refl_pt(refl_pt(o, o, nbs), wr_v3(0, LA, 0), nA), dA = refl_dir(refl_dir(dd, nbs), nA);
        wr_vec3 pB = refl_pt(o, wr_v3(LA, 0, 0), nB), dB = refl_dir(dd, nB);
        wr_vec3 pB1 = refl_pt(pB, o, nbs), dB1 = refl_dir(dB, nbs);
        wr_light lA = wr_light_gaussian("a", pA, dA, w0, LAM, 1.0), lB1 = wr_light_gaussian("b1", pB1, dB1, w0, LAM, 1.0);
        wr_cplx cA1 = wr_cmul(wr_cmul(rbs, wr_c(-1, 0)), tbs), cB1 = wr_cmul(wr_cmul(tbs, wr_c(-1, 0)), rbs);
        enum { NX = 41 };
        double worst = 0.0, pk = 0.0, Imax = 0.0, Imin = 1e9, spread = 0.0, lo = 1e9, hi = 0.0;
        double Is[NX], Ir[NX];
        for (int i = 0; i < NX; i++) {
            wr_vec3 P = wr_v3(-200e-6 + 10e-6 * i, -D, 0);
            Is[i] = wr_cabs2(wr_transport_field(&tr, 0, P, NULL));
            Ir[i] = wr_cabs2(wr_cadd(wr_cmul(cA1, wr_light_field(&lA, P, 0)), wr_cmul(cB1, wr_light_field(&lB1, P, 0)))) * fac;
            pk = fmax(pk, Ir[i]);
        }
        for (int i = 0; i < NX; i++) { worst = fmax(worst, fabs(Is[i] - Ir[i]) / pk); if (Ir[i] > 0.05 * pk) { lo = fmin(lo, Is[i] / Ir[i]); hi = fmax(hi, Is[i] / Ir[i]); } Imax = fmax(Imax, Is[i]); Imin = fmin(Imin, Is[i]); }
        /* fringe period from the zero crossings of the intensity minus its local mean is overkill: compare with lambda / sin(2 alpha) via the reference phase */
        double period = LAM / sin(2 * alpha);
        (void)spread;
        printf("chain: Michelson, mirror B tilted by %.1f mrad: expected fringe period lambda / sin(2 alpha) = %.1f um over a %.0f um line, w0 = 100 um\n", alpha * 1e3, period * 1e6, 400.0);
        printf("   intensity along the line vs the exact unfolded beam: worst difference %.2e of the peak; transport / reference stays within [%.4f, %.4f] where the intensity exceeds 5%% of the peak (the arms' diffraction is neglected, here a 5e-4 effect)\n", worst, lo, hi);
        CHECK(worst < 2.5e-3); CHECK(Imin < 0.02 * Imax);
        wr_transport_free(&tr); wr_scene_free(&s);
    }

    /* ---- 8. The near-field wall (why Newton's rings are not done by brute force) --------------------------------- */
    {
        wr_scene s; CHECK(wr_scene_init(&s));
        int mi = mat(&s, wr_material_mirror("mirror"));
        CHECK(wr_scene_add_plane(&s, "mirror", mi, wr_v3(0, 0, 0), wr_v3(0, 0, 1), err, sizeof err) >= 0);
        CHECK(add_light(&s, wr_light_gaussian("b", wr_v3(0, 0, 0), wr_v3(0, 0, -1), 60e-6, LAM, 1.0)) >= 0);
        wr_light img = wr_light_gaussian("i", wr_v3(0, 0, 0), wr_v3(0, 0, 1), 60e-6, LAM, 1.0);
        wr_vec3 P = wr_v3(20e-6, 0, 20e-6);
        wr_cplx ex = wr_cscale(wr_light_field(&img, P, 0), -1.0);
        double hs[2] = { 0.7e-6, 0.35e-6 }, er[2]; size_t np[2];
        for (int i = 0; i < 2; i++) {
            wr_tsurface ts = wr_tsurface_make(0, wr_v3(0, 0, 0), 0.2e-3); wr_tparams par = wr_tparams_default(hs[i]);
            wr_transport tr; CHECK(wr_transport_build(&s, 0, 0, &ts, 1, &par, &tr, err, sizeof err));
            wr_kdiag d; er[i] = rel(wr_transport_field(&tr, 0, P, &d), ex); np[i] = tr.g[0].n;
            printf("chain: receiver 20 um above a mirror lit by a 60 um beam: pitch %.2f um (%zu patches): error %.2e, phase step %.2f\n", hs[i] * 1e6, np[i], er[i], d.max_phase_step);
            wr_transport_free(&tr);
        }
        printf("   the 3 mm-distance results use 0.7 to 1 um; 20 um from the surface a 0.7 um pitch is wrong by %.0f%% and 0.35 um (4x the patches) is needed:\n"
               "   an image of a 6 mm x 6 mm region at this resolution is ~3e8 patches per surface, which is why Newton's rings wait for a local or accelerated evaluation (5e)\n", 100 * er[0]);
        CHECK(er[0] > 0.3); CHECK(er[1] < 1e-2);                             /* sampling too coarse for the near field gives garbage, as the diagnostic says */
        wr_scene_free(&s);
    }
    TEST_REPORT("chain");
}
