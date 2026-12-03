/* Validation: PLT Gaussian beams and their cone envelopes (Phase 5g-2; include/wr_beam.h).
 *
 * References: Steinberg & Pharr 2026 (published version) Eqs. 11-21; textbook Gaussian beam optics; the repository's wr_light_gaussian
 * (separate code implementing the same textbook formulas, so this checks consistency, not a measurement). Properties marked DERIVED are not printed in the paper's text (see wr_beam.h).
 *  1. construction and rejected input; waist beam has Sigma = w0^2 / 2 and the minimum-uncertainty product 1/2
 *  2. Eqs. 19, 20: propagation shifts r0 by z d, rho by z / k, leaves Var_k; Var_x from Eq. 16; semigroup; uncertainty relation
 *  3. textbook Gaussian beam: w(z)^2 = w0^2 (1 + (z / z_R)^2), z_R = k w0^2 / 2, from Var_x
 *  4. intensity profile against the repository's wr_light_gaussian (separate code, same textbook formulas) at several (r, z)
 *  5. power: the intensity integrates to P over the plane (elliptical, propagated beam)
 *  6. DERIVED envelope: the n-sigma cone contains the n-sigma ellipse for all z >= 0, touches it at z = 0, is at most sqrt(2) wider;
 *     opening angle unchanged by propagation; a * tan(alpha) = n^2 / (2 k) at rho = 0
 */
#define _XOPEN_SOURCE 700
#include <stdio.h>
#include <math.h>
#include "wr_test.h"
#include "wr_beam.h"
#include "wr_light.h"

static unsigned long long rs = 1234567890123456789ULL;
static double rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (double)(rs >> 11) / 9007199254740992.0; }
static double rr(double lo, double hi) { return lo + (hi - lo) * rnd(); }

static wr_beam rand_beam(void)
{
    wr_beam b; char e[100];
    wr_vec3 d = wr_v3(rr(-1, 1), rr(-1, 1), rr(-1, 1)); if (wr_v3_len2(d) < 1e-3) d = wr_v3(0, 0, 1);
    double lam = rr(0.4e-6, 0.8e-6), w0a = rr(5e-6, 200e-6), w0b = rr(5e-6, 200e-6);
    if (!wr_beam_make_waist(&b, wr_v3(rr(-1, 1), rr(-1, 1), rr(-1, 1)), d, wr_v3(rr(-1, 1), rr(-1, 1), rr(-1, 1)), lam, w0a, w0b, e, sizeof e)) b = (wr_beam){0};
    return b;
}

int main(void)
{
    char err[200]; const double LAM = 0.5e-6, PI = 3.14159265358979323846;

    /* ===== 1. construction ===== */
    {
        wr_beam b; double ua, ub;
        CHECK(wr_beam_make_waist(&b, wr_v3(0, 0, 0), wr_v3(0, 0, 1), wr_v3(1, 0, 0), LAM, 60e-6, 30e-6, err, sizeof err));
        CHECK_NEAR(b.sa, 0.5 * 60e-6 * 60e-6, 1e-24); CHECK_NEAR(b.sb, 0.5 * 30e-6 * 30e-6, 1e-24); CHECK(b.rho == 0.0);
        CHECK_NEAR(b.k, 2 * PI / LAM, 1e-6);
        wr_beam_uncertainty(&b, &ua, &ub);
        CHECK_NEAR(ua, 0.5, 1e-15); CHECK_NEAR(ub, 0.5, 1e-15);                   /* minimum uncertainty at sourcing */
        CHECK_NEAR(wr_beam_radius_a(&b), 60e-6, 1e-20); CHECK_NEAR(wr_beam_radius_b(&b), 30e-6, 1e-20);
        wr_beam t;
        CHECK(!wr_beam_make(&t, wr_v3(0, 0, 0), wr_v3(0, 0, 1), wr_v3(1, 0, 0), 0.0, 1, 1, 0, err, sizeof err));
        CHECK(!wr_beam_make(&t, wr_v3(0, 0, 0), wr_v3(0, 0, 1), wr_v3(1, 0, 0), 1e7, 0.0, 1, 0, err, sizeof err));
        CHECK(!wr_beam_make(&t, wr_v3(0, 0, 0), wr_v3(0, 0, 1), wr_v3(1, 0, 0), 1e7, 1, 1, -1, err, sizeof err));
        CHECK(!wr_beam_make(&t, wr_v3(0, 0, 0), wr_v3(0, 0, 0), wr_v3(1, 0, 0), 1e7, 1, 1, 0, err, sizeof err));
        CHECK(!wr_beam_make_waist(&t, wr_v3(0, 0, 0), wr_v3(0, 0, 1), wr_v3(1, 0, 0), -1, 1e-5, 1e-5, err, sizeof err));
    }

    /* ===== 2. Eqs. 19, 20 ===== */
    {
        double worst_pos = 0, worst_rho = 0, worst_var = 0, worst_semi = 0, worst_k = 0, minu = 1e9;
        for (int i = 0; i < 2000; i++) {
            wr_beam b = rand_beam(), p, q, s; double z = rr(0, 0.5), z2 = rr(0, 0.5);
            double xa0, xb0, ka0, kb0; wr_beam_var_x(&b, &xa0, &xb0); wr_beam_var_k(&b, &ka0, &kb0);
            wr_beam_propagate(&b, z, &p);
            worst_pos = fmax(worst_pos, wr_v3_len(wr_v3_sub(p.x0, wr_v3_madd(b.x0, b.d, z))));
            worst_rho = fmax(worst_rho, fabs(p.rho - z / b.k) / (z / b.k + 1e-30));
            double xa, xb, ka, kb; wr_beam_var_x(&p, &xa, &xb); wr_beam_var_k(&p, &ka, &kb);
            double ea = (z / b.k) * (z / b.k) / (2 * b.sa) + 0.5 * b.sa, eb = (z / b.k) * (z / b.k) / (2 * b.sb) + 0.5 * b.sb;   /* Eq. 20 with rho = 0 */
            worst_var = fmax(worst_var, fmax(fabs(xa - ea) / ea, fabs(xb - eb) / eb));
            worst_k = fmax(worst_k, fmax(fabs(ka - ka0) / ka0, fabs(kb - kb0) / kb0));
            wr_beam_propagate(&p, z2, &q); wr_beam_propagate(&b, z + z2, &s);
            worst_semi = fmax(worst_semi, fmax(fabs(q.rho - s.rho) / s.rho, wr_v3_len(wr_v3_sub(q.x0, s.x0))));
            double ua, ub; wr_beam_uncertainty(&q, &ua, &ub); minu = fmin(minu, fmin(ua, ub));
        }
        printf("beam: Eqs. 19-20 on 2000 random beams: r0 shift %.1e, rho = z/k %.1e, Var_x vs Eq. 20 %.1e, Var_k unchanged %.1e, semigroup %.1e; smallest sqrt(Var_x Var_k) %.12f (>= 1/2)\n",
               worst_pos, worst_rho, worst_var, worst_k, worst_semi, minu);
        CHECK(worst_pos < 1e-14 && worst_rho < 1e-14 && worst_var < 1e-12 && worst_k == 0.0 && worst_semi < 1e-12 && minu >= 0.5 - 1e-12);
        wr_beam b, p; CHECK(wr_beam_make_waist(&b, wr_v3(0, 0, 0), wr_v3(0, 0, 1), wr_v3(1, 0, 0), LAM, 50e-6, 50e-6, err, sizeof err));
        CHECK(!wr_beam_propagate(&b, -1e-9, &p) && !wr_beam_propagate(&b, NAN, &p));
    }

    /* ===== 3. textbook Gaussian beam ===== */
    {
        double worst = 0;
        for (int i = 0; i < 2000; i++) {
            double lam = rr(0.4e-6, 0.8e-6), w0 = rr(5e-6, 300e-6), z = rr(0, 5.0); wr_beam b, p; char e[100];
            wr_beam_make_waist(&b, wr_v3(0, 0, 0), wr_v3(0, 0, 1), wr_v3(1, 0, 0), lam, w0, w0, e, sizeof e);
            wr_beam_propagate(&b, z, &p);
            double zR = b.k * w0 * w0 / 2.0, w = w0 * sqrt(1.0 + (z / zR) * (z / zR));
            worst = fmax(worst, fabs(wr_beam_radius_a(&p) - w) / w);
        }
        printf("beam: radius 2 sqrt(Var_x) vs w0 sqrt(1 + (z / z_R)^2), z_R = k w0^2 / 2, 2000 random beams: worst relative difference %.1e\n", worst);
        CHECK(worst < 1e-12);
    }

    /* ===== 4. against the repository's Gaussian beam ===== */
    {
        const double w0 = 60e-6, A = 1.0; double e = 0, pk = 0;
        wr_light g = wr_light_gaussian("g", wr_v3(0, 0, 0), wr_v3(0, 0, 1), w0, LAM, A);
        wr_beam b; CHECK(wr_beam_make_waist(&b, wr_v3(0, 0, 0), wr_v3(0, 0, 1), wr_v3(1, 0, 0), LAM, w0, w0, err, sizeof err));
        const double P = PI * w0 * w0 * A * A / 2.0;                    /* power of the repository's beam */
        const double zs[] = { 0.0, 1e-3, 5e-3, 2e-2, 5e-2 };
        for (int iz = 0; iz < 5; iz++) {
            wr_beam p; wr_beam_propagate(&b, zs[iz], &p);
            for (int ir = 0; ir < 12; ir++) {
                double x = 12e-6 * ir, y = 7e-6 * ir;
                double Ir = wr_cabs2(wr_light_field(&g, wr_v3(x, y, zs[iz]), 0));
                double Ib = wr_beam_intensity(&p, P, wr_v3(x, y, zs[iz]));
                pk = fmax(pk, Ir); e = fmax(e, fabs(Ib - Ir));
            }
        }
        printf("beam: intensity of the beam (Eq. 12) vs wr_light_gaussian, w0 = 60 um, z up to 50 mm, radii up to 160 um: worst difference / peak %.1e\n", e / pk);
        CHECK(e < 1e-4 * pk);
    }

    /* ===== 5. power ===== */
    {
        wr_beam b, p; CHECK(wr_beam_make_waist(&b, wr_v3(0, 0, 0), wr_v3(0.3, -0.2, 1), wr_v3(1, 0, 0), LAM, 40e-6, 80e-6, err, sizeof err));
        wr_beam_propagate(&b, 0.05, &p);
        const double P = 3.7; const int N = 600; const double L = 4.0 * fmax(wr_beam_radius_a(&p), wr_beam_radius_b(&p)), h = 2 * L / N;
        double sum = 0;
        for (int j = 0; j < N; j++)
            for (int i = 0; i < N; i++) {
                double u = -L + (i + 0.5) * h, v = -L + (j + 0.5) * h;
                sum += wr_beam_intensity(&p, P, wr_v3_madd(wr_v3_madd(p.x0, p.ua, u), p.ub, v)) * h * h;
            }
        printf("beam: integral of the intensity over the plane (astigmatic, propagated 50 mm) = %.9f vs P = %.9f (rel. %.1e)\n", sum, P, fabs(sum / P - 1));
        CHECK(fabs(sum / P - 1) < 1e-8);
    }

    /* ===== 6. DERIVED envelope ===== */
    {
        double worst_touch = 0, minratio = 1e9, maxratio = 0, tanchg = 0, prod = 0; int inside_bad = 0, n = 0;
        for (int i = 0; i < 3000; i++) {
            wr_beam b = rand_beam(); wr_cone c, cp; char e[100]; double ns = rr(1.0, 4.0);
            if (rnd() < 0.5) { wr_beam t; wr_beam_propagate(&b, rr(0, 0.5), &t); b = t; }       /* also beams with rho > 0 */
            CHECK(wr_beam_to_cone(&b, ns, &c, e, sizeof e));
            double xa, xb; wr_beam_var_x(&b, &xa, &xb);
            worst_touch = fmax(worst_touch, fmax(fabs(c.a - ns * sqrt(xa)) / c.a, fabs(c.b - ns * sqrt(xb)) / c.b));
            for (int j = 0; j < 20; j++) {
                double z = rr(0, 20.0) * b.k * b.sa * 4.0 / b.k + rr(0, 1.0);                      /* up to many Rayleigh-like lengths */
                wr_beam q; wr_beam_propagate(&b, z, &q);
                double qa, qb; wr_beam_var_x(&q, &qa, &qb); double A, B; wr_cone_semi_axes(&c, z, &A, &B);
                double ra = A / (ns * sqrt(qa)), rb = B / (ns * sqrt(qb));
                if (ra < 1.0 - 1e-12 || rb < 1.0 - 1e-12) inside_bad++;
                minratio = fmin(minratio, fmin(ra, rb)); maxratio = fmax(maxratio, fmax(ra, rb)); n++;
            }
            wr_beam q; double z = rr(0, 0.5); wr_beam_propagate(&b, z, &q); wr_beam_to_cone(&q, ns, &cp, e, sizeof e);
            tanchg = fmax(tanchg, fmax(fabs(cp.tan_a - c.tan_a) / c.tan_a, fabs(cp.tan_b - c.tan_b) / c.tan_b));
        }
        for (int i = 0; i < 1000; i++) {
            wr_beam b = rand_beam(); wr_cone c; char e[100]; wr_beam_to_cone(&b, 3.0, &c, e, sizeof e);
            prod = fmax(prod, fmax(fabs(c.a * c.tan_a - 9.0 / (2 * b.k)) * b.k, fabs(c.b * c.tan_b - 9.0 / (2 * b.k)) * b.k));
        }
        printf("beam: n-sigma cone vs n-sigma ellipse over %d random (beam, z): ratio in [%.6f, %.6f] (bounds 1 and sqrt 2 = 1.414214), outside %d; at the origin %.1e; opening angle after propagation %.1e; a tan(alpha) vs 9/2k at rho = 0 %.1e\n",
               n, minratio, maxratio, inside_bad, worst_touch, tanchg, prod);
        CHECK(inside_bad == 0 && minratio >= 1.0 - 1e-12 && maxratio <= sqrt(2.0) + 1e-9 && worst_touch < 1e-14 && tanchg < 1e-12 && prod < 1e-12);
        CHECK(!wr_beam_to_cone(&(wr_beam){0}, 0.0, &(wr_cone){0}, err, sizeof err));
    }

    TEST_REPORT("beam");
}
