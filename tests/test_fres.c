#include "wr_test.h"
#include "wr_rng.h"
#include "wr_fres.h"
#include "wr_film.h"
#include "wr_optics.h"

int main(void)
{
    /* 1. Normal incidence agrees with the Phase 3 formulas; s and p coincide there (sign convention). */
    {
        double pairs[][2] = {{1.0, 1.5}, {1.5, 1.0}, {1.0, 1.33}, {1.7, 1.2}, {1.0, 1.0}};
        for (int i = 0; i < 5; i++) {
            wr_fresnel f;
            CHECK(wr_fres_eval(pairs[i][0], wr_c(pairs[i][1], 0.0), 1.0, &f));
            double r = wr_fresnel_r_normal(pairs[i][0], pairs[i][1]), t = wr_fresnel_t_normal(pairs[i][0], pairs[i][1]);
            CHECK_NEAR(f.rs.re, r, 1e-15); CHECK_NEAR(f.rp.re, r, 1e-15);
            CHECK_NEAR(f.ts.re, t, 1e-15); CHECK_NEAR(f.tp.re, t, 1e-15);
            CHECK_NEAR(f.rs.im, 0.0, 1e-15);
        }
    }
    /* 2. Energy: R + T = 1 for random angles, real and complex n_t, both polarizations. */
    {
        wr_rng g = {12345}; double worst = 0.0; int tir = 0;
        for (int i = 0; i < 40000; i++) {
            double ni = wr_rng_range(&g, 1.0, 2.5), n = wr_rng_range(&g, 0.1, 4.0);
            double kap = (i % 2) ? wr_rng_range(&g, 0.0, 5.0) : 0.0, ci = wr_rng_range(&g, 1e-3, 1.0);
            wr_fresnel f;
            CHECK(wr_fres_eval(ni, wr_c(n, kap), ci, &f));
            double es = fabs(f.Rs + f.Ts - 1.0), ep = fabs(f.Rp + f.Tp - 1.0);
            worst = fmax(worst, fmax(es, ep));
            if (kap == 0.0 && f.Ts == 0.0) tir++;
        }
        printf("fres: max |R+T-1| over 40000 random cases (real and complex n_t) = %.2e (%d TIR cases)\n", worst, tir);
        CHECK(worst < 1e-12);
        CHECK(tir > 100);
    }
    /* 3. Brewster angle: r_p = 0 at tan(theta) = n_t / n_i. */
    {
        double ni = 1.0, nt = 1.5, tb = atan(nt / ni);
        wr_fresnel f; CHECK(wr_fres_eval(ni, wr_c(nt, 0.0), cos(tb), &f));
        CHECK_NEAR(wr_cabs(f.rp), 0.0, 1e-15);
        CHECK(f.Rs > 0.1);                                         /* s is still reflected (14.8%) */
        printf("fres: Brewster %.3f deg, |r_p| = %.1e, R_s = %.4f\n", tb * 180 / WR_PI, wr_cabs(f.rp), f.Rs);
    }
    /* 4. Total internal reflection: |r| = 1, T = 0, phases against the closed forms. */
    {
        double ni = 1.5, nt = 1.0, n = nt / ni, worst = 0.0;
        for (int i = 0; i < 100; i++) {
            double th = asin(n) + (WR_PI / 2 - asin(n)) * (0.01 + 0.98 * i / 99.0);
            wr_fresnel f; CHECK(wr_fres_eval(ni, wr_c(nt, 0.0), cos(th), &f));
            double s = sqrt(sin(th) * sin(th) - n * n);
            wr_cplx es = wr_cexp_i(-2.0 * atan(s / cos(th)));
            wr_cplx ep = wr_cscale(wr_cexp_i(-2.0 * atan(s / (n * n * cos(th)))), -1.0);
            worst = fmax(worst, fmax(wr_cabs(wr_csub(f.rs, es)), wr_cabs(wr_csub(f.rp, ep))));
            CHECK_NEAR(f.Rs, 1.0, 1e-14); CHECK_NEAR(f.Rp, 1.0, 1e-14);
            CHECK(f.Ts == 0.0 && f.Tp == 0.0);
            CHECK(f.cos_t.im > 0.0);                               /* evanescent, decaying branch */
        }
        printf("fres: TIR phases vs closed form, max complex error %.2e\n", worst);
        CHECK(worst < 1e-13);
    }
    /* 5. Snell consistency and Stokes relations (lossless): r' = -r and t t' = 1 - r^2 for the reverse path. */
    {
        wr_rng g = {777}; double ws = 0.0, wk = 0.0;
        for (int i = 0; i < 5000; i++) {
            double ni = wr_rng_range(&g, 1.0, 1.6), nt = wr_rng_range(&g, 1.0, 2.2), ci = wr_rng_range(&g, 0.05, 1.0);
            wr_fresnel f; CHECK(wr_fres_eval(ni, wr_c(nt, 0.0), ci, &f));
            double st = (ni / nt) * sqrt(1.0 - ci * ci);
            if (st >= 1.0) continue;
            ws = fmax(ws, fabs(sqrt(1.0 - f.cos_t.re * f.cos_t.re) - st));
            wr_fresnel b; CHECK(wr_fres_eval(nt, wr_c(ni, 0.0), f.cos_t.re, &b));
            wk = fmax(wk, fmax(wr_cabs(wr_cadd(f.rs, b.rs)), wr_cabs(wr_cadd(f.rp, b.rp))));
            wk = fmax(wk, fabs(f.ts.re * b.ts.re - (1.0 - f.rs.re * f.rs.re)));
            wk = fmax(wk, fabs(f.tp.re * b.tp.re - (1.0 - f.rp.re * f.rp.re)));
        }
        printf("fres: Snell sin(theta_t) error %.1e, Stokes relations error %.1e\n", ws, wk);
        CHECK(ws < 1e-14); CHECK(wk < 1e-13);
    }
    /* 6. Invalid input is rejected. */
    {
        wr_fresnel f;
        CHECK(!wr_fres_eval(0.0, wr_c(1.0, 0.0), 0.5, &f));
        CHECK(!wr_fres_eval(1.0, wr_c(1.5, 0.0), 0.0, &f));
        CHECK(!wr_fres_eval(1.0, wr_c(1.5, 0.0), 1.5, &f));
        CHECK(!wr_fres_eval(1.0, wr_c(NAN, 0.0), 0.5, &f));
    }
    TEST_REPORT("fres");
}
