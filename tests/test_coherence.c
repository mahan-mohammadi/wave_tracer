#define _XOPEN_SOURCE 700
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include "wr_test.h"
#include "wr_coherence.h"
#include "wr_sceneio.h"
#include "wr_optics.h"

static const double LAM = 0.5e-6;
#ifndef MICH_PITCH
#define MICH_PITCH 1.0e-6
#endif

static int mat(wr_scene *s, wr_material m) { char e[100]; return wr_scene_add_material(s, &m, e, sizeof e); }
static int add_light(wr_scene *s, wr_light l) { char e[100]; return wr_scene_add_light(s, &l, e, sizeof e); }
static wr_vec3 refl_pt(wr_vec3 p, wr_vec3 p0, wr_vec3 n) { return wr_v3_madd(p, n, -2.0 * wr_v3_dot(wr_v3_sub(p, p0), n)); }
static wr_vec3 refl_dir(wr_vec3 d, wr_vec3 n) { return wr_v3_madd(d, n, -2.0 * wr_v3_dot(d, n)); }

/* ---- the tilted Michelson of 5c with exact unfolded Gaussian beams as the reference ----------------------------- */
typedef struct { wr_vec3 pA, dA, pB1, dB1; wr_cplx cA1, cB1; double w0, LA, D; } mich_t;

static void mich_make(mich_t *m, double R, double LA, double D, double w0, double alpha)
{
    wr_vec3 nbs = wr_v3_normalize(wr_v3(-1, 1, 0)), nA = wr_v3(0, -1, 0), nB = wr_v3(-cos(alpha), -sin(alpha), 0);
    wr_vec3 o = wr_v3(0, 0, 0), dd = wr_v3(1, 0, 0);
    m->pA = refl_pt(refl_pt(o, o, nbs), wr_v3(0, LA, 0), nA); m->dA = refl_dir(refl_dir(dd, nbs), nA);
    wr_vec3 pB = refl_pt(o, wr_v3(LA, 0, 0), nB), dB = refl_dir(dd, nB);
    m->pB1 = refl_pt(pB, o, nbs); m->dB1 = refl_dir(dB, nbs);
    wr_cplx rbs = wr_c(0, sqrt(R)), tbs = wr_c(sqrt(1 - R), 0);
    m->cA1 = wr_cmul(wr_cmul(rbs, wr_c(-1, 0)), tbs); m->cB1 = wr_cmul(wr_cmul(tbs, wr_c(-1, 0)), rbs);
    m->w0 = w0; m->LA = LA; m->D = D;
}

/* Reference for one coherent component (wavelength lam, power fraction w). Returns I and the arm intensities. */
static double mich_I(const mich_t *m, wr_vec3 P, double lam, double w, double *IA, double *IB, double *phi)
{
    double zR = WR_PI * m->w0 * m->w0 / lam, Z = 2 * m->LA + m->D;
    double fac = (1 + Z * Z / (zR * zR)) / (1 + m->D * m->D / (zR * zR));      /* the neglected diffraction over the arms, as in 5c */
    wr_light lA = wr_light_gaussian("a", m->pA, m->dA, m->w0, lam, sqrt(w)), lB = wr_light_gaussian("b", m->pB1, m->dB1, m->w0, lam, sqrt(w));
    wr_cplx a = wr_cmul(m->cA1, wr_light_field(&lA, P, 0)), b = wr_cmul(m->cB1, wr_light_field(&lB, P, 0));
    if (IA) *IA += fac * wr_cabs2(a);
    if (IB) *IB += fac * wr_cabs2(b);
    if (phi) *phi = atan2(b.im, b.re) - atan2(a.im, a.re);
    return fac * wr_cabs2(wr_cadd(a, b));
}

int main(void)
{
    char err[300];

    /* ---- 1. the plan: sub-line grid, normalisation, sampled coherence function vs exp(-D^2 / 2 Lc^2) ---------------- */
    {
        wr_cohplan p;
        double Lc = 3e-6, opd_max = 12e-6;
        CHECK(wr_coh_plan(LAM, Lc, opd_max, 5.0, &p, err, sizeof err));
        double sw = 0.0, mk = 0.0, vk = 0.0;
        for (int j = 0; j < p.n; j++) { double k = WR_TWO_PI / p.lambda[j]; sw += p.weight[j]; mk += p.weight[j] * k; }
        for (int j = 0; j < p.n; j++) { double k = WR_TWO_PI / p.lambda[j]; vk += p.weight[j] * (k - mk) * (k - mk); }
        printf("coherence: plan for Lc = %.1f um, lambda = %.0f nm, opd up to %.0f um: %d sub-lines, dk = %.3e 1/m, revival at %.1f um, lambda %.0f..%.0f nm\n",
               Lc * 1e6, LAM * 1e9, opd_max * 1e6, p.n, p.dk, p.opd_alias * 1e6, p.lambda[p.n - 1] * 1e9, p.lambda[0] * 1e9);
        printf("   sum of weights - 1 = %.1e, mean k / k0 - 1 = %.1e, rms k spread / (1/Lc) - 1 = %.1e\n", sw - 1.0, mk / p.k0 - 1.0, sqrt(vk) * Lc - 1.0);
        CHECK(p.n % 2 == 1 && p.n > 3 && fabs(sw - 1.0) < 1e-14 && fabs(mk / p.k0 - 1.0) < 1e-14 && fabs(sqrt(vk) * Lc - 1.0) < 1e-5);
        CHECK(p.opd_alias >= (opd_max + 5.0 * Lc) * (1.0 - 1e-9));
        double worst = 0.0;
        for (int i = 0; i <= 120; i++) {
            double D = opd_max * i / 120.0;
            wr_cplx m = wr_coh_plan_mutual(&p, D), ex = wr_cscale(wr_cexp_i(wr_wrap_phase(p.k0 * D)), wr_coh_gamma(Lc, D));
            worst = fmax(worst, wr_cabs(wr_csub(m, ex)));
        }
        printf("   sampled mutual coherence vs gamma(D) exp(i k0 D), D in [0, %.0f um]: worst difference %.2e\n", opd_max * 1e6, worst);
        CHECK(worst < 2e-5);
        /* The limit is real: at the revival distance the sampled function is back to |gamma| = 1 although the exact one is ~0. */
        wr_cplx rv = wr_coh_plan_mutual(&p, p.opd_alias);
        printf("   at D = revival distance %.1f um: |sampled| = %.3f, exact gamma = %.1e (beyond this the plan is invalid)\n", p.opd_alias * 1e6, wr_cabs(rv), wr_coh_gamma(Lc, p.opd_alias));
        CHECK(wr_cabs(rv) > 0.99 && wr_coh_gamma(Lc, p.opd_alias) < 1e-3);
        /* more resolution -> converges: opd_max doubled gives a finer grid and the same law */
        wr_cohplan q;
        CHECK(wr_coh_plan(LAM, Lc, 2 * opd_max, 5.0, &q, err, sizeof err) && q.n > p.n);
        /* fully coherent line: one sub-line, no revival */
        CHECK(wr_coh_plan(LAM, INFINITY, 1e-3, 5.0, &q, err, sizeof err) && q.n == 1 && q.lambda[0] == LAM && q.weight[0] == 1.0 && isinf(q.opd_alias));
        CHECK(wr_cabs(wr_csub(wr_coh_plan_mutual(&q, 3e-4), wr_cexp_i(wr_wrap_phase(q.k0 * 3e-4)))) < 1e-12);
        /* rejected inputs say why */
        CHECK(!wr_coh_plan(LAM, 0.0, 0.0, 5.0, &q, err, sizeof err) && strstr(err, "incoherent"));
        CHECK(!wr_coh_plan(LAM, 0.5e-6, 0.0, 5.0, &q, err, sizeof err) && strstr(err, "too short"));
        CHECK(!wr_coh_plan(LAM, 1e-5, 0.0, 2.0, &q, err, sizeof err) && !wr_coh_plan(LAM, 1e-5, -1.0, 5.0, &q, err, sizeof err));
        CHECK(!wr_coh_plan(LAM, 1e-5, 1.0, 5.0, &q, err, sizeof err) && strstr(err, "too many"));
        CHECK(!wr_coh_plan(NAN, 1e-5, 0.0, 5.0, &q, err, sizeof err) && !wr_coh_plan(LAM, NAN, 0.0, 5.0, &q, err, sizeof err));
    }

    /* ---- 2. a single mirror: coherent limit is exact, finite Lc sums intensities, ledger, thread independence ------ */
    {
        wr_scene s; CHECK(wr_scene_init(&s));
        int mi = mat(&s, wr_material_mirror("mirror"));
        CHECK(wr_scene_add_plane(&s, "mirror", mi, wr_v3(0, 0, 0), wr_v3(0, 0, 1), err, sizeof err) >= 0);
        wr_light b = wr_light_gaussian("b", wr_v3(0, 0, 0), wr_v3(0, 0, -1), 60e-6, LAM, 1.0);
        CHECK(add_light(&s, b) >= 0);
        wr_tsurface ts = wr_tsurface_make(0, wr_v3(0, 0, 0), 0.2e-3); wr_tparams par = wr_tparams_default(1.0e-6); par.max_depth = 3;
        wr_vec3 P[3] = { wr_v3(0, 0, 3e-3), wr_v3(30e-6, 0, 3e-3), wr_v3(0, 50e-6, 5e-3) };
        double I[3], Ic[3];
        wr_transport tr; CHECK(wr_transport_build(&s, 0, 0, &ts, 1, &par, &tr, err, sizeof err));
        for (int q = 0; q < 3; q++) Ic[q] = wr_cabs2(wr_transport_field(&tr, 0, P[q], NULL));
        wr_transport_free(&tr);
        wr_cohstats st;
        CHECK(wr_coh_intensity(&s, 0, 0, &ts, 1, &par, NULL, 0, P, 3, I, &st, err, sizeof err));
        printf("coherence: coherent limit (Lc = inf): I = |field|^2 exactly: %s (nsub %d)\n", (I[0] == Ic[0] && I[1] == Ic[1] && I[2] == Ic[2]) ? "yes" : "NO", st.nsub);
        CHECK(st.nsub == 1 && I[0] == Ic[0] && I[1] == Ic[1] && I[2] == Ic[2]);

        /* finite coherence length: independent components, each one an image beam at its own wavelength */
        s.lights[0].coherence_length = 6e-6;
        wr_cohplan plan; CHECK(wr_coh_plan(LAM, 6e-6, 0.0, 5.0, &plan, err, sizeof err));
        double Ip[3], Ir[3] = {0, 0, 0}, w1[3], w4[3];
        omp_set_num_threads(1);
        CHECK(wr_coh_intensity(&s, 0, 0, &ts, 1, &par, NULL, 0, P, 3, Ip, &st, err, sizeof err));
        memcpy(w1, Ip, sizeof w1);
        omp_set_num_threads(4);
        wr_cohstats st4; CHECK(wr_coh_intensity(&s, 0, 0, &ts, 1, &par, NULL, 0, P, 3, w4, &st4, err, sizeof err));
        omp_set_num_threads(omp_get_num_procs() > 0 ? omp_get_num_procs() : 1);
        for (int j = 0; j < plan.n; j++) {
            wr_light img = wr_light_gaussian("i", wr_v3(0, 0, 0), wr_v3(0, 0, 1), 60e-6, plan.lambda[j], sqrt(plan.weight[j]));
            for (int q = 0; q < 3; q++) Ir[q] += wr_cabs2(wr_light_field(&img, P[q], 0));
        }
        double e = 0.0;
        for (int q = 0; q < 3; q++) e = fmax(e, fabs(Ip[q] - Ir[q]) / Ir[q]);
        int same = memcmp(w1, w4, sizeof w1) == 0;
        double bal = fabs(st.ledger.escaped + st.ledger.cut + st.ledger.pruned + st.ledger.absorbed + st.ledger.absorber + st.ledger.mismatch - st.ledger.in) / st.ledger.in;
        printf("coherence: mirror, Lc = 6 um (%d sub-lines): I vs sum of image beams %.1e; 1 thread vs 4 threads bitwise identical: %s; ledger escaped/in %.12f, imbalance %.1e, flux mismatch %.1e; max_spread %.1e\n",
               st.nsub, e, same ? "yes" : "NO", st.ledger.escaped / st.ledger.in, bal, st.ledger.mismatch / st.ledger.in, st.max_spread);
        CHECK(e < 2e-3); CHECK(same); CHECK(bal < 1e-12); CHECK(fabs(st.ledger.mismatch) / st.ledger.in < 1e-13);
        CHECK(fabs(st.ledger.escaped / st.ledger.in - 1.0) < 1e-12);
        /* a single path has no second path to interfere with: the intensity barely depends on Lc (only through the beam size at lambda_j) */
        double rel = fabs(Ip[0] - Ic[0]) / Ic[0];
        printf("   one path only: finite-Lc intensity differs from the coherent one by %.1e (beam size varies with lambda over the band)\n", rel);
        CHECK(rel < 5e-3);
        /* errors reach the caller */
        s.lights[0].coherence_length = 0.0;
        CHECK(!wr_coh_intensity(&s, 0, 0, &ts, 1, &par, NULL, 0, P, 3, Ip, NULL, err, sizeof err) && strstr(err, "incoherent"));
        CHECK(!wr_coh_intensity(&s, 3, 0, &ts, 1, &par, NULL, 0, P, 3, Ip, NULL, err, sizeof err));
        CHECK(!wr_coh_intensity(&s, 0, 4, &ts, 1, &par, NULL, 0, P, 3, Ip, NULL, err, sizeof err));
        wr_scene_free(&s);
    }

    /* ---- 3. Michelson, tilted mirror, short coherence length: the fringe contrast follows the coherence function ---- */
    {
        const double R = 0.5, LA = 0.3e-3, D = 1.2e-3, w0 = 80e-6, alpha = 10e-3, Lc = 1.5e-6;
        mich_t m; mich_make(&m, R, LA, D, w0, alpha);
        wr_vec3 nbs = wr_v3_normalize(wr_v3(-1, 1, 0)), nA = wr_v3(0, -1, 0), nB = wr_v3(-cos(alpha), -sin(alpha), 0);
        wr_scene s; CHECK(wr_scene_init(&s));
        int mb = mat(&s, wr_material_splitter("bs", R)), mm = mat(&s, wr_material_mirror("mirror"));
        CHECK(wr_scene_add_plane(&s, "bs", mb, wr_v3(0, 0, 0), nbs, err, sizeof err) >= 0);
        CHECK(wr_scene_add_plane(&s, "mirrorA", mm, wr_v3(0, LA, 0), nA, err, sizeof err) >= 0);
        CHECK(wr_scene_add_plane(&s, "mirrorB", mm, wr_v3(LA, 0, 0), nB, err, sizeof err) >= 0);
        wr_light beam = wr_light_gaussian("beam", wr_v3(0, 0, 0), wr_v3(1, 0, 0), w0, LAM, 1.0);
        beam.coherence_length = Lc;
        CHECK(add_light(&s, beam) >= 0);
        wr_tsurface ts = wr_tsurface_make(0, wr_v3(0, 0, 0), 0.2e-3); wr_tparams par = wr_tparams_default(MICH_PITCH); par.max_depth = 6;
        wr_cohparams cp = wr_cohparams_default(); cp.opd_max = 4e-6;

        enum { NX = 61 };
        const double dx = 4e-6;
        wr_vec3 P[NX]; double It[NX];
        for (int i = 0; i < NX; i++) P[i] = wr_v3((i - NX / 2) * dx, -D, 0);
        wr_cohstats st;
        CHECK(wr_coh_intensity(&s, 0, 0, &ts, 1, &par, &cp, 0, P, NX, It, &st, err, sizeof err));

        /* references: (a) the same sub-lines with exact unfolded beams, (b) a fine independent quadrature of the Gaussian spectrum */
        wr_cohplan plan; CHECK(wr_coh_plan(LAM, Lc, cp.opd_max, cp.nsigma, &plan, err, sizeof err));
        enum { NF = 401 };
        double Ipl[NX], Iff[NX], IA[NX], IB[NX], ph[NX];
        for (int i = 0; i < NX; i++) {
            Ipl[i] = 0; Iff[i] = 0; IA[i] = 0; IB[i] = 0;
            for (int j = 0; j < plan.n; j++) Ipl[i] += mich_I(&m, P[i], plan.lambda[j], plan.weight[j], &IA[i], &IB[i], NULL);
            double tot = 0.0, wk[NF];
            for (int j = 0; j < NF; j++) { double x = -8.0 + 16.0 * (j + 0.5) / NF; wk[j] = exp(-0.5 * x * x); tot += wk[j]; }
            for (int j = 0; j < NF; j++) { double x = -8.0 + 16.0 * (j + 0.5) / NF; Iff[i] += mich_I(&m, P[i], WR_TWO_PI / (plan.k0 + x / Lc), wk[j] / tot, NULL, NULL, NULL); }
            mich_I(&m, P[i], LAM, 1.0, NULL, NULL, &ph[i]);
        }
        double pk = 0.0, et = 0.0, eq = 0.0;
        for (int i = 0; i < NX; i++) pk = fmax(pk, Iff[i]);
        for (int i = 0; i < NX; i++) { et = fmax(et, fabs(It[i] - Iff[i]) / pk); eq = fmax(eq, fabs(Ipl[i] - Iff[i]) / pk); }
        printf("coherence: tilted Michelson (alpha = %.0f mrad, fringe period %.1f um), Lc = %.1f um, %d sub-lines, w0 = %.0f um\n", alpha * 1e3, LAM / sin(2 * alpha) * 1e6, Lc * 1e6, st.nsub, w0 * 1e6);
        printf("   transport vs exact unfolded beams with the same sub-lines: %.2e of the peak; sub-line quadrature vs a 401-point spectrum quadrature: %.2e\n", et, eq);
        printf("   worst phase step %.2f, max_spread %.3f, ledger escaped/in %.9f\n", st.max_phase_step, st.max_spread, st.ledger.escaped / st.ledger.in);
        CHECK(et < 4e-3); CHECK(eq < 1e-4);

        /* fringe contrast by lock-in on one period: C = (I - IA - IB) / (2 sqrt(IA IB)) = V cos(phi), phi from the coherent reference */
        const int half = (int)lround(0.5 * LAM / sin(2 * alpha) / dx);          /* half a period in samples */
        printf("   fringe contrast V(x) (lock-in over one period), same estimator on the transport, on the 401-point reference, and the law exp(-D^2/2Lc^2)\n");
        printf("   x (um)    V transport   V reference   gamma(2 alpha (x - x0))\n");
        double V0 = 0.0, Vt_best = 0.0, x0 = 0.0, worst_vv = 0.0, worst_law = 0.0;
        double Vt[NX], Vr[NX];
        for (int i = 0; i < NX; i++) Vt[i] = Vr[i] = NAN;
        for (int i = half; i < NX - half; i++) {
            double st_ = 0, sr = 0, sc = 0;
            for (int u = i - half; u <= i + half; u++) {
                double d = 2.0 * sqrt(IA[u] * IB[u]), c = cos(ph[u]);
                st_ += (It[u] - IA[u] - IB[u]) / d * c; sr += (Iff[u] - IA[u] - IB[u]) / d * c; sc += c * c;
            }
            Vt[i] = st_ / sc; Vr[i] = sr / sc;
            if (Vr[i] > Vt_best) { Vt_best = Vr[i]; x0 = P[i].x; }
        }
        for (int i = half; i < NX - half; i++) {
            double law = wr_coh_gamma(Lc, 2 * alpha * (P[i].x - x0));
            if (IA[i] > 0.2 * IA[NX / 2]) { worst_vv = fmax(worst_vv, fabs(Vt[i] - Vr[i])); worst_law = fmax(worst_law, fabs(Vr[i] - law)); }
            if ((i - half) % 6 == 0) printf("   %+7.1f   %9.4f   %11.4f   %12.4f\n", P[i].x * 1e6, Vt[i], Vr[i], law);
        }
        V0 = Vt_best;
        printf("   peak contrast %.3f at x0 = %.0f um; transport vs reference contrast: worst %.3f; reference vs coherence law: worst %.3f (the lock-in window averages the envelope: a bias of that order)\n",
               V0, x0 * 1e6, worst_vv, worst_law);
        CHECK(V0 > 0.9); CHECK(worst_vv < 0.02); CHECK(worst_law < 0.12);
        /* the transport's contrast follows the coherence law directly, wherever the beam is bright enough for a contrast to mean something */
        double wl = 0.0, vmin = 1.0; int nb = 0;
        for (int i = half; i < NX - half; i++) if (IA[i] > 0.15 * IA[NX / 2]) {
            nb++; wl = fmax(wl, fabs(Vt[i] - wr_coh_gamma(Lc, 2 * alpha * (P[i].x - x0)))); vmin = fmin(vmin, Vt[i]);
        }
        printf("   over the %d positions where the arm intensity exceeds 15%% of the peak: transport contrast vs exp(-D^2/2Lc^2) worst %.3f; contrast falls from %.3f to %.3f (path difference up to %.1f Lc)\n",
               nb, wl, V0, vmin, 2 * alpha * 100e-6 / Lc);
        CHECK(nb >= 12 && wl < 0.05 && vmin < 0.5 * V0);
        wr_scene_free(&s);
    }
    TEST_REPORT("coherence");
}
