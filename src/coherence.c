#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <omp.h>
#include "wr_coherence.h"
#include "wr_sum.h"
#include "wr_optics.h"

wr_cohparams wr_cohparams_default(void)
{
    wr_cohparams c; c.opd_max = 0.0; c.nsigma = 5.0; return c;
}

static int fail(char *err, size_t n, const char *msg)
{
    if (err && n) snprintf(err, n, "%s", msg);
    return 0;
}

double wr_coh_gamma(double Lc, double opd)
{
    if (isinf(Lc)) return 1.0;
    return exp(-opd * opd / (2.0 * Lc * Lc));
}

int wr_coh_plan(double lambda0, double Lc, double opd_max, double nsigma, wr_cohplan *p, char *err, size_t errlen)
{
    memset(p, 0, sizeof *p);
    if (!(lambda0 > 0.0) || !isfinite(lambda0)) return fail(err, errlen, "wavelength must be finite and > 0");
    if (!(opd_max >= 0.0) || !isfinite(opd_max)) return fail(err, errlen, "opd_max must be finite and >= 0");
    if (!(nsigma >= 3.0 && nsigma <= 10.0)) return fail(err, errlen, "nsigma must be in [3, 10]");
    if (!(Lc > 0.0)) return fail(err, errlen, "coherence length 0 (fully incoherent) cannot be represented by sub-lines: add the intensities of the paths instead");
    p->k0 = WR_TWO_PI / lambda0;
    if (isinf(Lc)) {
        p->n = 1; p->lambda[0] = lambda0; p->weight[0] = 1.0; p->opd_alias = INFINITY;
        return 1;
    }
    double sig = 1.0 / Lc;
    p->sigma_k = sig;
    if (nsigma * sig > 0.5 * p->k0) return fail(err, errlen, "coherence length too short for this wavelength (spectrum would reach k < k0/2): need Lc >= 2 nsigma / k0");
    double dk0 = WR_TWO_PI / (opd_max + nsigma * Lc);
    double nm1 = ceil(2.0 * nsigma * sig / dk0 * (1.0 - 1e-12));   /* ceil: dk <= dk0, so the revival is never nearer than requested */
    int n = (int)nm1 + 1;
    if (n < 3) n = 3;
    if (!(n & 1)) n++;
    if (n > WR_COH_MAX) return fail(err, errlen, "too many sub-lines for opd_max / coherence length (limit WR_COH_MAX); lower opd_max or nsigma");
    p->n = n;
    p->dk = 2.0 * nsigma * sig / (n - 1);
    p->opd_alias = WR_TWO_PI / p->dk;
    double tot = 0.0;
    for (int j = 0; j < n; j++) {
        double x = (j - 0.5 * (n - 1)) * p->dk;
        p->weight[j] = exp(-0.5 * (x / sig) * (x / sig));
        tot += p->weight[j];
        p->lambda[j] = WR_TWO_PI / (p->k0 + x);
    }
    for (int j = 0; j < n; j++) p->weight[j] /= tot;
    return 1;
}

wr_cplx wr_coh_plan_mutual(const wr_cohplan *p, double opd)
{
    wr_cplx s = wr_c(0.0, 0.0);
    for (int j = 0; j < p->n; j++) {
        double k = WR_TWO_PI / p->lambda[j];
        s = wr_cadd(s, wr_cscale(wr_cexp_i(wr_wrap_phase(k * opd)), p->weight[j]));
    }
    return s;
}

static void ledger_add(wr_tledger *a, const wr_tledger *b)
{
    a->in += b->in; a->escaped += b->escaped; a->absorbed += b->absorbed; a->absorber += b->absorber;
    a->pruned += b->pruned; a->cut += b->cut; a->mismatch += b->mismatch;
}

int wr_coh_intensity(const wr_scene *s, int light, int line, const wr_tsurface *surf, int nsurf,
                     const wr_tparams *par, const wr_cohparams *cp, int medium,
                     const wr_vec3 *pts, size_t np, double *I, wr_cohstats *st, char *err, size_t errlen)
{
    if (light < 0 || light >= s->nlight) return fail(err, errlen, "unknown light");
    const wr_light *L = &s->lights[light];
    if (line < 0 || line >= L->spectrum.n) return fail(err, errlen, "unknown spectral line");
    wr_cohparams def = wr_cohparams_default();
    if (!cp) cp = &def;
    wr_cohplan plan;
    if (!wr_coh_plan(L->spectrum.lambda[line], L->coherence_length, cp->opd_max, cp->nsigma, &plan, err, errlen)) return 0;

    const int n = plan.n;
    const int coherent = (n == 1 && isinf(L->coherence_length));
    double *Ij = malloc((size_t)n * (np ? np : 1) * sizeof *Ij);
    wr_tledger *led = calloc((size_t)n, sizeof *led);
    double *spread = calloc((size_t)n, sizeof *spread), *pstep = calloc((size_t)n, sizeof *pstep);
    double *dmin = malloc((size_t)n * sizeof *dmin);
    char (*eb)[200] = calloc((size_t)n, sizeof *eb);
    int *ok = calloc((size_t)n, sizeof *ok);
    if (!Ij || !led || !spread || !pstep || !dmin || !eb || !ok) {
        free(Ij); free(led); free(spread); free(pstep); free(dmin); free(eb); free(ok);
        return fail(err, errlen, "out of memory");
    }
    const double amp_line = wr_light_line_amplitude(L, line);

    /* Sub-lines are independent: one build each, in parallel. Each result lands in its own slot. */
    #pragma omp parallel for schedule(dynamic, 1)
    for (int j = 0; j < n; j++) {
        wr_scene sj = *s;                                    /* shallow copy: the transport only reads the scene */
        wr_light lj = *L;
        int lt = light, ln = line;
        if (!coherent) {
            lj.spectrum.n = 1; lj.spectrum.lambda[0] = plan.lambda[j]; lj.spectrum.weight[0] = 1.0;
            lj.amplitude = amp_line * sqrt(plan.weight[j]);  /* power fraction w_j of the line */
            lj.coherence_length = INFINITY;
            sj.lights = &lj; sj.nlight = 1; sj.caplight = 1;
            lt = 0; ln = 0;
        }
        wr_transport tr;
        if (!wr_transport_build(&sj, lt, ln, surf, nsurf, par, &tr, eb[j], sizeof eb[j])) { ok[j] = 0; continue; }
        wr_cplx *E = malloc((np ? np : 1) * sizeof *E);
        if (!E) { snprintf(eb[j], sizeof eb[j], "out of memory"); wr_transport_free(&tr); continue; }
        wr_kdiag d = { 0.0, INFINITY };
        wr_transport_field_points(&tr, medium, pts, np, E, &d);
        for (size_t q = 0; q < np; q++) Ij[(size_t)j * np + q] = wr_cabs2(E[q]);
        free(E);
        led[j] = tr.ledger; spread[j] = tr.max_spread; pstep[j] = d.max_phase_step; dmin[j] = d.min_dist_over_h;
        wr_transport_free(&tr);
        ok[j] = 1;
    }

    int good = 1;
    for (int j = 0; j < n; j++) if (!ok[j]) { good = 0; if (err && errlen) snprintf(err, errlen, "sub-line %d: %s", j, eb[j][0] ? eb[j] : "failed"); break; }
    if (good) {
        for (size_t q = 0; q < np; q++) {                    /* fixed order over j: independent of the thread count */
            wr_ksum k = wr_ksum_zero();
            for (int j = 0; j < n; j++) wr_ksum_add(&k, Ij[(size_t)j * np + q]);
            I[q] = wr_ksum_value(&k);
        }
        if (st) {
            memset(st, 0, sizeof *st);
            st->nsub = n; st->dk = plan.dk; st->opd_alias = plan.opd_alias; st->min_dist_over_h = INFINITY;
            for (int j = 0; j < n; j++) {
                ledger_add(&st->ledger, &led[j]);
                if (spread[j] > st->max_spread) st->max_spread = spread[j];
                if (pstep[j] > st->max_phase_step) st->max_phase_step = pstep[j];
                if (dmin[j] < st->min_dist_over_h) st->min_dist_over_h = dmin[j];
            }
        }
    }
    free(Ij); free(led); free(spread); free(pstep); free(dmin); free(eb); free(ok);
    return good;
}
