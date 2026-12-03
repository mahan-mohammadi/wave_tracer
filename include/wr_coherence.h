/* wr_coherence.h - partially coherent light by spectral decomposition (Phase 5d).
 *
 * MODEL. A stationary partially coherent line is a superposition of mutually uncorrelated monochromatic components
 * (spectral decomposition of a stationary process; Wiener-Khinchin). Each component is a fully coherent field at its own
 * wavenumber k, so the existing coherent transport applies to it unchanged, material dispersion included (the material
 * index is evaluated at that component's wavelength). A detector that integrates over many coherence times sees
 *        I(p) = Sum_j |E_j(p)|^2 ,
 * where E_j is the coherent field of sub-line j, carrying power fraction w_j of the line. Cross terms between different
 * k average to zero: amplitudes add inside a sub-line, intensities add between sub-lines (roadmap rules 5 and 6).
 *
 * SPECTRUM. Gaussian in wavenumber, S(k) ~ exp(-(k - k0)^2 / (2 sigma_k^2)), with the coherence length defined as
 *        Lc = 1 / sigma_k        (wr_light.coherence_length; INFINITY = fully coherent)
 * so the temporal degree of coherence is exactly        |gamma(D)| = exp(-D^2 / (2 Lc^2))     (D = optical path difference).
 * Lc = 0 (fully incoherent) is not representable by sub-lines and is rejected: add intensities of the paths instead.
 *
 * QUADRATURE. Sub-lines sit on a uniform grid in k, k_j = k0 + (j - (n-1)/2) dk, truncated at +-nsigma sigma_k, with
 * Gaussian weights normalised to Sum w_j = 1 (so total power equals the coherent line's). The trapezoid sum of a smooth
 * Gaussian converges exponentially, but the sampled characteristic function Sum w_j exp(i k_j D) revives (aliases) at
 * D = 2 pi / dk. dk is chosen so that this revival is at opd_max + nsigma Lc, which puts it nsigma sigmas away from every
 * path difference up to opd_max: the aliasing error is then ~exp(-nsigma^2 / 2). The truncation error is of the same
 * order. wr_coh_plan reports n, dk and opd_alias; path differences beyond opd_alias are NOT valid.
 *
 * ASSUMPTIONS AND LIMITS (besides those of wr_transport.h and wr_kirchhoff.h)
 *  - the source is stationary with uncorrelated spectral components (any thermal or laser source over an exposure much
 *    longer than the coherence time); each component is spatially fully coherent (a single-mode beam). Spatial partial
 *    coherence of an extended source is a different effect (see the Young test, incoherent point lights);
 *  - one fixed patch pitch serves all sub-lines; the reported phase step is the worst over sub-lines;
 *  - the spectrum must stay far from k = 0: nsigma sigma_k <= k0 / 2, i.e. Lc >= 2 nsigma / k0;
 *  - cost: one full transport build per sub-line (n of them). They are independent and run in parallel; the sum over
 *    sub-lines is done in index order, so the result does not depend on the thread count;
 *  - one light line per call; the lines of a light are mutually incoherent, so a caller adds the results of all lines.
 */
#ifndef WR_COHERENCE_H
#define WR_COHERENCE_H

#include "wr_transport.h"

#define WR_COH_MAX 513

typedef struct {
    int    n;                       /* number of sub-lines (odd; 1 for a fully coherent line) */
    double k0, sigma_k, dk;         /* centre wavenumber, spectral width 1/Lc, grid step (0 if n = 1) */
    double opd_alias;               /* path differences must stay below this (INFINITY if n = 1) */
    double lambda[WR_COH_MAX];      /* vacuum wavelengths of the sub-lines */
    double weight[WR_COH_MAX];      /* power fractions, Sum = 1 */
} wr_cohplan;

typedef struct {
    double opd_max;                 /* largest path difference between interfering paths that must be resolved, m */
    double nsigma;                  /* half-width of the spectrum in sigmas (default 5, allowed 3 to 10) */
} wr_cohparams;

wr_cohparams wr_cohparams_default(void);

/* Sub-line plan for a line at vacuum wavelength lambda0 with coherence length Lc. Returns 1, or 0 with a message in err. */
int    wr_coh_plan(double lambda0, double Lc, double opd_max, double nsigma, wr_cohplan *plan, char *err, size_t errlen);

/* Exact Gaussian-spectrum degree of coherence exp(-D^2 / (2 Lc^2)) (1 for Lc = INFINITY). */
double  wr_coh_gamma(double Lc, double opd);
/* The plan's sampled mutual coherence Sum w_j exp(i k_j D); equals gamma(D) exp(i k0 D) up to the quadrature error. */
wr_cplx wr_coh_plan_mutual(const wr_cohplan *plan, double opd);

typedef struct {
    int    nsub;
    double dk, opd_alias;
    double max_phase_step;          /* worst Kirchhoff phase step over sub-lines and receivers */
    double min_dist_over_h;
    double max_spread;              /* worst wr_transport.max_spread over sub-lines */
    wr_tledger ledger;              /* power ledger summed over sub-lines (their powers already carry w_j) */
} wr_cohstats;

/* Time-averaged intensity I[q] = Sum_j |E_j(pts[q])|^2 of line `line` of light `light`, with the light's
 * coherence_length, in medium `medium`. cp may be NULL (defaults). With a fully coherent line this is exactly
 * |wr_transport_field|^2. st may be NULL. Returns 1, or 0 with a message in err. */
int wr_coh_intensity(const wr_scene *s, int light, int line, const wr_tsurface *surf, int nsurf,
                     const wr_tparams *par, const wr_cohparams *cp, int medium,
                     const wr_vec3 *pts, size_t np, double *I, wr_cohstats *st, char *err, size_t errlen);

#endif
