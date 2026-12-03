/* wr_fres.h - Fresnel coefficients at a flat interface, oblique incidence (Phase 5a).
 *
 * Interface from a lossless medium (real index n_i) into a medium with complex
 * index n_t = n + i kappa. Time convention exp(-i w t); phase of a wave in the
 * medium is exp(i k0 n_c z), so kappa > 0 decays.
 *
 *   cos_t = sqrt(1 - (n_i / n_t)^2 sin^2 theta_i)   (branch chosen so Im(n_t cos_t) >= 0:
 *           decaying / evanescent into the second medium; cos_t = +i x for total internal reflection)
 *   s (TE):  r = (n_i cos_i - n_t cos_t) / (n_i cos_i + n_t cos_t),  t = 2 n_i cos_i / (n_i cos_i + n_t cos_t)
 *   p (TM):  t = 2 n_i cos_i / (n_t cos_i + n_i cos_t)
 *            r = (n_i cos_t - n_t cos_i) / (n_i cos_t + n_t cos_i)
 * SIGN CONVENTION: r_p is written so that r_p = r_s at normal incidence (the sign of r_p is
 * convention dependent: it depends on how the p basis vectors are oriented; Hecht's r_p has the
 * opposite sign). Phase 7 (Jones calculus) must fix the transverse bases consistently.
 * t is the ratio of full E-field magnitudes.
 *
 * Power (flux through the interface per incident flux, from the continuity of tangential E and H):
 *   R = |r|^2,  T_s = Re(n_t cos_t) / (n_i cos_i) |t_s|^2,  T_p = Re(conj(n_t) cos_t) / (n_i cos_i) |t_p|^2
 * R + T = 1 holds exactly (to rounding) for any complex n_t because T is the flux ENTERING the second
 * medium (what is absorbed there later is that medium's business). T = 0 in total internal reflection.
 *
 * Limits: flat interface (local tangent plane), lossless incident medium, cos_i > 0 required,
 * no coatings (stacks come with Phase 9), no polarization mixing.
 */
#ifndef WR_FRES_H
#define WR_FRES_H

#include "wr_complex.h"

typedef enum { WR_POL_S, WR_POL_P } wr_pol;

typedef struct {
    wr_cplx rs, ts, rp, tp;
    wr_cplx cos_t;
    double  Rs, Rp, Ts, Tp;
} wr_fresnel;

/* Returns 1 on success, 0 on invalid input (n_i <= 0, cos_i <= 0 or > 1, non-finite n_t). */
int wr_fres_eval(double n_i, wr_cplx n_t, double cos_i, wr_fresnel *out);

static inline wr_cplx wr_fres_r(const wr_fresnel *f, wr_pol p) { return p == WR_POL_S ? f->rs : f->rp; }
static inline wr_cplx wr_fres_t(const wr_fresnel *f, wr_pol p) { return p == WR_POL_S ? f->ts : f->tp; }
static inline double  wr_fres_R(const wr_fresnel *f, wr_pol p) { return p == WR_POL_S ? f->Rs : f->Rp; }
static inline double  wr_fres_T(const wr_fresnel *f, wr_pol p) { return p == WR_POL_S ? f->Ts : f->Tp; }

/* General version: complex incident index too (a ray travelling inside an absorbing medium). The ray is treated as a
 * homogeneous wave travelling at the real angle given by cos_i; this is exact at normal incidence and an
 * approximation of order kappa^2 elsewhere. R + T = 1 is then only approximate (the power fields use the flux
 * formulas of the corresponding media); wr_transport reports the mismatch in its ledger.
 * With real n_i it gives exactly the result of wr_fres_eval. */
int wr_fres_eval_c(wr_cplx n_i, wr_cplx n_t, double cos_i, wr_fresnel *out);

#endif
