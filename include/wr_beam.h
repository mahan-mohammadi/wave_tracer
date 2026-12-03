/* wr_beam.h - PLT Gaussian beams and their elliptical-cone envelopes (Phase 5g-2).
 *
 * SOURCE. Steinberg & Pharr, Computer Graphics Forum 45(2), 2026 (published version, section 4.1-4.2, Eqs. 11-21). A Gaussian beam has the
 * space-frequency (Wigner) distribution of Eq. 11, parametrised by the mean position r0, mean wavevector k0 (k = |k0| = 2 pi / lambda in the
 * medium), the initial spatial variance matrix Sigma and the correlation factor rho >= 0, rho = 0 at sourcing. Its wave function is Eq. 12,
 *        psi(r) ~ exp(i k0.(r - r0)) exp(-1/2 (r - r0)^T (Sigma + i rho I)^-1 (r - r0)).
 * Second moments (Eqs. 16, 17):   Var_x = rho^2/2 Sigma^-1 + Sigma/2,     Var_k = Sigma^-1 / 2.
 * Free-space propagation by z >= 0 (Eqs. 19, 20): r0 -> r0 + (z / k) k0 = r0 + z d, rho -> rho + z / k, Sigma and Var_k unchanged.
 * Uncertainty relation: |Var_x Var_k|^(1/2) >= 1/2 per dimension, equality at rho = 0.
 *
 * IMPLEMENTATION HERE. Sigma is diagonal in the transverse frame (ua, ub) with variances sa, sb; the longitudinal direction is ignored (weakly
 * local beams, paraxial). Per axis: Var_x(a) = sa/2 + rho^2 / (2 sa), Var_k(a) = 1 / (2 sa). The transverse intensity on the plane through r0
 * normal to d follows from Eq. 12: |psi|^2 ~ exp(-u^2 c_a - v^2 c_b), c = sa / (sa^2 + rho^2) (Re[(sa + i rho)^-1]), normalised to power P
 *        I(u, v) = P sqrt(c_a c_b) / pi * exp(-c_a u^2 - c_b v^2).
 * For an isotropic waist sa = sb = w0^2 / 2 this is the textbook Gaussian beam (w(z)^2 = w0^2 (1 + (z / z_R)^2), z_R = k w0^2 / 2): tested here
 * against the formula and against the repository's independent wr_light_gaussian.
 *
 * ENVELOPE (DERIVED here, NOT given in the paper's text). The paper says the elliptical cone is a tight envelope of the n-sigma extent
 * (n = 3 in its implementation) but does not print the cone parameters in the part I could read. Taking the n-sigma ellipse of Var_x and the
 * opening n sigma_k / k, per axis
 *        a = n sqrt(Var_x),   tan(alpha) = n sqrt(Var_k) / k.
 * By the triangle inequality sqrt(Var_x(z)) <= sqrt(Var_x(0)) + z / (k sqrt(2 s)), so this cone CONTAINS the n-sigma ellipse for every
 * z >= 0, touches it at z = 0, and is never more than sqrt(2) wider (both tested). The paper's own cone may be inscribed rather than
 * circumscribed (it states points on its shell lie within 3 sigma); that discrepancy is unresolved and flagged in docs/phase5g_wave_tracing.md.
 * For rho = 0: a * tan(alpha) = n^2 / (2 k) on each axis (minimum uncertainty).
 *
 * NOT DONE: the Wigner-space inner products, interaction operators, polarisation (Stokes), anything with matter.
 */
#ifndef WR_BEAM_H
#define WR_BEAM_H

#include <stddef.h>
#include "wr_vec3.h"
#include "wr_cone.h"

typedef struct {
    wr_vec3 x0, d, ua, ub;   /* mean position, unit mean direction, transverse unit axes (ua x ub = d) */
    double  k;               /* wavenumber in the medium, 2 pi n / lambda (1/m) */
    double  sa, sb;          /* initial spatial variances of Sigma along ua, ub (m^2) */
    double  rho;             /* correlation factor (m^2), 0 at sourcing, grows as z / k */
} wr_beam;

int wr_beam_make(wr_beam *b, wr_vec3 x0, wr_vec3 d, wr_vec3 major_hint, double k, double sa, double sb, double rho,
                 char *err, size_t errlen);
/* Minimum-uncertainty beam of waists w0a, w0b (1/e^2 intensity radii): Sigma = w0^2 / 2, rho = 0, k = 2 pi / wavelength. */
int wr_beam_make_waist(wr_beam *b, wr_vec3 x0, wr_vec3 d, wr_vec3 major_hint, double wavelength, double w0a, double w0b,
                       char *err, size_t errlen);

int  wr_beam_propagate(const wr_beam *in, double z, wr_beam *out);        /* Eqs. 19, 20; 0 for z < 0 or non-finite */
void wr_beam_var_x(const wr_beam *b, double *va, double *vb);             /* Var_x per transverse axis */
void wr_beam_var_k(const wr_beam *b, double *va, double *vb);             /* Var_k per transverse axis */
void wr_beam_uncertainty(const wr_beam *b, double *ua, double *ub);       /* sqrt(Var_x Var_k) per axis, >= 1/2 */
double wr_beam_radius_a(const wr_beam *b);                                /* 1/e^2 intensity radius along ua: 2 sqrt(Var_x) */
double wr_beam_radius_b(const wr_beam *b);
double wr_beam_intensity(const wr_beam *b, double power, wr_vec3 p);      /* transverse profile on the plane through x0, power-normalised */

/* Conservative n-sigma cone (see above). nsigma > 0. */
int wr_beam_to_cone(const wr_beam *b, double nsigma, wr_cone *c, char *err, size_t errlen);

#endif
