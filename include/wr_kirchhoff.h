/* wr_kirchhoff.h - physical-optics (Kirchhoff) field from secondary sources (Phase 5a).
 *
 * Model. A scalar monochromatic field obeys the Helmholtz equation. Green's second identity with
 * G = exp(i k r)/r gives, for a point P in a region bounded (in part) by a surface S,
 *     U(P) = 1/(4 pi) * Int_S [ U dG/dm - G dU/dm ] dS ,
 * m = unit normal of S pointing INTO the region that contains P. On the surface the field is
 * modelled as a local plane wave of unit direction s in the receiving medium (wave number k):
 *     dU/dm = i k (s.m) U .
 * With u = (P - Q)/r the unit vector from the surface point Q to P, dG/dm = -(i k - 1/r) G (u.m), so
 *     U(P) = -(i k / 4 pi) Sum_j A_j U_j G_j [ (1 + i/(k r_j)) (u_j.m_j) + (s_j.m_j) ] .
 * Normal incidence (s = m) gives the usual Kirchhoff obliquity 1/2 [1 + cos(theta)(1 + i/(kr))]. The sum is a
 * midpoint quadrature over the patches. Specular reflection and refraction are NOT put in by hand:
 * they emerge from the interference of the patch contributions (stationary phase), as do apertures
 * and shadows (an aperture is simply a source patch set that stops where the opening stops).
 *
 * A "source" is a patch after the surface interaction: U = field value just on the receiving side
 * (incident field times Fresnel r or t), s = direction of the radiated wave, m = normal toward the
 * side the wave radiates into. Boundary conditions are Kirchhoff's: the field is the unperturbed
 * (Fresnel-scaled) local field on lit patches and zero elsewhere.
 *
 * Assumptions and validity (documented, not hidden):
 *  - scalar; polarization only enters through the Fresnel coefficient chosen by the caller;
 *  - Kirchhoff boundary conditions: accurate for features >> lambda and observation angles that are not
 *    grazing; wrong at the few-lambda scale (edges, sub-wavelength slits); no multiple scattering on
 *    the surface itself; the field inside shadow is not exactly zero but small;
 *  - local plane wave: radius of curvature of the surface and of the wavefront >> lambda;
 *  - receivers must lie in the half-space the patches radiate into, in a lossless medium (real k); a patch whose
 *    radiating side does not face the receiver (u.m <= 0) is skipped, so a source set seen from behind contributes nothing;
 *  - receivers must be farther from every patch than a few patch pitches, otherwise the 1/r kernel is
 *    not resolved (diagnostic min_dist_over_h);
 *  - sampling: the summand's phase must change by well under pi between neighbouring patches. For a
 *    smooth U the phase gradient along the surface is k s_t, so the step is k h |(s - u)_t|, t = tangential
 *    part, h = sqrt(area). max_phase_step reports the worst case; it is a heuristic bound (it cannot see a
 *    rough phase screen). Observed in tests/test_kirchhoff.c (disk aperture, three distances, five h each):
 *    error ~ step^2 / 24 of the incident amplitude (step 1 -> ~4%, 0.3 -> ~0.4%, 0.1 -> ~0.04%), and
 *    results with step > pi are garbage. Choose h from the accuracy you need, not from Nyquist alone.
 * Cost O(sources * receivers), trivially parallel over receivers (deterministic: each receiver is a serial
 * compensated sum, independent of the thread count).
 * References: Born & Wolf ch. 8; Goodman, Introduction to Fourier Optics ch. 3 (Kirchhoff and
 * Rayleigh-Sommerfeld); Kirchhoff = average of Rayleigh-Sommerfeld first and second kind.
 */
#ifndef WR_KIRCHHOFF_H
#define WR_KIRCHHOFF_H

#include <stddef.h>
#include "wr_vec3.h"
#include "wr_complex.h"
#include "wr_patch.h"

typedef struct {
    wr_vec3 pos;      /* patch centre */
    wr_vec3 m;        /* unit normal into the radiating half-space */
    wr_vec3 s;        /* unit direction of the radiated wave */
    double  area;
    wr_cplx u;        /* field on the receiving side of the patch */
} wr_source;

typedef struct {
    double max_phase_step;     /* rad, worst over sources and receivers */
    double min_dist_over_h;    /* smallest r / sqrt(area) */
} wr_kdiag;

/* Field at p; diag (may be NULL) is overwritten with the diagnostics for this receiver. k = 2 pi n / lambda0. */
wr_cplx wr_kirchhoff_point(const wr_source *src, size_t n, wr_vec3 p, double k, wr_kdiag *diag);

/* Fields at np points; out[np]. diag (may be NULL) receives the worst case over all receivers.
 * OpenMP over receivers. */
void wr_kirchhoff_points(const wr_source *src, size_t n, const wr_vec3 *pts, size_t np, double k,
                         wr_cplx *out, wr_kdiag *diag);

/* Smooth taper (Phase 5e): 1 for rho <= rho_a, 0 for rho >= rho_b, C-infinity in between (smooth step built from exp(-1/t)). */
double wr_taper(double rho, double rho_a, double rho_b);

/* Kirchhoff sum with each source weighted by wr_taper(lateral distance of the source from p, rho_a, rho_b), the lateral
 * distance being measured perpendicular to the unit vector `axis`. Sources farther than rho_b contribute nothing and
 * cost nothing. Meant for receivers in the near field of the sources (see wr_local.h for the assumptions). diag as in
 * wr_kirchhoff_point, over the sources that have non-zero weight. */
wr_cplx wr_kirchhoff_point_window(const wr_source *src, size_t n, wr_vec3 p, double k, wr_vec3 axis,
                                  double rho_a, double rho_b, wr_kdiag *diag);

/* Source from a patch that reflects: m = patch normal on the side of the incident light, s = mirror
 * direction of inc_dir (unit, propagation direction), u = r * u_inc, with r the amplitude reflection
 * coefficient (e.g. -1 for the ideal mirror, Fresnel r_s or r_p for a dielectric). */
wr_source wr_source_reflected(const wr_patch *p, wr_vec3 inc_dir, wr_cplx u_inc, wr_cplx r);
/* Source from a patch that simply lets the wave through unchanged (aperture): m = side the wave goes
 * to (the side inc_dir points into), s = inc_dir, u = u_inc. */
wr_source wr_source_open(const wr_patch *p, wr_vec3 inc_dir, wr_cplx u_inc);

/* Source from a patch that refracts: the wave goes to the side opposite to the incident light, in the Snell
 * direction for indices n_i -> n_t (real; the field below the surface is then radiated with k = k0 n_t),
 * u = t * u_inc with t the amplitude transmission coefficient. Returns 0 (and writes nothing) on total
 * internal reflection. */
int wr_source_transmitted(const wr_patch *p, wr_vec3 inc_dir, wr_cplx u_inc, wr_cplx t, double n_i, double n_t, wr_source *out);

#endif
