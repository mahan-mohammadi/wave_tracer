/* wr_cone.h - elliptical-cone beam envelopes for wave tracing (Phase 5g-1).
 *
 * SOURCE. Steinberg & Pharr, "Wave Tracing: Generalizing The Path Integral To Wave Optics", Computer Graphics Forum 45(2), 2026
 * (arXiv:2508.17386; the published version, section 4.2, is the reference here). A beam is a Gaussian beam of physical light transport (PLT); its spatial extent in free space is
 * an elliptical cone, which is a tight envelope for it. Parameters of the envelope (Section 5.1, item 3):
 *   x0        mean position at the origin of the cone,          d   mean propagation direction (unit),
 *   a, b      major and minor semi-axes at x0 (a >= b by convention, not required here),
 *   tan_a, tan_b   tangents of the major and minor opening (half) angles (>= 0).
 * Free-space propagation by z >= 0 (their Eq. 12):   x0 -> x0 + z d,   a -> a + z tan_a,   b -> b + z tan_b,   d and angles unchanged.
 * The cross-section at depth z is the ellipse with semi-axes A(z) = a + z tan_a (along ua) and B(z) = b + z tan_b (along ub).
 * The elliptical conic frustum used as an interaction region holds the intersected triangles with depths in [dmin, dmin + delta),
 * depth measured along d, with delta = 2 a (their ad hoc choice, "twice the length of the major axis").
 * Ballistic propagation after sourcing or an interaction: ray segments of up to B wavelengths; the PUBLISHED version sets (ad hoc) the
 * initial B = 2 lambda, the scaling factor s = 4 and the maximum 2^16 lambda. (arXiv v1 had B = 10, doubling, maximum 2^10: superseded.)
 *
 * WHAT THIS MODULE DOES NOT DO (and what is therefore NOT validated): the map from a Gaussian beam's space-frequency moments to
 * (a, b, tan_a, tan_b) (it is in the paper's supplement, not yet read), cone-triangle intersection, scattering and diffraction.
 * Facts derived here, not taken from the paper, are marked DERIVED and tested: the frustum is convex (its cross-section is the
 * Minkowski sum of the ellipse (a, b) and z times the ellipse (tan_a, tan_b), which is convex for all z >= 0) and the invariants below.
 *
 * INVARIANT. tan_a * tan_b is unchanged by free-space propagation (the solid angle of the beam); the cross-section area
 * pi A(z) B(z) is quadratic in z with leading coefficient pi tan_a tan_b.
 */
#ifndef WR_CONE_H
#define WR_CONE_H

#include <stddef.h>
#include "wr_vec3.h"

typedef struct {
    wr_vec3 x0, d, ua, ub;   /* d unit, ua and ub unit, mutually orthogonal, (ua, ub, d) right-handed */
    double  a, b, tan_a, tan_b;
} wr_cone;

/* Build a cone. d need not be unit; major_hint gives the direction of the major axis (its component along d is removed; if it is
 * parallel to d or zero, an arbitrary orthogonal direction is used). Returns 1, or 0 with a message for non-finite input,
 * d = 0, a or b < 0, tan_a or tan_b < 0. */
int wr_cone_make(wr_cone *c, wr_vec3 x0, wr_vec3 d, wr_vec3 major_hint, double a, double b,
                 double tan_a, double tan_b, char *err, size_t errlen);

/* Free-space propagation by z >= 0 (Eq. 12). Returns 0 and leaves *out untouched for z < 0 or non-finite z. */
int  wr_cone_propagate(const wr_cone *in, double z, wr_cone *out);

void   wr_cone_semi_axes(const wr_cone *c, double z, double *A, double *B);   /* A(z), B(z) for z >= 0 */
double wr_cone_cross_area(const wr_cone *c, double z);                        /* pi A(z) B(z) */
double wr_cone_solid_angle_param(const wr_cone *c);                           /* tan_a * tan_b */
double wr_cone_depth(const wr_cone *c, wr_vec3 p);                            /* (p - x0) . d */

/* p inside the cone: depth >= 0 and (u / A)^2 + (v / B)^2 <= 1 with u, v the coordinates along ua, ub. A degenerate cross-section
 * (A or B = 0) contains only points on the axis ellipse's degenerate image (the segment or point). */
int wr_cone_contains(const wr_cone *c, wr_vec3 p);

/* Frustum rule: delta = 2 a, and membership of p in the frustum [dmin, dmin + delta) of the cone. */
double wr_cone_frustum_delta(const wr_cone *c);
int    wr_cone_in_frustum(const wr_cone *c, wr_vec3 p, double dmin);

/* Ballistic segment length schedule, in wavelengths (published reference renderer's ad hoc values). */
#define WR_BALLISTIC_B0    2.0
#define WR_BALLISTIC_SCALE 4.0
#define WR_BALLISTIC_BMAX  65536.0       /* 2^16 */
double wr_ballistic_next(double B);   /* min(s B, WR_BALLISTIC_BMAX) */

#endif
