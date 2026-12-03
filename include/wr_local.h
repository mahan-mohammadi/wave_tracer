/* wr_local.h - receiver-local, Fresnel-zone-windowed evaluation for near-field receivers (Phase 5e).
 *
 * PROBLEM. Summing the Kirchhoff integral over a whole surface needs a patch pitch of a fraction of the receiver distance z:
 * the kernel exp(ikr)/r has a phase gradient k rho / r at lateral distance rho, which grows to k. Sources far from the
 * receiver are not resolved, and a receiver 20 um above a mirror needs 0.35 um patches over the whole beam (5c: 1e6 patches
 * for a 0.4 mm region, 3e8 for a 6 mm one). The unresolved far sources are what ruins the result, yet they should not matter:
 * for a smooth source field the contributions beyond the first Fresnel zones cancel.
 *
 * MODEL. Only sources within a lateral distance rho_w of the receiver (perpendicular to `axis`, the normal of the observed
 * surface) are used, each multiplied by the smooth taper w(rho) = 1 for rho <= taper * rho_w, falling C-infinity to 0 at rho_w
 * (wr_taper). For a locally plane source field the sum over the tapered window equals the full integral up to a tail that
 * decays faster than any power of the number of Fresnel zones N = rho_w^2 / (lambda z) inside the window; a hard cut-off
 * (taper = 1) leaves an O(1) error (the circular-aperture on-axis oscillation). The patches are generated only inside the
 * window, around each receiver: the chain of 5c is built per receiver on a ball centred on it, so the cost is
 * (rho_w / h)^2 chains per receiver instead of (region / h)^2 once. Receivers are independent and run in parallel
 * (OpenMP over receivers; each result is a serial sum, so it does not depend on the thread count).
 *
 * ASSUMPTIONS AND LIMITS (besides those of wr_transport.h and wr_kirchhoff.h)
 *  - the final sources lie near the receiver's foot: the chain must bring each wave back out within `margin` of where it
 *    went in (true for normal-ish incidence on thin or weakly curved stacks; a wave that returns far from where it entered
 *    is cut by the window, and the result is then wrong without a diagnostic. Check by increasing margin and radius);
 *  - the source field must be smooth over a few window radii in the sense of a local plane wave (amplitude scale >> lambda z / rho_w;
 *    local spatial frequency << k): rings, beams and films qualify, a focus does not (use the plain transport there);
 *  - rho_w must cover many Fresnel zones (N >= ~10 in practice, see the tests) and the pitch must resolve the kernel at the
 *    window edge: k h rho_w / r <= about 1, reported as max_phase_step;
 *  - `height` (typical receiver distance from the first surface) only sets the sampling ball of mesh and sphere surfaces
 *    (3D ball of radius sqrt((rho_w + margin)^2 + height^2)); planes use the lateral radius rho_w + margin.
 */
#ifndef WR_LOCAL_H
#define WR_LOCAL_H

#include "wr_transport.h"

typedef struct {
    wr_vec3 axis;        /* unit normal of the observed surface */
    double  radius;      /* rho_w: lateral window radius, m */
    double  taper;       /* fraction of radius where the taper starts (default 0.5) */
    double  margin;      /* extra lateral radius sampled beyond rho_w so that displaced sources are found (default 0.1 rho_w) */
    double  height;      /* typical distance of the receivers from the first surface, m */
} wr_window;

wr_window wr_window_make(wr_vec3 axis, double radius, double height);

typedef struct {
    size_t max_sources;      /* largest number of secondary sources of one receiver's chain */
    double max_phase_step;   /* worst Kirchhoff phase step over receivers (within the window) */
    double min_dist_over_h;
    double max_spread;       /* worst wr_transport.max_spread */
} wr_localstats;

/* Field at pts[q] in medium `medium` from light `light`, line `line`, through the objects listed (first surfaces), by the
 * windowed receiver-local transport. Returns 1, or 0 with a message in err. st may be NULL. */
int wr_local_field(const wr_scene *s, int light, int line, const int *objects, int nobj,
                   const wr_tparams *par, const wr_window *win, int medium,
                   const wr_vec3 *pts, size_t np, wr_cplx *E, wr_localstats *st, char *err, size_t errlen);

#endif
