/* wr_transport.h - one-bounce wave-optical transport through a scene (Phase 5b).
 *
 * For one light and one spectral line, the chosen surfaces of the scene are sampled into patches
 * (wr_patch.h); every patch that the light reaches radiates a secondary source (wr_kirchhoff.h) according to
 * what the surface is:
 *   ideal mirror                 reflected source, r = -1, either side
 *   dielectric == ambient index  "virtual surface" / open aperture: the field passes unchanged. This is how
 *                                an aperture is described: the opening is a mesh made of the ambient medium
 *   other dielectric (solid)     reflected source with the Fresnel coefficient (s or p, chosen in the params)
 *                                and, unless disabled, a transmitted source radiating INTO the solid
 *                                (Snell direction; none on total internal reflection)
 *   absorber                     nothing (it only shadows)
 * Illumination: a patch is lit if the straight segment light -> patch meets no object (strict occlusion). The
 * incident field and its local direction come from the light (point: radial; plane wave and Gaussian beam: the
 * axis direction, i.e. paraxial for Gaussian beams). Lights are evaluated in the ambient medium (the vacuum
 * wavelength is divided by the ambient index).
 *
 * Field at a receiver = Kirchhoff sum over the groups that radiate into the receiver's medium. The
 * UNOBSTRUCTED incident field is not included (wr_transport_direct gives it, with visibility): whether a receiver
 * sees the light directly is the caller's scene knowledge, and for aperture problems the direct field is
 * already inside the aperture sources.
 *
 * MULTIPLE INTERACTIONS (max_depth > 1, Phase 5c). The wave leaving a patch is followed as a local plane-wave
 * tube along its geometric ray to the next surface, accumulating phase k0 n L and absorption exp(-k0 kappa L)
 * (complex index, so absorbing media work along legs). At every interaction (Fresnel, splitter, mirror) it splits
 * into reflected and transmitted children, each carrying its complex amplitude and a surface area from the tube
 * geometry (A_surface = A_perp / |cos|, A_perp conserved along a leg and compressed by refraction). Every
 * interaction yields a secondary source; the field at a receiver is the Kirchhoff sum over the FINAL sources, i.e.
 * the ones whose wave does not go on to another modelled interaction (it escapes, is cut at max_depth, or is
 * pruned below `prune` of the tube's initial power). Diffraction is therefore exact in the last leg only; the
 * earlier legs are geometric optics (valid while leg length << wavefront radius, reported as max_spread in
 * the stats). Interference between different paths happens in the final sum, coherently, with phase kept.
 * A power ledger accounts for all of the incident power. max_depth = 1 is the one-bounce transport of 5b.
 *
 * Assumptions and limits (in addition to those of wr_kirchhoff.h, which all apply):
 *  - with max_depth = 1 the sources are driven by the light alone (5b behaviour);
 *  - intermediate legs ignore diffraction and wavefront curvature (see above); an aperture or edge in the MIDDLE
 *    of a chain is not diffracted (an aperture as the FIRST surface is, exactly as in 5b);
 *  - visibility between receivers and source patches is not tested (a receiver behind an obstacle still sees
 *    the sources); receivers must have a clear view of the final sources they are meant to use;
 *  - occlusion is binary per patch, so a shadow or aperture boundary is resolved only to about one patch
 *    (first order). Describe apertures with exact geometry (virtual surface meshes) when edges matter;
 *    coplanar blockers are not detected (the occlusion test stops just before the patch);
 *  - absorbing media (kappa > 0) are supported as reflectors but no field is computed inside them;
 *  - ambient and light media must be lossless (kappa = 0); materials must be evaluated inside their validity range;
 *  - surfaces are sampled only inside the requested ball (centre, radius): sampling a whole plane or a whole
 *    sphere at wavelength-scale pitch is impossible, so the region of interest is part of the question;
 *  - self_occlusion = 0 lets a concave sheet (e.g. the inside of a spherical mirror) be lit although the closed
 *    object it belongs to would shadow it; leave it 1 for convex solids.
 */
#ifndef WR_TRANSPORT_H
#define WR_TRANSPORT_H

#include "wr_scene.h"
#include "wr_kirchhoff.h"
#include "wr_fres.h"

typedef struct {
    int     object;           /* scene object index */
    wr_vec3 center;           /* ball: sampled surface = object surface within radius of center */
    double  radius;
    int     self_occlusion;   /* 1: the object can shadow its own patches (default); 0: it cannot */
} wr_tsurface;

typedef struct {
    double pitch;             /* patch size h (m); choose from the phase-step diagnostic */
    wr_pol pol;               /* Fresnel polarization used for dielectric solids (scalar model) */
    int    transmission;      /* 1: also build transmitted sources / children */
    int    max_depth;         /* number of interactions followed per path; 1 = one bounce (default) */
    double prune;             /* drop a path when its power falls below this fraction of its initial power (default 1e-12) */
    int    receiver_only; /* opt-in: emit only last segments whose geometric ray reaches receiver */
    int    receiver_obj;
    int    keep_intermediate; /* 1: also store the non-final sources (receivers inside the scene, power checks) */
} wr_tparams;

wr_tparams wr_tparams_default(double pitch);        /* s polarization, transmission on, max_depth 1 */
wr_tsurface wr_tsurface_make(int object, wr_vec3 center, double radius);

typedef struct {
    wr_source *src; size_t n;
    int    object;
    int    medium;            /* material index of the medium the sources radiate into */
    int    transmitted;       /* 1 if these are transmitted (refracted / through a splitter) sources */
    int    final;             /* 1: the wave does not go on to another modelled interaction */
    double k;                 /* wave number in that medium, 2 pi Re(n) / lambda0 */
    double power_in;          /* power the light delivers to the lit patches of this surface (same for both groups) */
} wr_tgroup;

/* Power bookkeeping (same units as wr_transport_group_power: Sum n |u|^2 |cos| A). Every unit of incident power
 * ends in exactly one place: in = escaped + absorbed + absorber + pruned + cut + mismatch (identically, by
 * construction); for lossless media `mismatch` (the interface flux error) must be ~1e-16 of `in`, which is the real check. */
typedef struct {
    double in;          /* delivered by the light to the lit first-surface patches */
    double escaped;     /* paths that left the scene */
    double absorbed;    /* dissipated along legs in absorbing media */
    double absorber;    /* hit an absorber surface */
    double pruned;      /* dropped below the prune threshold, or an inconsistent medium sequence */
    double cut;         /* still travelling when max_depth was reached */
    double mismatch;    /* flux in minus flux out summed over all interactions (0 for lossless media) */
} wr_tledger;

typedef struct {
    wr_tgroup *g; size_t n, cap;
    wr_tledger ledger;
    double max_spread;  /* max over final sources of (path length after the first interaction) / (wavefront range of the light) */
} wr_transport;

/* Build for light `light`, spectral line `line`. Returns 1, or 0 with a message in err. */
int  wr_transport_build(const wr_scene *s, int light, int line, const wr_tsurface *surf, int nsurf,
                        const wr_tparams *par, wr_transport *out, char *err, size_t errlen);
void wr_transport_free(wr_transport *t);

enum { WR_TF_FINAL = 1, WR_TF_INTERMEDIATE = 2 };
/* Field at p inside the medium `medium` (material index; the ambient is s->ambient), summing the FINAL groups
 * (what an observer outside the interaction region sees). diag may be NULL. */
wr_cplx wr_transport_field(const wr_transport *t, int medium, wr_vec3 p, wr_kdiag *diag);
/* Same with a choice of groups: WR_TF_FINAL, WR_TF_INTERMEDIATE (needs keep_intermediate), or both. */
wr_cplx wr_transport_field_ex(const wr_transport *t, int medium, wr_vec3 p, int which, wr_kdiag *diag);
void    wr_transport_field_points(const wr_transport *t, int medium, const wr_vec3 *pts, size_t np,
                                  wr_cplx *out, wr_kdiag *diag);

/* Unobstructed incident field of the light at p (ambient medium), 0 if the segment light -> p is blocked.
 * *visible (optional) reports which. */
wr_cplx wr_transport_direct(const wr_scene *s, int light, int line, wr_vec3 p, int *visible);

/* Power radiated by a group: Sum n |u|^2 (s.m) A, n = Re(refractive index of the group's medium) at lambda0. */
double wr_transport_group_power(const wr_tgroup *g, double n_medium);

#endif
