/* wr_patch.h - surface sampling into patches (Phase 5a).
 *
 * A patch is a small flat piece of surface: centre, unit geometric normal, area. A surface is replaced by
 * patches so the wave field can be evaluated by a quadrature of the Kirchhoff integral (wr_kirchhoff.h).
 * Triangles are subdivided into m*m congruent sub-triangles (m = ceil(longest edge / h)); each sub-triangle
 * is one patch at its centroid with area A/m^2 (midpoint rule: exact for linear integrands, second order).
 * The sampler knows nothing about waves; the sampling pitch h must be chosen from the optics
 * (see the phase-step diagnostic in wr_kirchhoff.h): roughly lambda / (2 sin theta_max) or finer.
 */
#ifndef WR_PATCH_H
#define WR_PATCH_H

#include <stddef.h>
#include "wr_vec3.h"
#include "wr_geom.h"
#include "wr_mesh.h"

typedef struct { wr_vec3 pos, n; double area; } wr_patch;
typedef struct { wr_patch *p; size_t n, cap; } wr_patchset;

void wr_patchset_init(wr_patchset *s);
void wr_patchset_free(wr_patchset *s);
int  wr_patchset_add(wr_patchset *s, wr_patch p);           /* 1 ok, 0 out of memory */
double wr_patchset_area(const wr_patchset *s);               /* compensated */

/* All return 1 on success, 0 on bad argument (h <= 0, radius <= 0) or out of memory. Degenerate
 * triangles are skipped. Patch normal = triangle normal (counter-clockwise outward). */
int wr_patch_sample_triangle(wr_patchset *s, const wr_triangle *tri, double h);
/* Same, but only the patches whose centre lies within the ball (centre, radius); cost ~ the ball, not the triangle. */
int wr_patch_sample_triangle_ball(wr_patchset *s, const wr_triangle *tri, double h, wr_vec3 center, double radius);
int wr_patch_sample_mesh(wr_patchset *s, const wr_mesh *m, double h);
/* Disk of the given radius, polar midpoint rule: ring width <= h, arc length <= h. Area is exact. */
int wr_patch_sample_disk(wr_patchset *s, wr_vec3 center, wr_vec3 normal, double radius, double h);

/* Spherical cap: points of the sphere (center, radius) within polar angle theta_max (<= pi) of the unit
 * direction axis. Normals are outward (away from the centre), positions lie exactly on the sphere, areas are
 * exact (rings of equal polar width, equal azimuth cells), midpoint rule: second order. */
int wr_patch_sample_sphere_cap(wr_patchset *s, wr_vec3 center, double radius, wr_vec3 axis, double theta_max, double h);

#endif
