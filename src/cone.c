#include <stdio.h>
#include <math.h>
#include "wr_cone.h"

int wr_cone_make(wr_cone *c, wr_vec3 x0, wr_vec3 d, wr_vec3 major_hint, double a, double b,
                 double tan_a, double tan_b, char *err, size_t errlen)
{
#define FAIL(...) do { if (err && errlen) snprintf(err, errlen, __VA_ARGS__); return 0; } while (0)
    double v[] = { x0.x, x0.y, x0.z, d.x, d.y, d.z, major_hint.x, major_hint.y, major_hint.z, a, b, tan_a, tan_b };
    for (size_t i = 0; i < sizeof v / sizeof v[0]; i++) if (!isfinite(v[i])) FAIL("cone: non-finite input");
    if (!(wr_v3_len2(d) > 0.0)) FAIL("cone: direction is zero");
    if (a < 0.0 || b < 0.0) FAIL("cone: semi-axes must be >= 0");
    if (tan_a < 0.0 || tan_b < 0.0) FAIL("cone: opening-angle tangents must be >= 0");
    wr_vec3 dn = wr_v3_normalize(d);
    wr_vec3 u = wr_v3_madd(major_hint, dn, -wr_v3_dot(major_hint, dn));
    if (wr_v3_len2(u) < 1e-24 * (1.0 + wr_v3_len2(major_hint))) {           /* hint parallel to d or zero: any orthogonal direction */
        wr_vec3 t = fabs(dn.x) < 0.9 ? wr_v3(1, 0, 0) : wr_v3(0, 1, 0);
        u = wr_v3_madd(t, dn, -wr_v3_dot(t, dn));
    }
    u = wr_v3_normalize(u);
    c->x0 = x0; c->d = dn; c->ua = u; c->ub = wr_v3_cross(dn, u);           /* (ua, ub, d): ua x ub = d */
    c->a = a; c->b = b; c->tan_a = tan_a; c->tan_b = tan_b;
    return 1;
#undef FAIL
}

int wr_cone_propagate(const wr_cone *in, double z, wr_cone *out)
{
    if (!(z >= 0.0) || !isfinite(z)) return 0;
    *out = *in;
    out->x0 = wr_v3_madd(in->x0, in->d, z);
    out->a = in->a + z * in->tan_a;
    out->b = in->b + z * in->tan_b;
    return 1;
}

void wr_cone_semi_axes(const wr_cone *c, double z, double *A, double *B)
{
    if (A) *A = c->a + z * c->tan_a;
    if (B) *B = c->b + z * c->tan_b;
}

double wr_cone_cross_area(const wr_cone *c, double z)
{
    double A, B; wr_cone_semi_axes(c, z, &A, &B);
    return 3.14159265358979323846 * A * B;
}

double wr_cone_solid_angle_param(const wr_cone *c) { return c->tan_a * c->tan_b; }
double wr_cone_depth(const wr_cone *c, wr_vec3 p) { return wr_v3_dot(wr_v3_sub(p, c->x0), c->d); }

int wr_cone_contains(const wr_cone *c, wr_vec3 p)
{
    wr_vec3 r = wr_v3_sub(p, c->x0);
    double z = wr_v3_dot(r, c->d);
    if (z < 0.0) return 0;
    double A, B; wr_cone_semi_axes(c, z, &A, &B);
    double u = wr_v3_dot(r, c->ua), v = wr_v3_dot(r, c->ub);
    if (A <= 0.0 || B <= 0.0) {                       /* degenerate cross-section: contained only on the degenerate image */
        if (A <= 0.0 && u != 0.0) return 0;
        if (B <= 0.0 && v != 0.0) return 0;
        double s = 0.0;
        if (A > 0.0) s += (u / A) * (u / A);
        if (B > 0.0) s += (v / B) * (v / B);
        return s <= 1.0;
    }
    return (u / A) * (u / A) + (v / B) * (v / B) <= 1.0;
}

double wr_cone_frustum_delta(const wr_cone *c) { return 2.0 * c->a; }

int wr_cone_in_frustum(const wr_cone *c, wr_vec3 p, double dmin)
{
    double z = wr_cone_depth(c, p);
    return z >= dmin && z < dmin + wr_cone_frustum_delta(c) && wr_cone_contains(c, p);
}

double wr_ballistic_next(double B) { return fmin(WR_BALLISTIC_SCALE * B, WR_BALLISTIC_BMAX); }
