#include <stdlib.h>
#include <math.h>
#include "wr_patch.h"
#include "wr_sum.h"
#include "wr_optics.h"

void wr_patchset_init(wr_patchset *s) { s->p = NULL; s->n = 0; s->cap = 0; }
void wr_patchset_free(wr_patchset *s) { free(s->p); wr_patchset_init(s); }

static int reserve(wr_patchset *s, size_t extra)
{
    if (s->n + extra <= s->cap) return 1;
    size_t cap = s->cap ? s->cap : 256;
    while (cap < s->n + extra) cap *= 2;
    wr_patch *q = realloc(s->p, cap * sizeof *q);
    if (!q) return 0;
    s->p = q; s->cap = cap;
    return 1;
}

int wr_patchset_add(wr_patchset *s, wr_patch p)
{
    if (!reserve(s, 1)) return 0;
    s->p[s->n++] = p;
    return 1;
}

double wr_patchset_area(const wr_patchset *s)
{
    wr_ksum k = wr_ksum_zero();
    for (size_t i = 0; i < s->n; i++) wr_ksum_add(&k, s->p[i].area);
    return wr_ksum_value(&k);
}

int wr_patch_sample_triangle(wr_patchset *s, const wr_triangle *tri, double h)
{
    if (!(h > 0.0)) return 0;
    double area = wr_triangle_area(tri);
    if (!(area > 0.0)) return 1;
    wr_vec3 n = wr_triangle_normal(tri);
    wr_vec3 e0 = wr_v3_sub(tri->v1, tri->v0), e1 = wr_v3_sub(tri->v2, tri->v0), e2 = wr_v3_sub(tri->v2, tri->v1);
    double emax = fmax(wr_v3_len(e0), fmax(wr_v3_len(e1), wr_v3_len(e2)));
    double mf = ceil(emax / h);
    if (!(mf < 1e5)) return 0;                       /* m*m would be absurd; refuse instead of exhausting memory */
    size_t m = mf < 1.0 ? 1 : (size_t)mf;
    if (!reserve(s, m * m)) return 0;
    double inv = 1.0 / (double)m, pa = area * inv * inv;
    for (size_t i = 0; i < m; i++)
        for (size_t j = 0; i + j < m; j++) {
            double u = ((double)i + 1.0 / 3.0) * inv, v = ((double)j + 1.0 / 3.0) * inv;
            wr_patch up = { wr_v3_madd(wr_v3_madd(tri->v0, e0, u), e1, v), n, pa };
            s->p[s->n++] = up;
            if (i + j + 1 < m) {
                u = ((double)i + 2.0 / 3.0) * inv; v = ((double)j + 2.0 / 3.0) * inv;
                wr_patch dn = { wr_v3_madd(wr_v3_madd(tri->v0, e0, u), e1, v), n, pa };
                s->p[s->n++] = dn;
            }
        }
    return 1;
}

int wr_patch_sample_mesh(wr_patchset *s, const wr_mesh *m, double h)
{
    for (size_t i = 0; i < m->nt; i++) {
        wr_triangle t = wr_mesh_triangle(m, i);
        if (!wr_patch_sample_triangle(s, &t, h)) return 0;
    }
    return 1;
}

int wr_patch_sample_disk(wr_patchset *s, wr_vec3 center, wr_vec3 normal, double radius, double h)
{
    if (!(h > 0.0) || !(radius > 0.0)) return 0;
    wr_vec3 n = wr_v3_normalize(normal), t, b;
    if (wr_v3_len2(n) == 0.0) return 0;
    wr_v3_basis(n, &t, &b);
    double nrf = ceil(radius / h);
    if (!(nrf < 1e5)) return 0;
    size_t nr = (size_t)nrf;
    double dr = radius / (double)nr;
    for (size_t i = 0; i < nr; i++) {
        double r = ((double)i + 0.5) * dr;
        double naf = ceil(WR_TWO_PI * r / h);
        size_t na = naf < 1.0 ? 1 : (size_t)naf;
        if (!reserve(s, na)) return 0;
        double dphi = WR_TWO_PI / (double)na;
        for (size_t j = 0; j < na; j++) {
            double phi = ((double)j + 0.5) * dphi;
            wr_vec3 pos = wr_v3_madd(wr_v3_madd(center, t, r * cos(phi)), b, r * sin(phi));
            wr_patch p = { pos, n, r * dr * dphi };
            s->p[s->n++] = p;
        }
    }
    return 1;
}

int wr_patch_sample_sphere_cap(wr_patchset *s, wr_vec3 center, double radius, wr_vec3 axis, double theta_max, double h)
{
    if (!(h > 0.0) || !(radius > 0.0) || !(theta_max > 0.0) || theta_max > WR_PI) return 0;
    wr_vec3 a = wr_v3_normalize(axis), t, b;
    if (wr_v3_len2(a) == 0.0) return 0;
    wr_v3_basis(a, &t, &b);
    double nf = ceil(radius * theta_max / h);
    if (!(nf < 1e5)) return 0;
    size_t nth = (size_t)nf;
    double dth = theta_max / (double)nth;
    for (size_t i = 0; i < nth; i++) {
        double t0 = (double)i * dth, t1 = t0 + dth, tm = 0.5 * (t0 + t1);
        double ring = WR_TWO_PI * radius * radius * (cos(t0) - cos(t1));
        double naf = ceil(WR_TWO_PI * radius * sin(tm) / h);
        size_t na = naf < 1.0 ? 1 : (size_t)naf;
        if (!reserve(s, na)) return 0;
        double dphi = WR_TWO_PI / (double)na;
        for (size_t j = 0; j < na; j++) {
            double phi = ((double)j + 0.5) * dphi;
            wr_vec3 n = wr_v3_madd(wr_v3_madd(wr_v3_scale(a, cos(tm)), t, sin(tm) * cos(phi)), b, sin(tm) * sin(phi));
            wr_patch p = { wr_v3_madd(center, n, radius), n, ring / (double)na };
            s->p[s->n++] = p;
        }
    }
    return 1;
}

int wr_patch_sample_triangle_ball(wr_patchset *s, const wr_triangle *tri, double h, wr_vec3 center, double radius)
{
    if (!(h > 0.0) || !(radius > 0.0)) return 0;
    double area = wr_triangle_area(tri);
    if (!(area > 0.0)) return 1;
    wr_vec3 n = wr_triangle_normal(tri);
    wr_vec3 e0 = wr_v3_sub(tri->v1, tri->v0), e1 = wr_v3_sub(tri->v2, tri->v0), e2 = wr_v3_sub(tri->v2, tri->v1);
    double emax = fmax(wr_v3_len(e0), fmax(wr_v3_len(e1), wr_v3_len(e2)));
    double mf = ceil(emax / h);
    if (!(mf < 1e6)) return 0;
    long m = mf < 1.0 ? 1 : (long)mf;
    wr_vec3 nn = wr_v3_cross(e0, e1);
    double d2 = wr_v3_len2(nn);
    wr_vec3 g0 = wr_v3_scale(wr_v3_cross(e1, nn), 1.0 / d2), g1 = wr_v3_scale(wr_v3_cross(nn, e0), 1.0 / d2);
    wr_vec3 rel = wr_v3_sub(center, tri->v0);
    double uc = wr_v3_dot(rel, g0), vc = wr_v3_dot(rel, g1), ru = radius * wr_v3_len(g0), rv = radius * wr_v3_len(g1);
    long i0 = (long)floor((double)m * (uc - ru)) - 1, i1 = (long)ceil((double)m * (uc + ru)) + 1;
    long j0 = (long)floor((double)m * (vc - rv)) - 1, j1 = (long)ceil((double)m * (vc + rv)) + 1;
    if (i0 < 0) i0 = 0;
    if (j0 < 0) j0 = 0;
    if (i1 > m - 1) i1 = m - 1;
    if (j1 > m - 1) j1 = m - 1;
    double inv = 1.0 / (double)m, pa = area * inv * inv, r2 = radius * radius;
    for (long i = i0; i <= i1; i++)
        for (long j = j0; j <= j1 && i + j < m; j++) {
            for (int k = 0; k < 2; k++) {
                if (k == 1 && i + j + 1 >= m) break;
                double off = k ? 2.0 / 3.0 : 1.0 / 3.0;
                double u = ((double)i + off) * inv, v = ((double)j + off) * inv;
                wr_vec3 pos = wr_v3_madd(wr_v3_madd(tri->v0, e0, u), e1, v);
                if (wr_v3_len2(wr_v3_sub(pos, center)) > r2) continue;
                wr_patch p = { pos, n, pa };
                if (!wr_patchset_add(s, p)) return 0;
            }
        }
    return 1;
}
