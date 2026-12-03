#include <math.h>
#include "wr_kirchhoff.h"
#include "wr_sum.h"
#include "wr_optics.h"

wr_cplx wr_kirchhoff_point(const wr_source *src, size_t n, wr_vec3 p, double k, wr_kdiag *diag)
{
    wr_ksum sr = wr_ksum_zero(), si = wr_ksum_zero();
    double pmax = 0.0, dmin = INFINITY;
    for (size_t j = 0; j < n; j++) {
        const wr_source *q = &src[j];
        wr_vec3 d = wr_v3_sub(p, q->pos);
        double r = wr_v3_len(d);
        if (!(r > 0.0)) continue;                          /* receiver on a patch centre: skipped (see header) */
        wr_vec3 u = wr_v3_scale(d, 1.0 / r);
        double um = wr_v3_dot(u, q->m), sm = wr_v3_dot(q->s, q->m);
        if (!(um > 0.0)) continue;                         /* receiver behind the patch: outside the region the integral is valid for */
        wr_cplx g  = wr_cscale(wr_cexp_i(k * r), 1.0 / r);
        wr_cplx br = wr_c(um + sm, um / (k * r));
        wr_cplx w  = wr_cmul(wr_cmul(q->u, g), br);
        double  f  = k * q->area / (4.0 * WR_PI);
        wr_ksum_add(&sr, f * w.im);                        /* times -i: (a + ib)(-i) = b - ia */
        wr_ksum_add(&si, -f * w.re);
        if (diag) {
            wr_vec3 v = wr_v3_sub(q->s, u);
            wr_vec3 vt = wr_v3_madd(v, q->m, -wr_v3_dot(v, q->m));
            double h = sqrt(q->area);
            double step = k * h * wr_v3_len(vt);
            if (step > pmax) pmax = step;
            if (h > 0.0 && r / h < dmin) dmin = r / h;
        }
    }
    if (diag) { diag->max_phase_step = pmax; diag->min_dist_over_h = dmin; }
    return wr_c(wr_ksum_value(&sr), wr_ksum_value(&si));
}

void wr_kirchhoff_points(const wr_source *src, size_t n, const wr_vec3 *pts, size_t np, double k,
                         wr_cplx *out, wr_kdiag *diag)
{
    double pmax = 0.0, dmin = INFINITY;
    #pragma omp parallel for schedule(static) reduction(max:pmax) reduction(min:dmin)
    for (long i = 0; i < (long)np; i++) {
        wr_kdiag d;
        out[i] = wr_kirchhoff_point(src, n, pts[i], k, diag ? &d : NULL);
        if (diag) {
            if (d.max_phase_step > pmax) pmax = d.max_phase_step;
            if (d.min_dist_over_h < dmin) dmin = d.min_dist_over_h;
        }
    }
    if (diag) { diag->max_phase_step = pmax; diag->min_dist_over_h = dmin; }
}

wr_source wr_source_reflected(const wr_patch *p, wr_vec3 inc_dir, wr_cplx u_inc, wr_cplx r)
{
    wr_source s;
    s.pos = p->pos;
    s.m = wr_v3_dot(inc_dir, p->n) < 0.0 ? p->n : wr_v3_neg(p->n);
    s.s = wr_v3_reflect(inc_dir, s.m);
    s.area = p->area;
    s.u = wr_cmul(r, u_inc);
    return s;
}

wr_source wr_source_open(const wr_patch *p, wr_vec3 inc_dir, wr_cplx u_inc)
{
    wr_source s;
    s.pos = p->pos;
    s.m = wr_v3_dot(inc_dir, p->n) >= 0.0 ? p->n : wr_v3_neg(p->n);
    s.s = inc_dir;
    s.area = p->area;
    s.u = u_inc;
    return s;
}

int wr_source_transmitted(const wr_patch *p, wr_vec3 inc_dir, wr_cplx u_inc, wr_cplx t, double n_i, double n_t, wr_source *out)
{
    wr_vec3 n_in = wr_v3_dot(inc_dir, p->n) < 0.0 ? p->n : wr_v3_neg(p->n);   /* normal on the incident side */
    wr_vec3 s;
    if (!wr_v3_refract(inc_dir, n_in, n_i / n_t, &s)) return 0;
    out->pos = p->pos;
    out->m = wr_v3_neg(n_in);
    out->s = s;
    out->area = p->area;
    out->u = wr_cmul(t, u_inc);
    return 1;
}

double wr_taper(double rho, double rho_a, double rho_b)
{
    if (!(rho > rho_a)) return 1.0;
    if (!(rho < rho_b)) return 0.0;
    double u = (rho - rho_a) / (rho_b - rho_a);
    double a = exp(-1.0 / u), b = exp(-1.0 / (1.0 - u));
    return b / (a + b);
}

wr_cplx wr_kirchhoff_point_window(const wr_source *src, size_t n, wr_vec3 p, double k, wr_vec3 axis,
                                  double rho_a, double rho_b, wr_kdiag *diag)
{
    wr_ksum sr = wr_ksum_zero(), si = wr_ksum_zero();
    double pmax = 0.0, dmin = INFINITY, rb2 = rho_b * rho_b;
    for (size_t j = 0; j < n; j++) {
        const wr_source *q = &src[j];
        wr_vec3 d = wr_v3_sub(p, q->pos);
        double along = wr_v3_dot(d, axis);
        double lat2 = wr_v3_len2(d) - along * along;
        if (lat2 >= rb2) continue;
        double wt = wr_taper(sqrt(fmax(lat2, 0.0)), rho_a, rho_b);
        if (wt == 0.0) continue;
        double r = wr_v3_len(d);
        if (!(r > 0.0)) continue;
        wr_vec3 u = wr_v3_scale(d, 1.0 / r);
        double um = wr_v3_dot(u, q->m), sm = wr_v3_dot(q->s, q->m);
        if (!(um > 0.0)) continue;
        wr_cplx g  = wr_cscale(wr_cexp_i(k * r), 1.0 / r);
        wr_cplx br = wr_c(um + sm, um / (k * r));
        wr_cplx w  = wr_cmul(wr_cmul(q->u, g), br);
        double  f  = wt * k * q->area / (4.0 * WR_PI);
        wr_ksum_add(&sr, f * w.im);
        wr_ksum_add(&si, -f * w.re);
        if (diag) {
            wr_vec3 v = wr_v3_sub(q->s, u);
            wr_vec3 vt = wr_v3_madd(v, q->m, -wr_v3_dot(v, q->m));
            double h = sqrt(q->area), step = k * h * wr_v3_len(vt);
            if (step > pmax) pmax = step;
            if (h > 0.0 && r / h < dmin) dmin = r / h;
        }
    }
    if (diag) { diag->max_phase_step = pmax; diag->min_dist_over_h = dmin; }
    return wr_c(wr_ksum_value(&sr), wr_ksum_value(&si));
}
