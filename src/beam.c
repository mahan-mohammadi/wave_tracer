#include <stdio.h>
#include <math.h>
#include "wr_beam.h"

int wr_beam_make(wr_beam *b, wr_vec3 x0, wr_vec3 d, wr_vec3 major_hint, double k, double sa, double sb, double rho,
                 char *err, size_t errlen)
{
#define FAIL(...) do { if (err && errlen) snprintf(err, errlen, __VA_ARGS__); return 0; } while (0)
    double v[] = { k, sa, sb, rho };
    for (size_t i = 0; i < 4; i++) if (!isfinite(v[i])) FAIL("beam: non-finite parameter");
    if (!(k > 0.0)) FAIL("beam: wavenumber must be > 0");
    if (!(sa > 0.0) || !(sb > 0.0)) FAIL("beam: Sigma must be positive definite (sa, sb > 0)");
    if (rho < 0.0) FAIL("beam: rho must be >= 0");
    wr_cone f;                                           /* reuse the cone's orthonormal frame construction */
    if (!wr_cone_make(&f, x0, d, major_hint, 0.0, 0.0, 0.0, 0.0, err, errlen)) return 0;
    b->x0 = f.x0; b->d = f.d; b->ua = f.ua; b->ub = f.ub;
    b->k = k; b->sa = sa; b->sb = sb; b->rho = rho;
    return 1;
#undef FAIL
}

int wr_beam_make_waist(wr_beam *b, wr_vec3 x0, wr_vec3 d, wr_vec3 major_hint, double wavelength, double w0a, double w0b,
                       char *err, size_t errlen)
{
    if (!(wavelength > 0.0) || !isfinite(wavelength) || !(w0a > 0.0) || !(w0b > 0.0) || !isfinite(w0a) || !isfinite(w0b)) {
        if (err && errlen) snprintf(err, errlen, "beam: wavelength and waists must be finite and > 0");
        return 0;
    }
    return wr_beam_make(b, x0, d, major_hint, 2.0 * 3.14159265358979323846 / wavelength, 0.5 * w0a * w0a, 0.5 * w0b * w0b, 0.0, err, errlen);
}

int wr_beam_propagate(const wr_beam *in, double z, wr_beam *out)
{
    if (!(z >= 0.0) || !isfinite(z)) return 0;
    *out = *in;
    out->x0 = wr_v3_madd(in->x0, in->d, z);              /* r0 + (z / k) k0 = r0 + z d */
    out->rho = in->rho + z / in->k;                      /* Eq. 20 */
    return 1;
}

void wr_beam_var_x(const wr_beam *b, double *va, double *vb)
{
    if (va) *va = 0.5 * b->sa + b->rho * b->rho / (2.0 * b->sa);
    if (vb) *vb = 0.5 * b->sb + b->rho * b->rho / (2.0 * b->sb);
}

void wr_beam_var_k(const wr_beam *b, double *va, double *vb)
{
    if (va) *va = 0.5 / b->sa;
    if (vb) *vb = 0.5 / b->sb;
}

void wr_beam_uncertainty(const wr_beam *b, double *ua, double *ub)
{
    double xa, xb, ka, kb; wr_beam_var_x(b, &xa, &xb); wr_beam_var_k(b, &ka, &kb);
    if (ua) *ua = sqrt(xa * ka);
    if (ub) *ub = sqrt(xb * kb);
}

double wr_beam_radius_a(const wr_beam *b) { double v; wr_beam_var_x(b, &v, NULL); return 2.0 * sqrt(v); }
double wr_beam_radius_b(const wr_beam *b) { double v; wr_beam_var_x(b, NULL, &v); return 2.0 * sqrt(v); }

double wr_beam_intensity(const wr_beam *b, double power, wr_vec3 p)
{
    wr_vec3 r = wr_v3_sub(p, b->x0);
    double u = wr_v3_dot(r, b->ua), v = wr_v3_dot(r, b->ub);
    double r2 = b->rho * b->rho;
    double ca = b->sa / (b->sa * b->sa + r2), cb = b->sb / (b->sb * b->sb + r2);
    return power * sqrt(ca * cb) / 3.14159265358979323846 * exp(-ca * u * u - cb * v * v);
}

int wr_beam_to_cone(const wr_beam *b, double nsigma, wr_cone *c, char *err, size_t errlen)
{
    if (!(nsigma > 0.0) || !isfinite(nsigma)) { if (err && errlen) snprintf(err, errlen, "beam: nsigma must be > 0"); return 0; }
    double xa, xb, ka, kb; wr_beam_var_x(b, &xa, &xb); wr_beam_var_k(b, &ka, &kb);
    if (!wr_cone_make(c, b->x0, b->d, b->ua, nsigma * sqrt(xa), nsigma * sqrt(xb), nsigma * sqrt(ka) / b->k, nsigma * sqrt(kb) / b->k, err, errlen))
        return 0;
    return 1;
}
