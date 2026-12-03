#include <math.h>
#include "wr_fres.h"

int wr_fres_eval(double n_i, wr_cplx n_t, double cos_i, wr_fresnel *out)
{
    if (!(n_i > 0.0) || !(cos_i > 0.0) || !(cos_i <= 1.0) || !isfinite(n_t.re) || !isfinite(n_t.im)) return 0;
    wr_cplx ratio = wr_cdiv(wr_c(n_i, 0.0), n_t);
    double sin2 = (1.0 - cos_i) * (1.0 + cos_i);
    wr_cplx arg = wr_csub(wr_c(1.0, 0.0), wr_cscale(wr_cmul(ratio, ratio), sin2));
    if (arg.im == 0.0) arg.im = 0.0;               /* turn -0.0 into +0.0: picks the decaying root */
    wr_cplx cost = wr_csqrt(arg);
    if (wr_cmul(n_t, cost).im < 0.0) cost = wr_c(-cost.re, -cost.im);

    double  a  = n_i * cos_i;
    wr_cplx B  = wr_cmul(n_t, cost);
    wr_cplx dS = wr_cadd(wr_c(a, 0.0), B);
    out->rs = wr_cdiv(wr_csub(wr_c(a, 0.0), B), dS);
    out->ts = wr_cdiv(wr_c(2.0 * a, 0.0), dS);

    wr_cplx C  = wr_cscale(n_t, cos_i), D = wr_cscale(cost, n_i);
    wr_cplx dP = wr_cadd(C, D);
    out->rp = wr_cdiv(wr_csub(D, C), dP);
    out->tp = wr_cdiv(wr_c(2.0 * a, 0.0), dP);
    out->cos_t = cost;

    out->Rs = wr_cabs2(out->rs);
    out->Rp = wr_cabs2(out->rp);
    out->Ts = B.re / a * wr_cabs2(out->ts);
    out->Tp = wr_cmul(wr_cconj(n_t), cost).re / a * wr_cabs2(out->tp);
    return 1;
}

int wr_fres_eval_c(wr_cplx n_i, wr_cplx n_t, double cos_i, wr_fresnel *out)
{
    if (!(n_i.re > 0.0) || !isfinite(n_i.im) || !(cos_i > 0.0) || !(cos_i <= 1.0) || !isfinite(n_t.re) || !isfinite(n_t.im)) return 0;
    wr_cplx ratio = wr_cdiv(n_i, n_t);
    double sin2 = (1.0 - cos_i) * (1.0 + cos_i);
    wr_cplx arg = wr_csub(wr_c(1.0, 0.0), wr_cscale(wr_cmul(ratio, ratio), sin2));
    if (arg.im == 0.0) arg.im = 0.0;
    wr_cplx cost = wr_csqrt(arg);
    if (wr_cmul(n_t, cost).im < 0.0) cost = wr_c(-cost.re, -cost.im);

    wr_cplx a  = wr_cscale(n_i, cos_i);
    wr_cplx B  = wr_cmul(n_t, cost);
    wr_cplx dS = wr_cadd(a, B);
    out->rs = wr_cdiv(wr_csub(a, B), dS);
    out->ts = wr_cdiv(wr_cscale(a, 2.0), dS);
    wr_cplx C  = wr_cscale(n_t, cos_i), D = wr_cmul(n_i, cost);
    wr_cplx dP = wr_cadd(C, D);
    out->rp = wr_cdiv(wr_csub(D, C), dP);
    out->tp = wr_cdiv(wr_cscale(a, 2.0), dP);
    out->cos_t = cost;
    double ain = n_i.re * cos_i;
    out->Rs = wr_cabs2(out->rs);
    out->Rp = wr_cabs2(out->rp);
    out->Ts = B.re / ain * wr_cabs2(out->ts);
    out->Tp = wr_cmul(wr_cconj(n_t), cost).re / ain * wr_cabs2(out->tp);
    return 1;
}
