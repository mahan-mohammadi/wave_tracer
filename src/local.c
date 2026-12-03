#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <omp.h>
#include "wr_local.h"

wr_window wr_window_make(wr_vec3 axis, double radius, double height)
{
    wr_window w; w.axis = wr_v3_normalize(axis); w.radius = radius; w.taper = 0.5; w.margin = 0.1 * radius; w.height = height; return w;
}

int wr_local_field(const wr_scene *s, int light, int line, const int *objects, int nobj,
                   const wr_tparams *par, const wr_window *win, int medium,
                   const wr_vec3 *pts, size_t np, wr_cplx *E, wr_localstats *st, char *err, size_t errlen)
{
    if (!(win->radius > 0.0) || !(win->taper >= 0.0 && win->taper < 1.0) || !(win->margin >= 0.0) || !(win->height >= 0.0)) {
        if (err && errlen) snprintf(err, errlen, "window: radius > 0, 0 <= taper < 1, margin >= 0, height >= 0 required");
        return 0;
    }
    if (nobj < 1 || nobj > 16) { if (err && errlen) snprintf(err, errlen, "1 to 16 objects"); return 0; }
    const double rho_b = win->radius + win->margin;
    const double ball = sqrt(rho_b * rho_b + win->height * win->height);
    char (*eb)[200] = calloc(np ? np : 1, sizeof *eb);
    int *ok = calloc(np ? np : 1, sizeof *ok);
    double *pstep = calloc(np ? np : 1, sizeof *pstep), *dmin = calloc(np ? np : 1, sizeof *dmin), *spread = calloc(np ? np : 1, sizeof *spread);
    size_t *nsrc = calloc(np ? np : 1, sizeof *nsrc);
    if (!eb || !ok || !pstep || !dmin || !spread || !nsrc) { free(eb); free(ok); free(pstep); free(dmin); free(spread); free(nsrc); if (err && errlen) snprintf(err, errlen, "out of memory"); return 0; }

    #pragma omp parallel for schedule(dynamic, 1)
    for (long q = 0; q < (long)np; q++) {
        wr_tsurface ts[16];
        for (int o = 0; o < nobj; o++) {
            ts[o] = wr_tsurface_make(objects[o], pts[q], s->objects[objects[o]].kind == WR_OBJ_PLANE ? rho_b : ball);
        }
        wr_transport tr;
        if (!wr_transport_build(s, light, line, ts, nobj, par, &tr, eb[q], sizeof eb[q])) continue;
        wr_cplx sum = wr_c(0.0, 0.0);
        wr_kdiag dg = { 0.0, INFINITY };
        size_t cnt = 0;
        for (size_t g = 0; g < tr.n; g++) {
            const wr_tgroup *gp = &tr.g[g];
            cnt += gp->n;
            if (!gp->final || gp->medium != medium || gp->n == 0) continue;
            wr_kdiag d;
            sum = wr_cadd(sum, wr_kirchhoff_point_window(gp->src, gp->n, pts[q], gp->k, win->axis, win->taper * win->radius, win->radius, &d));
            if (d.max_phase_step > dg.max_phase_step) dg.max_phase_step = d.max_phase_step;
            if (d.min_dist_over_h < dg.min_dist_over_h) dg.min_dist_over_h = d.min_dist_over_h;
        }
        E[q] = sum; pstep[q] = dg.max_phase_step; dmin[q] = dg.min_dist_over_h; spread[q] = tr.max_spread; nsrc[q] = cnt;
        wr_transport_free(&tr);
        ok[q] = 1;
    }
    int good = 1;
    for (size_t q = 0; q < np; q++) if (!ok[q]) { good = 0; if (err && errlen) snprintf(err, errlen, "receiver %zu: %s", q, eb[q][0] ? eb[q] : "failed"); break; }
    if (good && st) {
        memset(st, 0, sizeof *st); st->min_dist_over_h = INFINITY;
        for (size_t q = 0; q < np; q++) {
            if (nsrc[q] > st->max_sources) st->max_sources = nsrc[q];
            if (pstep[q] > st->max_phase_step) st->max_phase_step = pstep[q];
            if (dmin[q] < st->min_dist_over_h) st->min_dist_over_h = dmin[q];
            if (spread[q] > st->max_spread) st->max_spread = spread[q];
        }
    }
    free(eb); free(ok); free(pstep); free(dmin); free(spread); free(nsrc);
    return good;
}
