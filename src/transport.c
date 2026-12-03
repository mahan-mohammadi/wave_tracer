#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <omp.h>
#include "wr_transport.h"
#include "wr_sum.h"
#include "wr_optics.h"

wr_tparams wr_tparams_default(double pitch)
{
    wr_tparams p; p.pitch = pitch; p.pol = WR_POL_S; p.transmission = 1; p.max_depth = 1; p.prune = 1e-12; p.keep_intermediate = 0; p.receiver_only=0; p.receiver_obj=-1; return p;
}

wr_tsurface wr_tsurface_make(int object, wr_vec3 center, double radius)
{
    wr_tsurface t; t.object = object; t.center = center; t.radius = radius; t.self_occlusion = 1; return t;
}

static int fail(char *err, size_t n, const char *fmt, const char *a)
{
    if (err && n) snprintf(err, n, fmt, a ? a : "");
    return 0;
}

/* ---- growable arrays -------------------------------------------------------------------- */
typedef struct { wr_source *p; size_t n, cap; } srcvec;
static int sv_push(srcvec *v, wr_source s)
{
    if (v->n == v->cap) {
        size_t c = v->cap ? 2 * v->cap : 1024;
        wr_source *q = realloc(v->p, c * sizeof *q);
        if (!q) return 0;
        v->p = q; v->cap = c;
    }
    v->p[v->n++] = s;
    return 1;
}

static int add_group(wr_transport *t, srcvec *v, int object, int medium, int transmitted, double k, double pin)
{
    if (t->n == t->cap) {
        size_t c = t->cap ? 2 * t->cap : 4;
        wr_tgroup *q = realloc(t->g, c * sizeof *q);
        if (!q) return 0;
        t->g = q; t->cap = c;
    }
    wr_tgroup g = { v->p, v->n, object, medium, transmitted, 1, k, pin };
    t->g[t->n++] = g;
    v->p = NULL; v->n = v->cap = 0;
    return 1;
}

void wr_transport_free(wr_transport *t)
{
    for (size_t i = 0; i < t->n; i++) free(t->g[i].src);
    free(t->g);
    t->g = NULL; t->n = t->cap = 0;
}

/* ---- scene helpers ---------------------------------------------------------------------- */
static int object_hit(const wr_object *o, const wr_ray *r, wr_hit *h)
{
    switch (o->kind) {
    case WR_OBJ_SPHERE: return wr_sphere_intersect(&o->sphere, r, h);
    case WR_OBJ_PLANE:  return wr_plane_intersect(&o->plane, r, h);
    case WR_OBJ_MESH:   return wr_bvh_intersect(&o->bvh, r, h);
    }
    return 0;
}

static int blocked(const wr_scene *s, wr_vec3 origin, wr_vec3 dir, double dist, int own, int ignore_own)
{
    wr_ray r = wr_ray_make(origin, dir);
    r.tmax = dist - fmax(2e-9, 1e-9 * dist);
    if (!(r.tmax > r.tmin)) return 0;
    for (int i = 0; i < s->nobj; i++) {
        if (ignore_own && i == own) continue;
        wr_hit h;
        if (object_hit(&s->objects[i], &r, &h)) return 1;
    }
    return 0;
}

static int lossless_index(const wr_scene *s, int mat, double lambda0, double *n, char *err, size_t errlen)
{
    int in = 1;
    wr_cplx c = wr_material_index(&s->materials[mat], lambda0, &in);
    if (!in) return fail(err, errlen, "material '%s' used outside its validity range", s->materials[mat].name);
    *n = c.re;
    return 1;
}

static wr_light light_in_medium(const wr_light *l, double n)
{
    wr_light m = *l;
    for (int i = 0; i < m.spectrum.n; i++) m.spectrum.lambda[i] /= n;
    return m;
}

/* Incident field and local propagation direction at p; returns 0 if p coincides with a point light. */
static int incident(const wr_light *lm, int line, wr_vec3 p, wr_cplx *u, wr_vec3 *dir)
{
    if (lm->type == WR_LIGHT_POINT) {
        wr_vec3 rel = wr_v3_sub(p, lm->pos);
        double r = wr_v3_len(rel);
        if (!(r > 0.0)) return 0;
        *dir = wr_v3_scale(rel, 1.0 / r);
    } else {
        *dir = lm->dir;
    }
    *u = wr_light_field(lm, p, line);
    return 1;
}

typedef struct { wr_vec3 c; double diag; int finite; } sbounds;

static sbounds scene_sbounds(const wr_scene *s)
{
    sbounds b = { wr_v3(0, 0, 0), 0.0, 0 };
    wr_aabb a = wr_scene_bounds(s);
    if (a.lo.x <= a.hi.x) { b.c = wr_aabb_centroid(&a); b.diag = wr_v3_len(wr_v3_sub(a.hi, a.lo)); b.finite = 1; }
    return b;
}

static wr_vec3 shadow_origin(const wr_light *lm, const sbounds *b, wr_vec3 p, wr_vec3 dir)
{
    if (lm->type == WR_LIGHT_POINT) return lm->pos;
    double reach = 1.0 + (b->finite ? b->diag + wr_v3_len(wr_v3_sub(p, b->c)) : 0.0);
    return wr_v3_madd(p, dir, -reach);
}

/* ---- sampling of the requested region ---------------------------------------------------- */
static int sample_region(const wr_scene *s, const wr_tsurface *ts, double h, wr_patchset *ps, char *err, size_t errlen)
{
    const wr_object *o = &s->objects[ts->object];
    if (!(ts->radius > 0.0)) return fail(err, errlen, "surface '%s': radius must be > 0", o->name);
    int ok = 0;
    if (o->kind == WR_OBJ_PLANE) {
        wr_vec3 c = wr_v3_madd(ts->center, o->plane.normal, -wr_v3_dot(wr_v3_sub(ts->center, o->plane.point), o->plane.normal));
        ok = wr_patch_sample_disk(ps, c, o->plane.normal, ts->radius, h);
    } else if (o->kind == WR_OBJ_SPHERE) {
        wr_vec3 ax = wr_v3_sub(ts->center, o->sphere.center);
        if (!(wr_v3_len2(ax) > 0.0)) return fail(err, errlen, "surface '%s': centre must differ from the sphere centre", o->name);
        double R = o->sphere.radius, x = ts->radius / (2.0 * R);
        double th = x >= 1.0 ? WR_PI : 2.0 * asin(x);
        ok = wr_patch_sample_sphere_cap(ps, o->sphere.center, R, ax, th, h);
    } else {
        ok = 1;
        for (size_t i = 0; i < o->mesh->nt && ok; i++) {
            wr_triangle t = wr_mesh_triangle(o->mesh, i);
            wr_vec3 lo = wr_v3_min(t.v0, wr_v3_min(t.v1, t.v2)), hi = wr_v3_max(t.v0, wr_v3_max(t.v1, t.v2));
            double d2 = 0.0;
            double c[3] = {ts->center.x, ts->center.y, ts->center.z}, l[3] = {lo.x, lo.y, lo.z}, u[3] = {hi.x, hi.y, hi.z};
            for (int a = 0; a < 3; a++) { double e = fmax(fmax(l[a] - c[a], c[a] - u[a]), 0.0); d2 += e * e; }
            if (d2 > ts->radius * ts->radius) continue;
            ok = wr_patch_sample_triangle_ball(ps, &t, h, ts->center, ts->radius);
        }
    }
    if (!ok) return fail(err, errlen, "surface '%s': sampling failed (pitch too small for the region, or out of memory)", o->name);
    return 1;
}

/* ---- build: first interactions from the light, then (max_depth > 1) the chain ----------------------- */
typedef struct { srcvec v; int object, medium, transmitted, final; } deepgroup;

typedef struct {
    const wr_scene *s; const wr_tparams *par; wr_light lm; int line;
    double lambda0, k0, n_amb, rho0;
    wr_transport *out;
    srcvec *first_refl, *first_trans;          /* final sources of the current first surface */
    deepgroup *deep; size_t ndeep, capdeep;
    int oom;
} ctx_t;

static wr_cplx index_of(const ctx_t *c, int mat)
{
    int in = 1;
    return wr_material_index(&c->s->materials[mat], c->lambda0, &in);
}

static void emit(ctx_t *c, int first, int transmitted, int object, int medium, int final, wr_source src)
{
    if (!final && !c->par->keep_intermediate) return;
    if (index_of(c, medium).im > 0.0) return;                 /* field inside absorbing media is not evaluated */
    srcvec *v = NULL;
    if (first && final) v = transmitted ? c->first_trans : c->first_refl;
    else {
        for (size_t i = 0; i < c->ndeep; i++)
            if (c->deep[i].object == object && c->deep[i].medium == medium && c->deep[i].transmitted == transmitted && c->deep[i].final == final) { v = &c->deep[i].v; break; }
        if (!v) {
            if (c->ndeep == c->capdeep) {
                size_t cap = c->capdeep ? 2 * c->capdeep : 8;
                deepgroup *q = realloc(c->deep, cap * sizeof *q);
                if (!q) { c->oom = 1; return; }
                c->deep = q; c->capdeep = cap;
            }
            deepgroup d; memset(&d, 0, sizeof d);
            d.object = object; d.medium = medium; d.transmitted = transmitted; d.final = final;
            c->deep[c->ndeep] = d;
            v = &c->deep[c->ndeep++].v;
        }
    }
    if (!sv_push(v, src)) c->oom = 1;
}

static void interact(ctx_t *c, int first, int front, wr_vec3 pos, wr_vec3 dir, wr_cplx u, wr_vec3 ngeo, int obj,
                     int medium, double Aperp, int depth, double P0, double spath, int passes);

/* Follow a child ray from pos along dir. Returns 1 if it reached another surface (which then consumed it). */
static int advance(ctx_t *c, wr_vec3 pos, wr_vec3 dir, wr_cplx u, int medium, double Aperp, double P,
                   int depth_next, double P0, double spath, int passes)
{
    wr_tledger *L = &c->out->ledger;
    wr_ray r = wr_ray_make(pos, dir);
    wr_hit h;
    if (passes > 64 || !wr_scene_intersect(c->s, &r, &h)) { L->escaped += P; return 0; }
    wr_cplx n_c = index_of(c, medium);
    double decay = exp(-c->k0 * n_c.im * h.t), phase = c->k0 * n_c.re * h.t;
    wr_cplx u2 = wr_cscale(wr_cmul(u, wr_cexp_i(phase)), decay);
    double P2 = P * decay * decay;
    L->absorbed += P - P2;
    if(c->par->receiver_only && h.obj==c->par->receiver_obj) { L->absorber += P2; return 2; }
    const wr_object *o = &c->s->objects[h.obj];
    if (c->s->materials[o->material].surface == WR_SURF_DIELECTRIC && o->material != c->s->ambient &&
        medium != wr_scene_medium_before(c->s, &h)) {            /* medium sequence not representable (touching media) */
        L->pruned += P2;
        return 0;
    }
    interact(c, 0, h.front, h.p, dir, u2, h.n, h.obj, medium, Aperp, depth_next, P0, spath + h.t, passes);
    return 1;
}

static void interact(ctx_t *c, int first, int front, wr_vec3 pos, wr_vec3 dir, wr_cplx u, wr_vec3 ngeo, int obj,
                     int medium, double Aperp, int depth, double P0, double spath, int passes)
{
    const wr_scene *s = c->s; const wr_tparams *par = c->par;
    wr_tledger *L = &c->out->ledger;
    const wr_object *o = &s->objects[obj];
    const wr_material *mat = &s->materials[o->material];
    wr_cplx n_i = index_of(c, medium);
    double P = n_i.re * wr_cabs2(u) * Aperp;
    double cos_in = fabs(wr_v3_dot(dir, ngeo));
    if (!(cos_in > 1e-9)) { L->pruned += P; return; }
    double Asurf = Aperp / cos_in;
    wr_vec3 nface = wr_v3_dot(dir, ngeo) < 0.0 ? ngeo : wr_v3_neg(ngeo);

    typedef struct { wr_vec3 dir, m; wr_cplx coef; int medium, transmitted; double Aperp; } child_t;
    child_t ch[2]; int nch = 0;
    int virt = 0;
    wr_cplx n_t = n_i; int med_after = medium;
    if (mat->surface == WR_SURF_ABSORBER) { L->absorber += P; return; }
    if (mat->surface == WR_SURF_DIELECTRIC) {
        med_after = front ? o->material : s->ambient;
        n_t = index_of(c, med_after);
        virt = (o->material == s->ambient) || (index_of(c, o->material).re == c->n_amb && index_of(c, o->material).im == 0.0);
    }
    if (virt && !first) {                                       /* a ray crossing an opening later in the chain: unaffected */
        wr_cplx u2 = u;
        (void)advance(c, pos, dir, u2, medium, Aperp, P, depth, P0, spath, passes + 1);
        return;
    }
    if (virt) {
        ch[nch++] = (child_t){ dir, wr_v3_dot(dir, ngeo) >= 0.0 ? ngeo : wr_v3_neg(ngeo), wr_c(1, 0), medium, 0, Aperp };
    } else if (mat->surface == WR_SURF_IDEAL_MIRROR) {
        ch[nch++] = (child_t){ wr_v3_reflect(dir, nface), nface, wr_c(-1.0, 0.0), medium, 0, Aperp };
    } else if (mat->surface == WR_SURF_SPLITTER) {
        double R = mat->reflectance;
        ch[nch++] = (child_t){ wr_v3_reflect(dir, nface), nface, wr_c(0.0, sqrt(R)), medium, 0, Aperp };
        if (par->transmission) ch[nch++] = (child_t){ dir, wr_v3_neg(nface), wr_c(sqrt(1.0 - R), 0.0), medium, 1, Aperp };
    } else {                                                    /* dielectric interface */
        wr_fresnel f;
        if (!wr_fres_eval_c(n_i, n_t, fmin(1.0, cos_in), &f)) { L->pruned += P; return; }
        ch[nch++] = (child_t){ wr_v3_reflect(dir, nface), nface, wr_fres_r(&f, par->pol), medium, 0, Aperp };
        wr_vec3 dt;
        if (par->transmission && wr_v3_refract(dir, nface, n_i.re / n_t.re, &dt))
            ch[nch++] = (child_t){ dt, wr_v3_neg(nface), wr_fres_t(&f, par->pol), med_after, 1, Asurf * fabs(wr_v3_dot(dt, ngeo)) };
    }

    double Pout = 0.0, Pc[2];
    for (int i = 0; i < nch; i++) {
        wr_cplx nm = index_of(c, ch[i].medium);
        Pc[i] = nm.re * wr_cabs2(wr_cmul(u, ch[i].coef)) * ch[i].Aperp;
        Pout += Pc[i];
    }
    L->mismatch += P - Pout;

    for (int i = 0; i < nch; i++) {
        wr_source src;
        src.pos = pos; src.m = ch[i].m; src.s = ch[i].dir; src.area = Asurf; src.u = wr_cmul(u, ch[i].coef);
        if (Pc[i] < par->prune * P0) { L->pruned += Pc[i]; continue; }
        int final = 1;
        if (depth >= par->max_depth) { L->cut += Pc[i]; if(par->receiver_only) final=0; }
        else {
            int cont = advance(c, pos, ch[i].dir, src.u, ch[i].medium, ch[i].Aperp, Pc[i], depth + 1, P0, spath, passes);
            final = c->par->receiver_only ? cont==2 : !cont;
        }
        if (c->rho0 > 0.0) { double sp = spath / c->rho0; if (sp > c->out->max_spread) c->out->max_spread = sp; }
        emit(c, first, ch[i].transmitted, obj, ch[i].medium, final, src);
    }
}

int wr_transport_build(const wr_scene *s, int light, int line, const wr_tsurface *surf, int nsurf,
                       const wr_tparams *par, wr_transport *out, char *err, size_t errlen)
{
    memset(out, 0, sizeof *out);
    if (light < 0 || light >= s->nlight) return fail(err, errlen, "unknown light%s", NULL);
    const wr_light *L = &s->lights[light];
    if (line < 0 || line >= L->spectrum.n) return fail(err, errlen, "unknown spectral line%s", NULL);
    if (!(par->pitch > 0.0)) return fail(err, errlen, "pitch must be > 0%s", NULL);
    if (par->max_depth < 1) return fail(err, errlen, "max_depth must be >= 1%s", NULL);
    double lambda0 = L->spectrum.lambda[line], n_amb;
    wr_cplx camb = wr_material_index(&s->materials[s->ambient], lambda0, &(int){1});
    if (camb.im != 0.0) return fail(err, errlen, "ambient medium must be lossless%s", NULL);
    if (!lossless_index(s, s->ambient, lambda0, &n_amb, err, errlen)) return 0;
    wr_light lm = light_in_medium(L, n_amb);
    double k_amb = WR_TWO_PI * n_amb / lambda0;
    sbounds sb = scene_sbounds(s);
    ctx_t c; memset(&c, 0, sizeof c);
    c.s = s; c.par = par; c.lm = lm; c.line = line; c.lambda0 = lambda0; c.k0 = WR_TWO_PI / lambda0; c.n_amb = n_amb; c.out = out;
    double rho_plane = INFINITY;
    if (L->type == WR_LIGHT_GAUSSIAN) rho_plane = WR_PI * L->waist * L->waist * n_amb / lambda0;

    for (int is = 0; is < nsurf; is++) {
        const wr_tsurface *ts = &surf[is];
        if (ts->object < 0 || ts->object >= s->nobj) { wr_transport_free(out); free(c.deep); return fail(err, errlen, "unknown object index%s", NULL); }
        const wr_object *o = &s->objects[ts->object];
        const wr_material *mat = &s->materials[o->material];
        wr_patchset ps; wr_patchset_init(&ps);
        if (!sample_region(s, ts, par->pitch, &ps, err, errlen)) { wr_patchset_free(&ps); wr_transport_free(out); free(c.deep); return 0; }

        int solid = 0;
        wr_cplx n_obj = wr_c(1.0, 0.0);
        if (mat->surface == WR_SURF_DIELECTRIC) {
            int in = 1;
            n_obj = wr_material_index(mat, lambda0, &in);
            if (!in) { wr_patchset_free(&ps); wr_transport_free(out); free(c.deep); return fail(err, errlen, "material '%s' used outside its validity range", mat->name); }
            solid = !((o->material == s->ambient) || (n_obj.re == n_amb && n_obj.im == 0.0));
        }
        srcvec refl = {0}, trans = {0};
        c.first_refl = &refl; c.first_trans = &trans;
        double pin = 0.0;
        size_t ndeep0 = c.ndeep; (void)ndeep0;
        for (size_t i = 0; i < ps.n && !c.oom; i++) {
            const wr_patch *p = &ps.p[i];
            wr_cplx u; wr_vec3 dir;
            if (!incident(&lm, line, p->pos, &u, &dir)) continue;
            double cdn = wr_v3_dot(dir, p->n);
            if (solid && !(cdn < 0.0)) continue;                   /* back side of a solid: not reached directly */
            wr_vec3 so = shadow_origin(&lm, &sb, p->pos, dir);
            if (blocked(s, so, dir, wr_v3_len(wr_v3_sub(p->pos, so)), ts->object, !ts->self_occlusion)) continue;
            double P0 = n_amb * wr_cabs2(u) * fabs(cdn) * p->area;
            pin += P0; out->ledger.in += P0;
            c.rho0 = L->type == WR_LIGHT_POINT ? wr_v3_len(wr_v3_sub(p->pos, lm.pos)) : (L->type == WR_LIGHT_GAUSSIAN ? rho_plane : 0.0);
            interact(&c, 1, cdn < 0.0, p->pos, dir, u, p->n, ts->object, s->ambient, p->area * fabs(cdn), 1, P0, 0.0, 0);
        }
        wr_patchset_free(&ps);
        int want_t = (solid && par->transmission && n_obj.im == 0.0) || (mat->surface == WR_SURF_SPLITTER && par->transmission);
        int ok = !c.oom && add_group(out, &refl, ts->object, s->ambient, 0, k_amb, pin);
        if (ok) { out->g[out->n - 1].final = 1; }
        if (ok && want_t) {
            int tmed = solid ? o->material : s->ambient;
            double kt = WR_TWO_PI * (solid ? n_obj.re : n_amb) / lambda0;
            ok = add_group(out, &trans, ts->object, tmed, 1, kt, pin);
            if (ok) out->g[out->n - 1].final = 1; else free(trans.p);
        } else free(trans.p);
        if (!ok) { free(refl.p); wr_transport_free(out); free(c.deep); return fail(err, errlen, "out of memory%s", NULL); }
    }
    for (size_t i = 0; i < c.ndeep; i++) {
        deepgroup *d = &c.deep[i];
        double k = WR_TWO_PI * index_of(&c, d->medium).re / lambda0;
        if (d->v.n == 0) { free(d->v.p); continue; }
        if (!add_group(out, &d->v, d->object, d->medium, d->transmitted, k, 0.0)) { free(c.deep); wr_transport_free(out); return fail(err, errlen, "out of memory%s", NULL); }
        out->g[out->n - 1].final = d->final;
    }
    free(c.deep);
    return 1;
}

/* ---- evaluation ------------------------------------------------------------------------- */
wr_cplx wr_transport_field_ex(const wr_transport *t, int medium, wr_vec3 p, int which, wr_kdiag *diag)
{
    wr_cplx sum = wr_c(0.0, 0.0);
    wr_kdiag acc = { 0.0, INFINITY };
    for (size_t i = 0; i < t->n; i++) {
        const wr_tgroup *g = &t->g[i];
        if (g->medium != medium || g->n == 0) continue;
        if (!((g->final && (which & WR_TF_FINAL)) || (!g->final && (which & WR_TF_INTERMEDIATE)))) continue;
        wr_kdiag d;
        sum = wr_cadd(sum, wr_kirchhoff_point(g->src, g->n, p, g->k, &d));
        if (d.max_phase_step > acc.max_phase_step) acc.max_phase_step = d.max_phase_step;
        if (d.min_dist_over_h < acc.min_dist_over_h) acc.min_dist_over_h = d.min_dist_over_h;
    }
    if (diag) *diag = acc;
    return sum;
}

wr_cplx wr_transport_field(const wr_transport *t, int medium, wr_vec3 p, wr_kdiag *diag)
{
    return wr_transport_field_ex(t, medium, p, WR_TF_FINAL, diag);
}

void wr_transport_field_points(const wr_transport *t, int medium, const wr_vec3 *pts, size_t np,
                               wr_cplx *out, wr_kdiag *diag)
{
    double pmax = 0.0, dmin = INFINITY;
    #pragma omp parallel for schedule(static) if(!omp_in_parallel()) reduction(max:pmax) reduction(min:dmin)
    for (long i = 0; i < (long)np; i++) {
        wr_kdiag d;
        out[i] = wr_transport_field(t, medium, pts[i], &d);
        if (d.max_phase_step > pmax) pmax = d.max_phase_step;
        if (d.min_dist_over_h < dmin) dmin = d.min_dist_over_h;
    }
    if (diag) { diag->max_phase_step = pmax; diag->min_dist_over_h = dmin; }
}

wr_cplx wr_transport_direct(const wr_scene *s, int light, int line, wr_vec3 p, int *visible)
{
    if (visible) *visible = 0;
    if (light < 0 || light >= s->nlight) return wr_c(0.0, 0.0);
    const wr_light *L = &s->lights[light];
    double n_amb;
    if (!lossless_index(s, s->ambient, L->spectrum.lambda[line], &n_amb, NULL, 0)) return wr_c(0.0, 0.0);
    wr_light lm = light_in_medium(L, n_amb);
    wr_cplx u; wr_vec3 dir;
    if (!incident(&lm, line, p, &u, &dir)) return wr_c(0.0, 0.0);
    sbounds sb = scene_sbounds(s);
    wr_vec3 o = shadow_origin(&lm, &sb, p, dir);
    if (blocked(s, o, dir, wr_v3_len(wr_v3_sub(p, o)), -1, 0)) return wr_c(0.0, 0.0);
    if (visible) *visible = 1;
    return u;
}

double wr_transport_group_power(const wr_tgroup *g, double n_medium)
{
    wr_ksum k = wr_ksum_zero();
    for (size_t i = 0; i < g->n; i++) wr_ksum_add(&k, n_medium * wr_cabs2(g->src[i].u) * wr_v3_dot(g->src[i].s, g->src[i].m) * g->src[i].area);
    return wr_ksum_value(&k);
}
