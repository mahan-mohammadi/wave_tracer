#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "wr_image.h"

wr_screen wr_screen_make(wr_vec3 point, wr_vec3 normal)
{
    wr_screen s; s.point = point; s.normal = wr_v3_normalize(normal); return s;
}

int wr_image_create(wr_image *im, int width, int height)
{
    memset(im, 0, sizeof *im);
    if (width < 1 || height < 1) return 0;
    size_t n = (size_t)width * (size_t)height;
    im->I = calloc(n, sizeof *im->I); im->area = calloc(n, sizeof *im->area);
    if (!im->I || !im->area) { free(im->I); free(im->area); memset(im, 0, sizeof *im); return 0; }
    im->width = width; im->height = height;
    return 1;
}

void wr_image_free(wr_image *im) { free(im->I); free(im->area); memset(im, 0, sizeof *im); }

/* Hit of the camera ray with the screen plane; 0 if parallel (|cos| < 1e-9) or behind the origin. */
static int hit_screen(const wr_camera *c, const wr_screen *s, int px, int py, double jx, double jy, wr_vec3 *p)
{
    wr_ray r = wr_camera_ray(c, px, py, jx, jy, 0.5, 0.5);
    double den = wr_v3_dot(r.d, s->normal);
    if (fabs(den) < 1e-9) return 0;
    double t = wr_v3_dot(wr_v3_sub(s->point, r.o), s->normal) / den;
    if (!(t > 0.0) || !isfinite(t)) return 0;
    *p = wr_v3_madd(r.o, r.d, t);
    return 1;
}

int wr_image_render(wr_image *im, const wr_camera *c, const wr_screen *screen, int nsub,
                    wr_intensity_fn f, void *user, char *err, size_t errlen)
{
#define FAIL(...) do { if (err && errlen) snprintf(err, errlen, __VA_ARGS__); return 0; } while (0)
    if (!c || !screen || !f) FAIL("image: null argument");
    if (nsub < 1 || nsub > 64) FAIL("image: nsub must be in 1..64");
    if (c->width < 1 || c->height < 1) FAIL("image: camera has no size");
    if (c->type == WR_CAM_THIN_LENS && c->aperture > 0.0)
        FAIL("image: a thin-lens camera with aperture > 0 is not supported (no lens imaging model; geometric blur would not be wave optics)");
    if (!(wr_v3_len2(screen->normal) > 0.0)) FAIL("image: screen normal is zero");
    wr_screen sc = wr_screen_make(screen->point, screen->normal);
    if (!wr_image_create(im, c->width, c->height)) FAIL("image: out of memory");
    im->nsub = nsub;

    const size_t ns2 = (size_t)nsub * (size_t)nsub, W = (size_t)c->width;
    wr_vec3 *pts = malloc(W * ns2 * sizeof *pts);
    double *Iv = malloc(W * ns2 * sizeof *Iv);
    int *valid = malloc(W * sizeof *valid);
    if (!pts || !Iv || !valid) { free(pts); free(Iv); free(valid); wr_image_free(im); FAIL("image: out of memory"); }

    for (int py = 0; py < c->height; py++) {
        size_t np = 0;
        for (int px = 0; px < c->width; px++) {
            int ok = 1; size_t first = np; wr_vec3 q;
            for (int sy = 0; sy < nsub && ok; sy++)
                for (int sx = 0; sx < nsub && ok; sx++) {
                    if (!hit_screen(c, &sc, px, py, (sx + 0.5) / nsub, (sy + 0.5) / nsub, &q)) ok = 0;
                    else pts[np++] = q;
                }
            wr_vec3 k00, k10, k11, k01;
            ok = ok && hit_screen(c, &sc, px, py, 0.0, 0.0, &k00) && hit_screen(c, &sc, px, py, 1.0, 0.0, &k10)
                    && hit_screen(c, &sc, px, py, 1.0, 1.0, &k11) && hit_screen(c, &sc, px, py, 0.0, 1.0, &k01);
            valid[px] = ok;
            if (!ok) np = first;                                   /* drop this pixel's samples */
            else im->area[(size_t)py * W + (size_t)px] = 0.5 * wr_v3_len(wr_v3_cross(wr_v3_sub(k11, k00), wr_v3_sub(k01, k10)));
        }
        if (np > 0) {
            if (!f(user, pts, np, Iv, err, errlen)) { free(pts); free(Iv); free(valid); wr_image_free(im); return 0; }
            for (size_t i = 0; i < np; i++)
                if (!(Iv[i] >= 0.0) || !isfinite(Iv[i])) { free(pts); free(Iv); free(valid); wr_image_free(im); FAIL("image: callback returned a negative or non-finite intensity"); }
        }
        size_t at = 0;
        for (int px = 0; px < c->width; px++) {
            size_t pix = (size_t)py * W + (size_t)px;
            if (!valid[px]) { im->I[pix] = 0.0; im->area[pix] = 0.0; im->n_invalid++; continue; }
            double sum = 0.0;
            for (size_t i = 0; i < ns2; i++) sum += Iv[at++];       /* fixed order: deterministic */
            im->I[pix] = sum / (double)ns2;
        }
    }
    free(pts); free(Iv); free(valid);

    double mn = INFINITY, mx = -INFINITY, tot = 0.0, pw = 0.0; size_t nv = 0;
    for (size_t i = 0; i < (size_t)c->width * (size_t)c->height; i++) {
        if (im->area[i] <= 0.0) continue;
        mn = fmin(mn, im->I[i]); mx = fmax(mx, im->I[i]); tot += im->I[i]; pw += im->I[i] * im->area[i]; nv++;
    }
    im->min = nv ? mn : 0.0; im->max = nv ? mx : 0.0; im->mean = nv ? tot / (double)nv : 0.0; im->integral = pw;
    return 1;
#undef FAIL
}

int wr_image_write_ppm(const wr_image *im, const char *path, double white, int srgb)
{
    if (!im || !im->I) return 0;
    if (!(white > 0.0)) white = im->max;
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    fprintf(fp, "P6\n%d %d\n255\n", im->width, im->height);
    for (size_t i = 0; i < (size_t)im->width * (size_t)im->height; i++) {
        double v = white > 0.0 ? im->I[i] / white : 0.0;
        v = v < 0.0 ? 0.0 : (v > 1.0 ? 1.0 : v);
        if (srgb) v = (v <= 0.0031308) ? 12.92 * v : 1.055 * pow(v, 1.0 / 2.4) - 0.055;
        unsigned char g = (unsigned char)(255.0 * v + 0.5), px[3] = { g, g, g };
        if (fwrite(px, 1, 3, fp) != 3) { fclose(fp); return 0; }
    }
    return fclose(fp) == 0;
}

int wr_image_transport_fn(void *user, const wr_vec3 *pts, size_t n, double *I, char *err, size_t errlen)
{
    const wr_image_transport_ctx *c = user;
    wr_cplx *E = malloc((n ? n : 1) * sizeof *E);
    if (!E) { if (err && errlen) snprintf(err, errlen, "out of memory"); return 0; }
    wr_transport_field_points(c->tr, c->medium, pts, n, E, NULL);
    for (size_t i = 0; i < n; i++) I[i] = wr_cabs2(E[i]);
    free(E);
    return 1;
}

int wr_image_local_fn(void *user, const wr_vec3 *pts, size_t n, double *I, char *err, size_t errlen)
{
    const wr_image_local_ctx *c = user;
    wr_cplx *E = malloc((n ? n : 1) * sizeof *E);
    if (!E) { if (err && errlen) snprintf(err, errlen, "out of memory"); return 0; }
    int ok = wr_local_field(c->s, c->light, c->line, c->objects, c->nobj, c->par, c->win, c->medium, pts, n, E, NULL, err, errlen);
    if (ok) for (size_t i = 0; i < n; i++) I[i] = wr_cabs2(E[i]);
    free(E);
    return ok;
}
