#define _XOPEN_SOURCE 700
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "wr_test.h"
#include "wr_transport.h"
#include "wr_optics.h"

static const double LAM = 0.5e-6;

static void rect_mesh(wr_mesh *m, double x0, double x1, double y0, double y1, double z, int nx, int ny)
{
    m->nv = (size_t)(nx + 1) * (ny + 1); m->nt = (size_t)nx * ny * 2;
    m->v = malloc(m->nv * sizeof *m->v); m->idx = malloc(3 * m->nt * sizeof *m->idx);
    for (int j = 0; j <= ny; j++)
        for (int i = 0; i <= nx; i++)
            m->v[(size_t)j * (nx + 1) + i] = wr_v3(x0 + (x1 - x0) * i / nx, y0 + (y1 - y0) * j / ny, z);
    size_t t = 0;
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) {
            uint32_t a = (uint32_t)(j * (nx + 1) + i), b = a + 1, c = b + (uint32_t)(nx + 1), d = a + (uint32_t)(nx + 1);
            m->idx[3 * t] = a; m->idx[3 * t + 1] = b; m->idx[3 * t + 2] = c; t++;
            m->idx[3 * t] = a; m->idx[3 * t + 1] = c; m->idx[3 * t + 2] = d; t++;
        }
}

static int mat(wr_scene *s, wr_material m) { char e[100]; int i = wr_scene_add_material(s, &m, e, sizeof e); return i; }
static int add_light(wr_scene *s, wr_light l) { char e[100]; return wr_scene_add_light(s, &l, e, sizeof e); }

/* separable paraxial Fresnel factor of one slit of width a centred at c (see test_kirchhoff.c) */
static wr_cplx fres1d(double x, double a, double k, double z, double lam)
{
    const int n = 2000; double h = a / n; wr_cplx s = wr_c(0, 0);
    for (int i = 0; i <= n; i++) {
        double xp = -a / 2 + i * h, w = (i == 0 || i == n) ? 1.0 : ((i & 1) ? 4.0 : 2.0);
        s = wr_cadd(s, wr_cscale(wr_cexp_i(k * (x - xp) * (x - xp) / (2 * z)), w));
    }
    return wr_cmul(wr_cscale(s, h / 3.0), wr_cscale(wr_cexp_i(-WR_PI / 4), 1.0 / sqrt(lam * z)));
}

static double rel(wr_cplx a, wr_cplx b) { return wr_cabs(wr_csub(a, b)) / wr_cabs(b); }

int main(void)
{
    const double k = WR_TWO_PI / LAM;
    char err[200];

    /* ---- 1. Gaussian beam on a flat surface: reflection (mirror and dielectric) and refraction ------------- */
    {
        const double w0 = 60e-6, D = 3e-3, nt = 1.5;
        for (int pass = 0; pass < 2; pass++) {
            double th = pass == 0 ? 30.0 * WR_PI / 180.0 : 0.0;
            for (int kind = 0; kind < 2; kind++) {                      /* 0: ideal mirror, 1: glass */
                if (kind == 0 && pass == 1) continue;
                wr_scene s; CHECK(wr_scene_init(&s));
                int m = kind == 0 ? mat(&s, wr_material_mirror("mirror")) : mat(&s, wr_material_constant("glass", nt, 0.0));
                CHECK(wr_scene_add_plane(&s, "surface", m, wr_v3(0, 0, 0), wr_v3(0, 0, 1), err, sizeof err) >= 0);
                wr_vec3 din = wr_v3(sin(th), 0, -cos(th)), dref = wr_v3(sin(th), 0, cos(th));
                CHECK(add_light(&s, wr_light_gaussian("beam", wr_v3(0, 0, 0), din, w0, LAM, 1.0)) >= 0);
                wr_tsurface ts = wr_tsurface_make(0, wr_v3(0, 0, 0), 0.3e-3);
                wr_tparams par = wr_tparams_default(0.7e-6);
                wr_transport tr;
                CHECK(wr_transport_build(&s, 0, 0, &ts, 1, &par, &tr, err, sizeof err));
                wr_light img = wr_light_gaussian("img", wr_v3(0, 0, 0), dref, w0, LAM, 1.0);
                wr_vec3 e1 = wr_v3(cos(th), 0, -sin(th)), e2 = wr_v3(0, 1, 0);
                double offs[5][3] = {{0, 0, D}, {0, 0, 3 * D}, {40e-6, 0, D}, {0, 40e-6, D}, {-60e-6, 30e-6, 2 * D}};
                double worst = 0.0, wstep = 0.0;
                wr_fresnel f; wr_fres_eval(1.0, wr_c(nt, 0.0), cos(th), &f);
                wr_cplx r = kind == 0 ? wr_c(-1.0, 0.0) : f.rs;
                for (int i = 0; i < 5; i++) {
                    wr_vec3 P = wr_v3_madd(wr_v3_madd(wr_v3_scale(dref, offs[i][2]), e1, offs[i][0]), e2, offs[i][1]);
                    wr_kdiag d; wr_cplx u = wr_transport_field(&tr, 0, P, &d);
                    wr_cplx want = wr_cmul(r, wr_light_field(&img, P, 0));
                    worst = fmax(worst, rel(u, want)); wstep = fmax(wstep, d.max_phase_step);
                }
                printf("transport: Gaussian beam (w0 = 60 um) reflected, %s, theta %.0f deg: %zu patches, phase step %.2f, worst error vs image beam %.2e\n",
                       kind == 0 ? "ideal mirror" : "glass (s)", th * 180 / WR_PI, tr.g[0].n, wstep, worst);
                CHECK(worst < 2e-3);
                if (kind == 1) {                                        /* refraction into the glass */
                    CHECK(tr.n == 2 && tr.g[1].transmitted && tr.g[1].medium == 1);
                    double k2 = k * nt;
                    if (pass == 1) {                                    /* normal incidence: exact transmitted beam, waist w0, wavelength lambda/n */
                        wr_light tb = wr_light_gaussian("tb", wr_v3(0, 0, 0), wr_v3(0, 0, -1), w0, LAM / nt, wr_fres_t(&f, WR_POL_S).re);
                        double we = 0.0;
                        double pts[4][3] = {{0, 0, 2e-3}, {0, 0, 8e-3}, {30e-6, 0, 4e-3}, {0, -45e-6, 6e-3}};
                        for (int i = 0; i < 4; i++) {
                            wr_vec3 P = wr_v3(pts[i][0], pts[i][1], -pts[i][2]);
                            we = fmax(we, rel(wr_transport_field(&tr, 1, P, NULL), wr_light_field(&tb, P, 0)));
                        }
                        printf("transport: refracted Gaussian beam, normal incidence, in glass: worst error vs exact transmitted beam %.2e\n", we);
                        CHECK(we < 1e-3);
                    } else {                                            /* oblique: receiver on the Snell axis, stationary-phase closed form */
                        double st = sin(th) / nt, ct = sqrt(1 - st * st), Dt = 4e-3;
                        wr_vec3 sdir = wr_v3(st, 0, -ct);
                        wr_vec3 P = wr_v3_scale(sdir, Dt);
                        double wx = w0 / cos(th), wy = w0, Hx = k2 * ct * ct / Dt, Hy = k2 / Dt;
                        wr_cplx cx = wr_cdiv(wr_c(1, 0), wr_csqrt(wr_c(1.0, 2.0 / (Hx * wx * wx))));
                        wr_cplx cy = wr_cdiv(wr_c(1, 0), wr_csqrt(wr_c(1.0, 2.0 / (Hy * wy * wy))));
                        wr_cplx want = wr_cmul(wr_cscale(wr_cexp_i(k2 * Dt), 1.0), wr_cmul(f.ts, wr_cmul(cx, cy)));
                        wr_cplx u = wr_transport_field(&tr, 1, P, NULL);
                        double e = rel(u, want);
                        /* a receiver 120 um off the Snell axis must see far less: the direction comes out of the sum */
                        wr_vec3 Pf = wr_v3_madd(P, wr_v3(ct, 0, st), 120e-6);
                        double off = wr_cabs(wr_transport_field(&tr, 1, Pf, NULL)) / wr_cabs(u);
                        printf("transport: refracted Gaussian beam, 30 deg: |t| %.4f, error vs closed form on the Snell axis %.2e, off-axis (120 um) amplitude ratio %.3f\n",
                               wr_cabs(f.ts), e, off);
                        CHECK(e < 5e-3);
                    }
                }
                wr_transport_free(&tr); wr_scene_free(&s);
            }
        }
    }

    /* ---- 2. Concave spherical mirror -> Airy pattern in the focal plane ------------------------------------ */
    {
        const double R = 0.1, f = R / 2, a_chord = 1e-3;
        wr_scene s; CHECK(wr_scene_init(&s));
        int m = mat(&s, wr_material_mirror("mirror"));
        CHECK(wr_scene_add_sphere(&s, "bowl", m, wr_v3(0, 0, R), R, err, sizeof err) >= 0);
        CHECK(add_light(&s, wr_light_plane_wave("pw", wr_v3(0, 0, 0), wr_v3(0, 0, -1), LAM, 1.0)) >= 0);
        wr_tsurface ts = wr_tsurface_make(0, wr_v3(0, 0, 0), a_chord);
        ts.self_occlusion = 0;                                              /* inside of the sphere: concave sheet */
        wr_tparams par = wr_tparams_default(10e-6);
        wr_transport tr; CHECK(wr_transport_build(&s, 0, 0, &ts, 1, &par, &tr, err, sizeof err));
        double a = R * sin(2.0 * asin(a_chord / (2 * R)));
        enum { NP = 21 };
        wr_vec3 pts[NP]; wr_cplx u[NP]; wr_kdiag d;
        for (int i = 0; i < NP; i++) pts[i] = wr_v3(4e-6 * i, 0, f);
        wr_transport_field_points(&tr, 0, pts, NP, u, &d);
        double I0 = wr_cabs2(u[0]), worst = 0.0;
        for (int i = 0; i < NP; i++) {
            double v = k * a * pts[i].x / f, airy = v == 0.0 ? 1.0 : pow(2.0 * j1(v) / v, 2.0);
            worst = fmax(worst, fabs(wr_cabs2(u[i]) / I0 - airy));
        }
        /* first dark ring: scan for the minimum */
        double rmin = 0, imin = 1e9;
        for (int i = 0; i <= 400; i++) { double x = 8e-6 + 14e-6 * i / 400.0; wr_cplx c = wr_transport_field(&tr, 0, wr_v3(x, 0, f), NULL); double I = wr_cabs2(c) / I0; if (I < imin) { imin = I; rmin = x; } }
        double r1 = 0.6098 * LAM * f / a;                        /* first Airy zero: v = 3.8317, radius = 0.61 lambda f / a */
        printf("transport: spherical mirror R = 100 mm, aperture %.3f mm (Fresnel number %.0f), %zu patches, phase step %.3f\n", a * 1e3, a * a / (LAM * f), tr.g[0].n, d.max_phase_step);
        printf("   focal-plane profile vs Airy (2 J1(v)/v)^2: max |difference| %.4f of the peak; first zero at %.2f um (Airy %.2f um); peak intensity |U|^2 = %.1f (geometric-optics value N_F^2 pi^2 = %.0f)\n",
               worst, rmin * 1e6, r1 * 1e6, I0, pow(WR_PI * a * a / (LAM * f), 2.0));
        CHECK(d.max_phase_step < 0.25);
        CHECK(worst < 1e-3);
        CHECK(fabs(rmin / r1 - 1.0) < 0.01);
        wr_transport_free(&tr); wr_scene_free(&s);
    }

    /* ---- 3. Double slit as a scene: two openings (meshes of the ambient medium), nothing else -------------- */
    {
        const double a = 20e-6, d = 100e-6, b = 400e-6, z = 0.5;     /* window +-1.5 mm: the paraxial reference drops k rho^4/(8 z^3) = 6e-5 rad there */
        double err_prev = 0.0;
        for (int ref = 0; ref < 2; ref++) {
            int nx = ref ? 40 : 20, ny = ref ? 800 : 400;                  /* 1.0 um and 0.5 um cells */
            wr_scene s; CHECK(wr_scene_init(&s));
            wr_mesh m1, m2; rect_mesh(&m1, -d / 2 - a / 2, -d / 2 + a / 2, -b / 2, b / 2, 0.0, nx, ny); rect_mesh(&m2, d / 2 - a / 2, d / 2 + a / 2, -b / 2, b / 2, 0.0, nx, ny);
            CHECK(wr_scene_add_mesh(&s, "slit1", 0, &m1, err, sizeof err) >= 0);
            CHECK(wr_scene_add_mesh(&s, "slit2", 0, &m2, err, sizeof err) >= 0);
            CHECK(add_light(&s, wr_light_plane_wave("pw", wr_v3(0, 0, 0), wr_v3(0, 0, 1), LAM, 1.0)) >= 0);
            wr_tsurface ts[2] = { wr_tsurface_make(0, wr_v3(-d / 2, 0, 0), 1e-3), wr_tsurface_make(1, wr_v3(d / 2, 0, 0), 1e-3) };
            wr_tparams par = wr_tparams_default(1.6e-6);
            wr_transport tr; CHECK(wr_transport_build(&s, 0, 0, ts, 2, &par, &tr, err, sizeof err));
            CHECK(tr.n == 2 && tr.g[0].n == (size_t)nx * ny * 2 && tr.g[1].n == (size_t)nx * ny * 2);
            enum { NX = 121 };
            wr_vec3 pts[NX]; wr_cplx u[NX], u1[NX], u2[NX]; wr_kdiag dg;
            for (int i = 0; i < NX; i++) pts[i] = wr_v3(-1.5e-3 + 25e-6 * i, 0, z);
            wr_transport_field_points(&tr, 0, pts, NX, u, &dg);
            wr_transport t1 = { .g = &tr.g[0], .n = 1, .cap = 1 }, t2 = { .g = &tr.g[1], .n = 1, .cap = 1 };
            wr_transport_field_points(&t1, 0, pts, NX, u1, NULL); wr_transport_field_points(&t2, 0, pts, NX, u2, NULL);
            double pk = 0, e = 0, lin = 0, inc = 0;
            wr_cplx Fy = fres1d(0.0, b, k, z, LAM);
            for (int i = 0; i < NX; i++) {
                wr_cplx rf = wr_cmul(wr_cexp_i(k * z), wr_cmul(Fy, wr_cadd(fres1d(pts[i].x + d / 2, a, k, z, LAM), fres1d(pts[i].x - d / 2, a, k, z, LAM))));
                pk = fmax(pk, wr_cabs(rf)); e = fmax(e, wr_cabs(wr_csub(u[i], rf)));
                lin = fmax(lin, wr_cabs(wr_csub(u[i], wr_cadd(u1[i], u2[i]))));
                inc = fmax(inc, fabs(wr_cabs2(u[i]) - wr_cabs2(u1[i]) - wr_cabs2(u2[i])));
            }
            wr_vec3 pc = wr_v3(0, 0, z), pd = wr_v3(LAM * z / (2 * d), 0, z);
            double Ic = wr_cabs2(wr_transport_field(&tr, 0, pc, NULL)), Id = wr_cabs2(wr_transport_field(&tr, 0, pd, NULL));
            double V = (Ic - Id) / (Ic + Id);
            printf("transport: double slit (a = 20 um, d = 100 um, z = 500 mm), two openings, %.1f um cells: peak |U| %.4f, phase step %.2f\n", 1.0 / (ref + 1), pk, dg.max_phase_step);
            printf("   amplitude error vs separable Fresnel quadrature %.2e (%.3f%% of peak; the kernel rule step^2/24 = %.1e of the incident amplitude), visibility %.5f, coherent vs incoherent sum differ by %.2f of the peak intensity\n",
                   e, 100 * e / pk, dg.max_phase_step * dg.max_phase_step / 24, V, inc / (pk * pk));
            CHECK(V > 0.9995); CHECK(inc > 0.5 * pk * pk); CHECK(lin < 1e-12);
                        CHECK(e < 1e-4 * pk);                                           /* both meshes sit on the floor set by the paraxial reference */
            if (ref) printf("   halving the cells changes the error by %.2e: the floor is the paraxial reference, not the quadrature\n", fabs(err_prev - e));
            err_prev = e;
            wr_transport_free(&tr); wr_scene_free(&s);
        }
    }

    /* ---- 4. Young's experiment with an extended incoherent source: one light per emitter, intensities added -- */
    {
        const double a = 6e-6, d = 100e-6, b = 200e-6, z0 = 0.5, z = 0.2, pitch = 50e-6;
        wr_cplx Iref[2] = {{0, 0}, {0, 0}};
        const int NE = 72; double xs[72], xr[2] = {0.0, LAM * z / (2 * d)};
        for (int i = 0; i < NE; i++) xs[i] = (i - (NE - 1) / 2.0) * pitch;
        double Isim[72][2], Iq[72][2];
        for (int i = 0; i < NE; i++) {
            wr_scene s; CHECK(wr_scene_init(&s));
            wr_mesh m1, m2; rect_mesh(&m1, -d / 2 - a / 2, -d / 2 + a / 2, -b / 2, b / 2, 0.0, 6, 200); rect_mesh(&m2, d / 2 - a / 2, d / 2 + a / 2, -b / 2, b / 2, 0.0, 6, 200);
            wr_scene_add_mesh(&s, "slit1", 0, &m1, err, sizeof err); wr_scene_add_mesh(&s, "slit2", 0, &m2, err, sizeof err);
            add_light(&s, wr_light_point("src", wr_v3(xs[i], 0, -z0), LAM, 1.0));
            wr_tsurface ts[2] = { wr_tsurface_make(0, wr_v3(-d / 2, 0, 0), 1e-3), wr_tsurface_make(1, wr_v3(d / 2, 0, 0), 1e-3) };
            wr_tparams par = wr_tparams_default(1.6e-6);
            wr_transport tr; CHECK(wr_transport_build(&s, 0, 0, ts, 2, &par, &tr, err, sizeof err));
            for (int r = 0; r < 2; r++) {
                Isim[i][r] = wr_cabs2(wr_transport_field(&tr, 0, wr_v3(xr[r], 0, z), NULL));
                wr_cplx U = wr_c(0, 0);                                      /* paraxial quadrature for this emitter */
                for (int sl = 0; sl < 2; sl++) {
                    double c = sl ? d / 2 : -d / 2; int n = 600; double h = a / n; wr_cplx acc = wr_c(0, 0);
                    for (int q = 0; q <= n; q++) {
                        double xp = c - a / 2 + q * h, w = (q == 0 || q == n) ? 1.0 : ((q & 1) ? 4.0 : 2.0);
                        acc = wr_cadd(acc, wr_cscale(wr_cexp_i(k * ((xs[i] - xp) * (xs[i] - xp) / (2 * z0) + (xr[r] - xp) * (xr[r] - xp) / (2 * z))), w));
                    }
                    U = wr_cadd(U, wr_cscale(acc, h / 3.0));
                }
                Iq[i][r] = wr_cabs2(U);
            }
            wr_transport_free(&tr); wr_scene_free(&s);
        }
        (void)Iref;
        int widths[6] = {2, 12, 26, 42, 52, 72}; double worst = 0.0;
        printf("transport: Young, source = N incoherent point lights 50 um apart (d = 100 um, lambda z0 = 0.25 mm^2/mm)\n   N  width mm  V(transport)  V(quadrature)  V(sinc)\n");
        for (int w = 0; w < 6; w++) {
            int n = widths[w], lo = (NE - n) / 2; double S[2] = {0, 0}, Q[2] = {0, 0};
            for (int i = lo; i < lo + n; i++) for (int r = 0; r < 2; r++) { S[r] += Isim[i][r]; Q[r] += Iq[i][r]; }
            double Vs = (S[0] - S[1]) / (S[0] + S[1]), Vq = (Q[0] - Q[1]) / (Q[0] + Q[1]);
            double wd = (n - 1) * pitch, x = wd * d / (LAM * z0), sinc = fabs(sin(WR_PI * x) / (WR_PI * x));
            printf("   %2d  %.2f      %.5f       %.5f       %.5f\n", n, wd * 1e3, Vs, Vq, sinc);
            worst = fmax(worst, fabs(Vs - Vq));
        }
        printf("   worst |V(transport) - V(quadrature)| = %.2e\n", worst);
        CHECK(worst < 1e-3);
    }

    /* ---- 5. Visibility: shadows of an absorber on a mirror, point light and plane wave; direct field --------- */
    {
        wr_scene s; CHECK(wr_scene_init(&s));
        int mm = mat(&s, wr_material_mirror("mirror")), ma = mat(&s, wr_material_absorber("black"));
        CHECK(wr_scene_add_plane(&s, "floor", mm, wr_v3(0, 0, 0), wr_v3(0, 0, 1), err, sizeof err) >= 0);
        wr_mesh sh; rect_mesh(&sh, 0.0, 1e-3, -1e-3, 1e-3, 40e-6, 1, 1);          /* absorbing sheet at z = 40 um, x > 0 */
        CHECK(wr_scene_add_mesh(&s, "shade", ma, &sh, err, sizeof err) >= 0);
        double al = 30.0 * WR_PI / 180.0;
        CHECK(add_light(&s, wr_light_plane_wave("pw", wr_v3(0, 0, 0), wr_v3(sin(al), 0, -cos(al)), LAM, 1.0)) >= 0);
        CHECK(add_light(&s, wr_light_point("lamp", wr_v3(-100e-6, 0, 200e-6), LAM, 1.0)) >= 0);
        CHECK(add_light(&s, wr_light_plane_wave("pw0", wr_v3(0, 0, 0), wr_v3(0, 0, -1), LAM, 1.0)) >= 0);
        double edge[3] = {40e-6 * tan(al), 25e-6, 0.0}; const double h = 1.5e-6;
        for (int L = 0; L < 3; L++) {
            wr_tsurface ts = wr_tsurface_make(0, wr_v3(0, 0, 0), 60e-6); wr_tparams par = wr_tparams_default(h);
            wr_transport tr; CHECK(wr_transport_build(&s, L, 0, &ts, 1, &par, &tr, err, sizeof err));
            wr_patchset ps; wr_patchset_init(&ps); wr_patch_sample_disk(&ps, wr_v3(0, 0, 0), wr_v3(0, 0, 1), 60e-6, h);
            size_t expect = 0, lit_wrong = 0;
            for (size_t i = 0; i < ps.n; i++) if (ps.p[i].pos.x < edge[L] - 2 * h) expect++;
            for (size_t i = 0; i < tr.g[0].n; i++) if (tr.g[0].src[i].pos.x > edge[L] + 2 * h) lit_wrong++;
            double frac = (double)tr.g[0].n / (double)ps.n;
            printf("transport: shadow on mirror (%s): lit %.1f%% of %zu patches, edge expected at x = %.1f um; patches lit beyond the edge %zu\n",
                   L == 0 ? "oblique plane wave" : (L == 1 ? "point light" : "normal plane wave"), 100 * frac, ps.n, edge[L] * 1e6, lit_wrong);
            CHECK(tr.g[0].n >= expect && lit_wrong == 0);
            double nbnd = 0; for (size_t i = 0; i < ps.n; i++) if (fabs(ps.p[i].pos.x - edge[L]) <= 2 * h) nbnd++;
            CHECK((double)tr.g[0].n <= expect + nbnd);                          /* only the boundary band is uncertain */
            wr_patchset_free(&ps); wr_transport_free(&tr);
        }
        int vis; wr_cplx u = wr_transport_direct(&s, 1, 0, wr_v3(-300e-6, 0, 10e-6), &vis);
        CHECK(vis == 1); CHECK(rel(u, wr_light_field(&s.lights[1], wr_v3(-300e-6, 0, 10e-6), 0)) < 1e-15);
        u = wr_transport_direct(&s, 1, 0, wr_v3(100e-6, 0, 10e-6), &vis);
        CHECK(vis == 0 && wr_cabs(u) == 0.0);
        wr_scene_free(&s);
    }

    /* ---- 6. Energy: R + T = 1 patch by patch, also in the glass and for total internal reflection -------- */
    {
        double worst = 0.0;
        for (int cfg = 0; cfg < 3; cfg++) {
            wr_scene s; CHECK(wr_scene_init(&s));
            int g = mat(&s, wr_material_constant("glass", 1.5, 0.0)), air = mat(&s, wr_material_constant("air", 1.0, 0.0));
            double nam = 1.0;
            if (cfg == 2) { CHECK(wr_scene_set_ambient(&s, g, err, sizeof err) == 0); nam = 1.5; }
            CHECK(wr_scene_add_plane(&s, "iface", cfg == 2 ? air : g, wr_v3(0, 0, 0), wr_v3(0, 0, 1), err, sizeof err) >= 0);
            double th = (cfg == 2 ? 45.0 : 35.0) * WR_PI / 180.0;
            add_light(&s, cfg == 1 ? wr_light_point("l", wr_v3(-3e-4, 0, 5e-4), LAM, 1.0) : wr_light_plane_wave("l", wr_v3(0, 0, 0), wr_v3(sin(th), 0, -cos(th)), LAM, 1.0));
            for (int pol = 0; pol < 2; pol++) {
                wr_tsurface ts = wr_tsurface_make(0, wr_v3(0, 0, 0), 1e-4); wr_tparams par = wr_tparams_default(2e-6); par.pol = pol ? WR_POL_P : WR_POL_S;
                wr_transport tr; CHECK(wr_transport_build(&s, 0, 0, &ts, 1, &par, &tr, err, sizeof err));
                double Pr = wr_transport_group_power(&tr.g[0], nam), Pt = tr.n > 1 ? wr_transport_group_power(&tr.g[1], cfg == 2 ? 1.0 : 1.5) : 0.0;
                double pin = tr.g[0].power_in, e = fabs(Pr + Pt - pin) / pin;
                printf("transport: energy, %s, %s: P_in %.4e, reflected %.4f, transmitted %.4f, (R+T-1) = %.1e, transmitted sources %zu\n",
                       cfg == 0 ? "plane wave 35 deg onto glass" : (cfg == 1 ? "point light onto glass" : "plane wave 45 deg inside glass onto air (TIR)"),
                       pol ? "p" : "s", pin, Pr / pin, Pt / pin, e, tr.n > 1 ? tr.g[1].n : 0);
                worst = fmax(worst, e);
                if (cfg == 2) CHECK(tr.g[1].n == 0 && fabs(Pr / pin - 1.0) < 1e-12);
                else CHECK(tr.g[1].n > 0);
                wr_transport_free(&tr);
            }
            wr_scene_free(&s);
        }
        CHECK(worst < 1e-12);
    }

    /* ---- 7. Bad input is rejected with a message ------------------------------------------------------------- */
    {
        wr_scene s; CHECK(wr_scene_init(&s));
        int g = mat(&s, wr_material_constant("glass", 1.5, 0.0));
        wr_scene_add_plane(&s, "p", g, wr_v3(0, 0, 0), wr_v3(0, 0, 1), err, sizeof err);
        add_light(&s, wr_light_plane_wave("l", wr_v3(0, 0, 0), wr_v3(0, 0, -1), LAM, 1.0));
        wr_transport tr; wr_tparams par = wr_tparams_default(1e-6); wr_tsurface ts = wr_tsurface_make(0, wr_v3(0, 0, 0), 1e-4);
        CHECK(!wr_transport_build(&s, 5, 0, &ts, 1, &par, &tr, err, sizeof err));
        CHECK(!wr_transport_build(&s, 0, 3, &ts, 1, &par, &tr, err, sizeof err));
        wr_tsurface bad = ts; bad.object = 7; CHECK(!wr_transport_build(&s, 0, 0, &bad, 1, &par, &tr, err, sizeof err));
        bad = ts; bad.radius = 0.0; CHECK(!wr_transport_build(&s, 0, 0, &bad, 1, &par, &tr, err, sizeof err)); CHECK(strstr(err, "radius"));
        wr_tparams p0 = par; p0.pitch = 0.0; CHECK(!wr_transport_build(&s, 0, 0, &ts, 1, &p0, &tr, err, sizeof err));
        wr_tparams p1 = par; p1.pitch = 1e-12; CHECK(!wr_transport_build(&s, 0, 0, &ts, 1, &p1, &tr, err, sizeof err)); CHECK(strstr(err, "sampling"));
        wr_scene_free(&s);
        CHECK(wr_scene_init(&s)); int lossy = mat(&s, wr_material_constant("lossy", 1.2, 0.1));
        CHECK(wr_scene_set_ambient(&s, lossy, err, sizeof err) == 0);
        wr_scene_add_plane(&s, "p", lossy, wr_v3(0, 0, 0), wr_v3(0, 0, 1), err, sizeof err);
        add_light(&s, wr_light_plane_wave("l", wr_v3(0, 0, 0), wr_v3(0, 0, -1), LAM, 1.0));
        CHECK(!wr_transport_build(&s, 0, 0, &ts, 1, &par, &tr, err, sizeof err)); CHECK(strstr(err, "lossless"));
        wr_scene_free(&s);
    }
    TEST_REPORT("transport");
}
