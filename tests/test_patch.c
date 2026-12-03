#include "wr_test.h"
#include "wr_patch.h"
#include "wr_optics.h"

static double lin(wr_vec3 p) { return p.x + 2.0 * p.y + 3.0 * p.z; }

int main(void)
{
    /* 1. Triangle: patch count, total area, normals, positions inside, exact for linear integrands. */
    {
        wr_triangle t = wr_triangle_make(wr_v3(0, 0, 0), wr_v3(3e-3, 0, 1e-3), wr_v3(0.5e-3, 2e-3, -0.5e-3));
        double A = wr_triangle_area(&t); wr_vec3 n = wr_triangle_normal(&t);
        wr_vec3 c = wr_v3_scale(wr_v3_add(wr_v3_add(t.v0, t.v1), t.v2), 1.0 / 3.0);
        for (double h = 1e-3; h > 5e-5; h /= 2.5) {
            wr_patchset s; wr_patchset_init(&s);
            CHECK(wr_patch_sample_triangle(&s, &t, h));
            CHECK_NEAR(wr_patchset_area(&s) / A, 1.0, 1e-14);
            double integ = 0.0, worst_n = 0.0, worst_plane = 0.0;
            for (size_t i = 0; i < s.n; i++) {
                integ += lin(s.p[i].pos) * s.p[i].area;
                worst_n = fmax(worst_n, wr_v3_len(wr_v3_sub(s.p[i].n, n)));
                worst_plane = fmax(worst_plane, fabs(wr_v3_dot(wr_v3_sub(s.p[i].pos, t.v0), n)));
            }
            CHECK_NEAR(integ, lin(c) * A, 1e-14 * fabs(lin(c) * A));
            CHECK(worst_n == 0.0); CHECK(worst_plane < 1e-18);
            wr_patchset_free(&s);
        }
        wr_patchset s; wr_patchset_init(&s);
        CHECK(wr_patch_sample_triangle(&s, &t, 1.0)); CHECK(s.n == 1);      /* coarse h: one patch */
        wr_patchset_free(&s); wr_patchset_init(&s);
        CHECK(wr_patch_sample_triangle(&s, &t, 3.2e-3 / 7.0 * 0.999)); CHECK(s.n == 64);  /* m = 8 */
        wr_patchset_free(&s);
        CHECK(!wr_patch_sample_triangle(&s, &t, 0.0));
        wr_triangle d = wr_triangle_make(wr_v3(0, 0, 0), wr_v3(1, 0, 0), wr_v3(2, 0, 0));   /* degenerate */
        wr_patchset_init(&s); CHECK(wr_patch_sample_triangle(&s, &d, 0.1)); CHECK(s.n == 0); wr_patchset_free(&s);
    }
    /* 2. Closed mesh: area equals the mesh area, normals point outward. */
    {
        wr_mesh box; CHECK(wr_mesh_make_box(wr_v3(-1e-3, -2e-3, -0.5e-3), wr_v3(1e-3, 2e-3, 0.5e-3), &box));
        wr_patchset s; wr_patchset_init(&s);
        CHECK(wr_patch_sample_mesh(&s, &box, 1e-4));
        CHECK_NEAR(wr_patchset_area(&s) / wr_mesh_area(&box), 1.0, 1e-13);
        int outward = 1;
        for (size_t i = 0; i < s.n; i++) if (wr_v3_dot(s.p[i].n, s.p[i].pos) <= 0.0) outward = 0;
        CHECK(outward);
        printf("patch: box mesh %zu patches, area ratio %.15f\n", s.n, wr_patchset_area(&s) / wr_mesh_area(&box));
        wr_patchset_free(&s); wr_mesh_free(&box);
    }
    /* 3. Disk: exact area, pitch bound, second-order convergence of a quadrature (Int x^2 dA = pi R^4 / 4). */
    {
        const double R = 1e-3; double prev = 0.0;
        for (int i = 0; i < 4; i++) {
            double h = 1e-4 / (double)(1 << i);
            wr_patchset s; wr_patchset_init(&s);
            CHECK(wr_patch_sample_disk(&s, wr_v3(0.1, 0.2, 0.3), wr_v3(0, 0, 2), R, h));
            CHECK_NEAR(wr_patchset_area(&s) / (WR_PI * R * R), 1.0, 1e-13);
            double q = 0.0, ex = WR_PI * R * R * R * R / 4.0, maxpitch = 0.0;
            for (size_t j = 0; j < s.n; j++) {
                wr_vec3 d = wr_v3_sub(s.p[j].pos, wr_v3(0.1, 0.2, 0.3));
                q += d.x * d.x * s.p[j].area;
                CHECK_NEAR(d.z, 0.0, 1e-17);
                maxpitch = fmax(maxpitch, sqrt(s.p[j].area));
            }
            double err = fabs(q - ex) / ex;
            CHECK(maxpitch <= h * 1.0000001);
            printf("patch: disk h = %.3g m: %zu patches, quadrature error %.2e%s\n", h, s.n, err,
                   prev > 0.0 ? "" : " (first)");
            if (prev > 0.0) CHECK(prev / err > 3.0 && prev / err < 5.5);
            prev = err;
            wr_patchset_free(&s);
        }
    }
    TEST_REPORT("patch");
}
