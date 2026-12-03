/* Validation: elliptical-cone envelopes (Phase 5g-1; include/wr_cone.h; constants of the published version).
 *
 * Reference: Steinberg & Pharr 2026 (arXiv:2508.17386), Section 5.1, Eq. 12 (free-space propagation), the frustum depth rule
 * delta = 2 a and the ballistic schedule. Properties marked DERIVED are not from the paper: they follow from Eq. 12 and are
 * tested here so later modules can rely on them.
 *  1. construction: orthonormal right-handed frame, rejected input
 *  2. Eq. 12: position, semi-axes, unchanged d and angles; composition (z1 then z2 = z1 + z2); z < 0 rejected
 *  3. boundary: points on the cross-section ellipse are on the boundary of the cone, for random cones and depths
 *  4. DERIVED invariants: tan_a tan_b unchanged; area pi A B quadratic in z with leading coefficient pi tan_a tan_b
 *  5. DERIVED convexity: the midpoint of any two contained points is contained (random pairs)
 *  6. frustum rule delta = 2a, ballistic schedule
 */
#define _XOPEN_SOURCE 700
#include <stdio.h>
#include <math.h>
#include "wr_test.h"
#include "wr_cone.h"

static unsigned long long rs = 88172645463325252ULL;
static double rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (double)(rs >> 11) / 9007199254740992.0; }
static double rr(double lo, double hi) { return lo + (hi - lo) * rnd(); }

static wr_cone rand_cone(void)
{
    wr_cone c; char e[100];
    wr_vec3 d = wr_v3(rr(-1, 1), rr(-1, 1), rr(-1, 1)), h = wr_v3(rr(-1, 1), rr(-1, 1), rr(-1, 1));
    if (wr_v3_len2(d) < 1e-3) d = wr_v3(0, 0, 1);
    if (!wr_cone_make(&c, wr_v3(rr(-1, 1), rr(-1, 1), rr(-1, 1)), d, h, rr(0.1, 2.0), rr(0.1, 2.0), rr(0.0, 0.5), rr(0.0, 0.5), e, sizeof e))
        c = (wr_cone){0};
    return c;
}

int main(void)
{
    char err[200];

    /* ===== 1. construction ===== */
    {
        wr_cone c;
        CHECK(wr_cone_make(&c, wr_v3(1, 2, 3), wr_v3(0, 0, 5), wr_v3(1, 0, 7), 2.0, 1.0, 0.1, 0.05, err, sizeof err));
        CHECK_NEAR(wr_v3_len(c.d), 1.0, 1e-15); CHECK_NEAR(wr_v3_len(c.ua), 1.0, 1e-15); CHECK_NEAR(wr_v3_len(c.ub), 1.0, 1e-15);
        CHECK_NEAR(wr_v3_dot(c.d, c.ua), 0.0, 1e-15); CHECK_NEAR(wr_v3_dot(c.d, c.ub), 0.0, 1e-15); CHECK_NEAR(wr_v3_dot(c.ua, c.ub), 0.0, 1e-15);
        wr_vec3 x = wr_v3_cross(c.ua, c.ub);
        CHECK_NEAR(x.x, c.d.x, 1e-15); CHECK_NEAR(x.y, c.d.y, 1e-15); CHECK_NEAR(x.z, c.d.z, 1e-15);
        CHECK_NEAR(c.ua.x, 1.0, 1e-15);                       /* major hint (1,0,7) minus its component along d = (1,0,0) */
        CHECK(wr_cone_make(&c, wr_v3(0, 0, 0), wr_v3(0, 0, 1), wr_v3(0, 0, 1), 1, 1, 0, 0, err, sizeof err));   /* hint parallel to d */
        CHECK_NEAR(wr_v3_dot(c.d, c.ua), 0.0, 1e-15); CHECK_NEAR(wr_v3_len(c.ua), 1.0, 1e-15);
        CHECK(!wr_cone_make(&c, wr_v3(0, 0, 0), wr_v3(0, 0, 0), wr_v3(1, 0, 0), 1, 1, 0, 0, err, sizeof err));
        CHECK(!wr_cone_make(&c, wr_v3(0, 0, 0), wr_v3(0, 0, 1), wr_v3(1, 0, 0), -1, 1, 0, 0, err, sizeof err));
        CHECK(!wr_cone_make(&c, wr_v3(0, 0, 0), wr_v3(0, 0, 1), wr_v3(1, 0, 0), 1, 1, 0, -0.1, err, sizeof err));
        CHECK(!wr_cone_make(&c, wr_v3(NAN, 0, 0), wr_v3(0, 0, 1), wr_v3(1, 0, 0), 1, 1, 0, 0, err, sizeof err));
    }

    /* ===== 2. Eq. 12 ===== */
    {
        wr_cone c, p, q, r;
        CHECK(wr_cone_make(&c, wr_v3(1, 2, 3), wr_v3(0, 0, 1), wr_v3(1, 0, 0), 2.0, 1.0, 0.1, 0.05, err, sizeof err));
        CHECK(wr_cone_propagate(&c, 10.0, &p));
        CHECK_NEAR(p.x0.x, 1.0, 1e-15); CHECK_NEAR(p.x0.y, 2.0, 1e-15); CHECK_NEAR(p.x0.z, 13.0, 1e-15);
        CHECK_NEAR(p.a, 2.0 + 10.0 * 0.1, 1e-15); CHECK_NEAR(p.b, 1.0 + 10.0 * 0.05, 1e-15);
        CHECK(p.d.z == c.d.z && p.tan_a == c.tan_a && p.tan_b == c.tan_b && p.ua.x == c.ua.x);
        CHECK(wr_cone_propagate(&c, 0.0, &q)); CHECK(q.a == c.a && q.b == c.b && q.x0.z == c.x0.z);
        double worst = 0;
        for (int i = 0; i < 1000; i++) {
            wr_cone s = rand_cone(); double z1 = rr(0, 5), z2 = rr(0, 5);
            wr_cone t, u, v;
            wr_cone_propagate(&s, z1, &t); wr_cone_propagate(&t, z2, &u); wr_cone_propagate(&s, z1 + z2, &v);
            worst = fmax(worst, fmax(fabs(u.a - v.a), fmax(fabs(u.b - v.b), wr_v3_len(wr_v3_sub(u.x0, v.x0)))));
        }
        printf("cone: Eq. 12 semigroup (z1 then z2 vs z1 + z2) on 1000 random cones: worst difference %.1e\n", worst);
        CHECK(worst < 1e-14);
        r = c;
        CHECK(!wr_cone_propagate(&c, -1e-9, &r) && r.a == c.a);
        CHECK(!wr_cone_propagate(&c, NAN, &r));
    }

    /* ===== 3. boundary of the cone ===== */
    {
        int bad = 0, n = 0;
        for (int i = 0; i < 20000; i++) {
            wr_cone c = rand_cone(); double z = rr(0, 4), th = rr(0, 2 * M_PI);
            double A, B; wr_cone_semi_axes(&c, z, &A, &B);
            wr_vec3 base = wr_v3_madd(c.x0, c.d, z);
            for (int k = 0; k < 2; k++) {
                double s = k == 0 ? 0.999999 : 1.000001;
                wr_vec3 p = wr_v3_madd(wr_v3_madd(base, c.ua, s * A * cos(th)), c.ub, s * B * sin(th));
                if (wr_cone_contains(&c, p) != (k == 0)) bad++;
                n++;
            }
        }
        printf("cone: %d points just inside / just outside the cross-section ellipse (random cones, depths, angles): %d misclassified\n", n, bad);
        CHECK(bad == 0);
        wr_cone c; CHECK(wr_cone_make(&c, wr_v3(0, 0, 0), wr_v3(0, 0, 1), wr_v3(1, 0, 0), 1.0, 1.0, 0.5, 0.5, err, sizeof err));
        CHECK(wr_cone_contains(&c, wr_v3(0, 0, 0)) && wr_cone_contains(&c, wr_v3(1.0, 0, 0)) && !wr_cone_contains(&c, wr_v3(1.0001, 0, 0)));
        CHECK(wr_cone_contains(&c, wr_v3(0, 2.0, 2.0)) && !wr_cone_contains(&c, wr_v3(0, 2.0001, 2.0)));     /* circle: radius 1 + 0.5 z */
        CHECK(!wr_cone_contains(&c, wr_v3(0, 0, -1e-9)));                                                  /* behind the origin */
    }

    /* ===== 4. invariants ===== */
    {
        double w1 = 0, w2 = 0;
        for (int i = 0; i < 1000; i++) {
            wr_cone c = rand_cone(), p; double z = rr(0, 5), h = rr(0.01, 1.0);
            wr_cone_propagate(&c, z, &p);
            w1 = fmax(w1, fabs(wr_cone_solid_angle_param(&p) - wr_cone_solid_angle_param(&c)));
            double second = wr_cone_cross_area(&c, z + h) - 2.0 * wr_cone_cross_area(&c, z) + wr_cone_cross_area(&c, z - h);
            double want = 2.0 * M_PI * c.tan_a * c.tan_b * h * h;
            w2 = fmax(w2, fabs(second - want) / (1.0 + want));
        }
        printf("cone: tan_a tan_b unchanged by propagation: worst change %.1e; area second difference vs 2 pi tan_a tan_b h^2: worst %.1e\n", w1, w2);
        CHECK(w1 == 0.0 && w2 < 1e-9);
    }

    /* ===== 5. convexity (DERIVED) ===== */
    {
        int found = 0, bad = 0;
        for (int i = 0; i < 400; i++) {
            wr_cone c = rand_cone();
            for (int j = 0; j < 100; j++) {
                wr_vec3 p[2]; int ok = 1;
                for (int k = 0; k < 2 && ok; k++) {
                    double z = rr(0, 3), A, B; wr_cone_semi_axes(&c, z, &A, &B);
                    double r = sqrt(rnd()), th = rr(0, 2 * M_PI);
                    p[k] = wr_v3_madd(wr_v3_madd(wr_v3_madd(c.x0, c.d, z), c.ua, r * A * cos(th)), c.ub, r * B * sin(th));
                    if (!wr_cone_contains(&c, p[k])) ok = 0;
                }
                if (!ok) continue;
                found++;
                wr_vec3 m = wr_v3_madd(p[0], wr_v3_sub(p[1], p[0]), 0.5);
                if (!wr_cone_contains(&c, m)) bad++;
            }
        }
        printf("cone: convexity (DERIVED), midpoint of %d random contained pairs: %d outside\n", found, bad);
        CHECK(found > 30000 && bad == 0);
    }

    /* ===== 6. frustum rule and ballistic schedule ===== */
    {
        wr_cone c; CHECK(wr_cone_make(&c, wr_v3(0, 0, 0), wr_v3(0, 0, 1), wr_v3(1, 0, 0), 3.0, 1.0, 0.1, 0.1, err, sizeof err));
        CHECK_NEAR(wr_cone_frustum_delta(&c), 6.0, 1e-15);
        CHECK(!wr_cone_in_frustum(&c, wr_v3(0, 0, 4.999999), 5.0));
        CHECK(wr_cone_in_frustum(&c, wr_v3(0, 0, 5.0), 5.0));
        CHECK(wr_cone_in_frustum(&c, wr_v3(0, 0, 10.999999), 5.0));
        CHECK(!wr_cone_in_frustum(&c, wr_v3(0, 0, 11.0), 5.0));
        CHECK(!wr_cone_in_frustum(&c, wr_v3(10.0, 0, 6.0), 5.0));                  /* right depth, outside the ellipse */
        double B = WR_BALLISTIC_B0; int steps = 0;
        while (B < WR_BALLISTIC_BMAX) { B = wr_ballistic_next(B); steps++; }
        printf("cone: ballistic schedule 2 lambda, x4 each time, capped at %.0f wavelengths after %d steps\n", B, steps);
        CHECK(B == WR_BALLISTIC_BMAX && steps == 8 && wr_ballistic_next(WR_BALLISTIC_BMAX) == WR_BALLISTIC_BMAX);
    }

    TEST_REPORT("cone");
}
