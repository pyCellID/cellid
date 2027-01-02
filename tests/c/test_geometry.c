/*
 * Tests of module geometry (src/geometry/), compiled with that module and
 * core, whose global variables geometry/geometry.c reads
 * (tests/test_modules.py, DEPENDENCIES).
 *
 * The functions that reserve a table or a scratch array on their first call:
 * each reservation fails in turn (tests/c/memory_for_tests.c), the function
 * returns CELLID_ERR_INTERNAL and the next call works. tests/test_modules.py
 * compiles and runs this program in a temporary folder; it prints one line
 * per check and exits with 1 if any fails.
 */

#include <stdio.h>
#include <stdlib.h>

#include "cellid.h"
#include "geometry/geometry.h"
#include "memory_for_tests.h"

#define W 8
#define H 8

static int failures = 0;

static void check(int condition, const char *test, const char *what)
{
    printf("%s  %s: %s\n", condition ? "ok  " : "FAIL", test, what);
    if (!condition) {
        failures++;
    }
}

/* Links the n points of p into a list and returns its first point. */
static struct point *link_points(struct point *p, int n)
{
    int k;

    for (k = 0; k < n; k++) {
        p[k].prev = (k > 0) ? &p[k - 1] : NULL;
        p[k].next = (k < n - 1) ? &p[k + 1] : NULL;
    }
    return p;
}

/* A square of 5 x 5 pixels with its corner at (1, 1): the ring of 16
 * pixels is the contour, the 9 inside are the interior. */
static int square(struct point *boundary, struct point *interior, int *n_interior)
{
    int n_boundary = 0;
    int i, j;

    *n_interior = 0;
    for (j = 1; j <= 5; j++) {
        for (i = 1; i <= 5; i++) {
            if (i == 1 || i == 5 || j == 1 || j == 5) {
                boundary[n_boundary].i = i;
                boundary[n_boundary].j = j;
                n_boundary++;
            } else {
                interior[*n_interior].i = i;
                interior[*n_interior].j = j;
                (*n_interior)++;
            }
        }
    }
    return n_boundary;
}

/* The map is reserved on the first call, which load_global_arrays() makes
 * (the test of that call is in tests/c/test_core.c). */
static void test_update_overlap_value(void)
{
    struct overlap_map map = {NULL, 0, W, H, W * H};
    cellid_status status;

    fail_reservation(1);
    status = update_overlap_value(&map);
    check(status == CELLID_ERR_INTERNAL && map.over == NULL, "update_overlap_value",
          "the map fails: CELLID_ERR_INTERNAL and the map NULL");
    fail_reservation(0);
    status = update_overlap_value(&map);
    check(status == CELLID_OK && map.over != NULL && map.overlap_value == 2, "update_overlap_value",
          "the next call reserves it and marks with 2");
    status = update_overlap_value(&map);
    check(status == CELLID_OK && reservations_made() == 1 && map.overlap_value == 3,
          "update_overlap_value", "a later call reserves nothing and marks with 3");
    free(map.over);
}

/* The tables of sines and cosines, reserved by the first call of
 * r_vs_theta_from_boundary() (two reservations). */
static void test_r_vs_theta_from_boundary(void)
{
    struct point boundary[16], interior[9];
    struct point *p;
    int n_boundary, n_interior, n;
    cellid_status status;

    n_boundary = square(boundary, interior, &n_interior);
    p = link_points(boundary, n_boundary);
    for (n = 1; n <= 2; n++) {
        fail_reservation(n);
        status = r_vs_theta_from_boundary(p);
        check(status == CELLID_ERR_INTERNAL, "r_vs_theta_from_boundary",
              n == 1 ? "the sines fail: CELLID_ERR_INTERNAL"
                     : "the cosines fail: CELLID_ERR_INTERNAL");
    }
    fail_reservation(0);
    status = r_vs_theta_from_boundary(p);
    check(status == CELLID_OK && reservations_made() == 2, "r_vs_theta_from_boundary",
          "the next call reserves both tables");
}

/* calculate_volume() reserves the table of integrate_gaussian_from_0_to_x()
 * and its scratch array on the first call, and two arrays of heights on
 * every call. */
static void test_calculate_volume(void)
{
    struct images images = {W, H, W * H, NULL, NULL, NULL, NULL, NULL};
    struct point boundary[16], interior[9];
    struct point *pb, *pi;
    int n_boundary, n_interior, n;
    float v[8];
    const float untouched = -7.0f;
    cellid_status status;
    const char *what[] = {"", "the table fails", "the scratch array fails", "the heights fail",
                          "the old heights fail"};

    n_boundary = square(boundary, interior, &n_interior);
    pb = link_points(boundary, n_boundary);
    pi = link_points(interior, n_interior);

    /* Reservations 1 and 2 of the first call (3 and 4 on a call that
     * already has them are 1 and 2). */
    for (n = 1; n <= 4; n++) {
        for (int k = 0; k < 8; k++) {
            v[k] = untouched;
        }
        fail_reservation(n <= 2 ? n : n - 2);
        status = calculate_volume(&images, pi, pb, &v[0], &v[1], &v[2], &v[3], &v[4], &v[5], &v[6],
                                  &v[7]);
        check(status == CELLID_ERR_INTERNAL && v[0] == untouched && v[1] == untouched,
              "calculate_volume", what[n]);
    }
    fail_reservation(0);
    status =
        calculate_volume(&images, pi, pb, &v[0], &v[1], &v[2], &v[3], &v[4], &v[5], &v[6], &v[7]);
    check(status == CELLID_OK && reservations_made() == 2 && v[0] > 0.0f && v[1] > 0.0f,
          "calculate_volume", "the next call reserves only the heights and returns volumes");
}

int main(void)
{
    test_update_overlap_value();
    test_r_vs_theta_from_boundary();
    test_calculate_volume();
    printf("\n%d failure(s)\n", failures);
    return failures == 0 ? 0 : 1;
}
