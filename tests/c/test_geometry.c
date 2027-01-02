/*
 * Tests of module geometry (src/geometry/), compiled with that module and
 * core, whose global variables geometry/geometry.c reads
 * (tests/test_modules.py, DEPENDENCIES).
 *
 * The functions that reserve a table or a scratch array on their first call:
 * each reservation fails in turn (tests/c/memory_for_tests.c), the function
 * returns CELLID_ERR_INTERNAL and the next call works. The Fourier transforms
 * return NULL instead, and the next call gives the same result as a call
 * with no failure. tests/test_modules.py
 * compiles and runs this program in a temporary folder; it prints one line
 * per check and exits with 1 if any fails.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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

/* A complex array of n values with no symmetry. */
static void fill_data(struct complex *data, int n)
{
    int k;

    for (k = 0; k < n; k++) {
        data[k].r = (double)((k * 7) % 5) - 1.5;
        data[k].i = (double)((k * 3) % 4) * 0.25;
    }
}

/* FFT_1d(): the table w of a new length, then every array of the
 * recursion, fail in turn. After w fails for another length, the length
 * kept before reserves w again instead of using it NULL (B55). */
static void test_fft_1d(void)
{
    struct complex data[16], expected[8];
    struct complex *out;
    int made, n, all_null = 1;

    fill_data(data, 16);
    fail_reservation(1);
    out = FFT_1d(data, 8, 1);
    check(out == NULL, "FFT_1d", "the table w fails: NULL");
    fail_reservation(0);
    out = FFT_1d(data, 8, 1);
    made = reservations_made();
    check(out != NULL && made == 16, "FFT_1d",
          "the next call works: w and the 15 arrays of the recursion");
    memcpy(expected, out, sizeof expected);
    free(out);

    fail_reservation(0);
    out = FFT_1d(data, 8, 1);
    made = reservations_made();
    free(out);
    for (n = 1; n <= made; n++) {
        fail_reservation(n);
        out = FFT_1d(data, 8, 1);
        if (out != NULL) {
            all_null = 0;
            free(out);
        }
    }
    check(all_null && made == 15, "FFT_1d", "each of the 15 arrays fails in turn: NULL");
    fail_reservation(0);
    out = FFT_1d(data, 8, 1);
    check(out != NULL && memcmp(out, expected, sizeof expected) == 0, "FFT_1d",
          "the next call gives the same transform");
    free(out);

    fail_reservation(1);
    out = FFT_1d(data, 16, 1);
    check(out == NULL, "FFT_1d", "the table w of length 16 fails: NULL");
    fail_reservation(0);
    out = FFT_1d(data, 8, 1);
    check(out != NULL && reservations_made() == 16 && memcmp(out, expected, sizeof expected) == 0,
          "FFT_1d", "length 8 again reserves w again and gives the same transform (B55)");
    free(out);
}

/* FFT_2d(): its output array and every array of the recursion fail in
 * turn (w is kept from the first call). */
static void test_fft_2d(void)
{
    struct complex data[16], expected[16];
    struct complex *out;
    int made, n, all_null = 1;

    fill_data(data, 16);
    fail_reservation(0);
    out = FFT_2d(data, 4, 1);
    check(out != NULL, "FFT_2d", "with no failure, a transform");
    memcpy(expected, out, sizeof expected);
    free(out);
    fail_reservation(0);
    out = FFT_2d(data, 4, 1);
    made = reservations_made();
    free(out);
    for (n = 1; n <= made; n++) {
        fail_reservation(n);
        out = FFT_2d(data, 4, 1);
        if (out != NULL) {
            all_null = 0;
            free(out);
        }
    }
    check(all_null && made == 1 + 8 * 7, "FFT_2d",
          "the output and each of the 56 arrays of the recursion fail in turn: NULL");
    fail_reservation(0);
    out = FFT_2d(data, 4, 1);
    check(out != NULL && memcmp(out, expected, sizeof expected) == 0, "FFT_2d",
          "the next call gives the same transform");
    free(out);
}

/* FFT_of_r_vs_theta(): the radii and then every reservation of FFT_1d()
 * fail in turn: CELLID_ERR_INTERNAL and no transform. A contour of one
 * point has no transform, and that is not an error. */
static void test_fft_of_r_vs_theta(void)
{
    struct point boundary[16], interior[9];
    struct complex expected[128];
    struct complex *out;
    struct point *p;
    int n_boundary, n_interior, made, n, all_failed = 1;
    cellid_status status;

    n_boundary = square(boundary, interior, &n_interior);
    p = link_points(boundary, n_boundary);
    fail_reservation(0);
    FFT_of_r_vs_theta(p, &out);
    free(out);
    fail_reservation(0);
    status = FFT_of_r_vs_theta(p, &out);
    made = reservations_made();
    check(status == CELLID_OK && out != NULL, "FFT_of_r_vs_theta", "with no failure, a transform");
    memcpy(expected, out, sizeof expected);
    free(out);
    for (n = 1; n <= made; n++) {
        fail_reservation(n);
        status = FFT_of_r_vs_theta(p, &out);
        if (status != CELLID_ERR_INTERNAL || out != NULL) {
            all_failed = 0;
            free(out);
        }
    }
    check(all_failed && made == 1 + 255, "FFT_of_r_vs_theta",
          "the radii and each of the 255 arrays of the transform fail in turn: "
          "CELLID_ERR_INTERNAL, no transform");
    fail_reservation(0);
    status = FFT_of_r_vs_theta(p, &out);
    check(status == CELLID_OK && out != NULL && memcmp(out, expected, sizeof expected) == 0,
          "FFT_of_r_vs_theta", "the next call gives the same transform");
    free(out);

    boundary[0].next = NULL; /* one point */
    status = FFT_of_r_vs_theta(p, &out);
    check(status == CELLID_OK && out == NULL, "FFT_of_r_vs_theta",
          "a contour of one point: CELLID_OK and no transform");
    boundary[0].next = &boundary[1];
}

/* FFT_ratio(): a lack of memory is an error, not a ratio of -1 that
 * find_cells() would read as a cell to remove (B54). */
static void test_fft_ratio(void)
{
    struct point boundary[16], interior[9];
    struct point *p;
    int n_boundary, n_interior, made, n, all_failed = 1;
    double expected, ratio;
    cellid_status status;

    n_boundary = square(boundary, interior, &n_interior);
    p = link_points(boundary, n_boundary);
    fail_reservation(0);
    status = FFT_ratio(p, &expected);
    made = reservations_made();
    check(status == CELLID_OK && expected > 0.0, "FFT_ratio", "with no failure, a ratio above 0");
    for (n = 1; n <= made; n++) {
        ratio = 7.0;
        fail_reservation(n);
        status = FFT_ratio(p, &ratio);
        if (status != CELLID_ERR_INTERNAL || ratio != 7.0) {
            all_failed = 0;
        }
    }
    check(all_failed, "FFT_ratio",
          "each reservation fails in turn: CELLID_ERR_INTERNAL, the ratio not written (B54)");
    fail_reservation(0);
    status = FFT_ratio(p, &ratio);
    check(status == CELLID_OK && ratio == expected, "FFT_ratio",
          "the next call gives the same ratio");
    status = FFT_ratio(NULL, &ratio);
    check(status == CELLID_OK && ratio == -1.0, "FFT_ratio", "no contour: CELLID_OK and -1 (C15)");
}

/* point_malloc(): the point fails, and the next call works. */
static void test_point_malloc(void)
{
    struct point *p;

    fail_reservation(1);
    p = point_malloc();
    check(p == NULL, "point_malloc", "the point fails: NULL");
    fail_reservation(0);
    p = point_malloc();
    check(p != NULL, "point_malloc", "the next call gives a point");
    point_free(p);
}

/* boundary_from_r_vs_theta(): each of its 129 points fails in turn (the
 * last one is made and freed); the points made are freed and the next call
 * gives the same contour. */
static void test_boundary_from_r_vs_theta(void)
{
    struct point boundary[16], interior[9];
    struct point expected[128];
    struct point *p, *q;
    int n_boundary, n_interior, made, n, k, all_null = 1, same = 1;

    n_boundary = square(boundary, interior, &n_interior);
    r_vs_theta_from_boundary(link_points(boundary, n_boundary));
    fail_reservation(0);
    p = boundary_from_r_vs_theta();
    made = reservations_made();
    for (k = 0, q = p; q != NULL && k < 128; q = q->next, k++) {
        expected[k] = *q;
    }
    check(p != NULL && k == 128 && made == 129, "boundary_from_r_vs_theta",
          "with no failure, 128 points (129 reservations)");
    point_list_free(p);
    for (n = 1; n <= made; n++) {
        fail_reservation(n);
        p = boundary_from_r_vs_theta();
        if (p != NULL) {
            all_null = 0;
            point_list_free(p);
        }
    }
    check(all_null, "boundary_from_r_vs_theta", "each point fails in turn: NULL");
    fail_reservation(0);
    p = boundary_from_r_vs_theta();
    for (k = 0, q = p; q != NULL && k < 128; q = q->next, k++) {
        if (q->i != expected[k].i || q->j != expected[k].j) {
            same = 0;
        }
    }
    check(p != NULL && k == 128 && same, "boundary_from_r_vs_theta",
          "the next call gives the same contour");
    point_list_free(p);
}

int main(void)
{
    test_update_overlap_value();
    test_r_vs_theta_from_boundary();
    test_calculate_volume();
    test_fft_1d();
    test_fft_2d();
    test_fft_of_r_vs_theta();
    test_fft_ratio();
    test_point_malloc();
    test_boundary_from_r_vs_theta();
    printf("\n%d failure(s)\n", failures);
    return failures == 0 ? 0 : 1;
}
