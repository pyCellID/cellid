/*
 * Tests of module corrections (src/corrections/), compiled with that module
 * and geometry, which it uses (tests/test_modules.py).
 *
 * For now they cover what happens when a reservation fails (errors and memory,
 * after 1.6.0): align_image() returns CELLID_ERR_INTERNAL and leaves the image
 * as it came, and flatten_image() returns NULL; with no failure they work as
 * before. The program prints one line per check and exits with 1 if any fails.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "corrections/corrections.h"
#include "memory_for_tests.h"

#define W 128
#define H 128

static int failures = 0;

static void check(int condition, const char *test, const char *what)
{
    printf("%s  %s: %s\n", condition ? "ok  " : "FAIL", test, what);
    if (!condition) {
        failures++;
    }
}

/* A bright spot at (cx, cy) on a dark background. */
static void spot(float *f, double cx, double cy)
{
    for (int j = 0; j < H; j++) {
        for (int i = 0; i < W; i++) {
            double r2 = (i - cx) * (i - cx) + (j - cy) * (j - cy);
            f[j * W + i] = (float)(100.0 + 1000.0 * exp(-r2 / 50.0));
        }
    }
}

/* The reference image is kept on the first call (flag 0); a later call
 * (flag 1) shifts an image to match it. Each reservation fails in turn. */
static void test_align_image(void)
{
    static float reference[W * H], shifted[W * H], copy[W * H];
    cellid_status status;

    spot(reference, 64, 64);
    spot(shifted, 67, 66); /* the spot moved by (3, 2) */

    /* Reservation 1: the copy of the reference. */
    fail_reservation(1);
    status = align_image(reference, W, H, 0);
    check(status == CELLID_ERR_INTERNAL, "align_image",
          "the reference cannot be kept: CELLID_ERR_INTERNAL");
    fail_reservation(0);
    memcpy(copy, shifted, sizeof copy);
    status = align_image(copy, W, H, 1);
    check(status == CELLID_OK && memcmp(copy, shifted, sizeof copy) == 0, "align_image",
          "the next call keeps that image as the reference, unchanged");

    /* Reservation 1 of a call that shifts: its working copy. */
    align_image(reference, W, H, 0);
    memcpy(copy, shifted, sizeof copy);
    fail_reservation(1);
    status = align_image(copy, W, H, 1);
    check(status == CELLID_ERR_INTERNAL && memcmp(copy, shifted, sizeof copy) == 0, "align_image",
          "the working copy fails: CELLID_ERR_INTERNAL and the image unchanged");
    fail_reservation(0);
    status = align_image(copy, W, H, 1);
    check(status == CELLID_OK && fabsf(copy[64 * W + 64] - reference[64 * W + 64]) < 1e-3f,
          "align_image", "with no failure, the spot is moved back onto the reference");
}

/* flatten_image() reserves only when it returns a correction array. */
static void test_flatten_image(void)
{
    static float b[W * H];
    float *cors;

    spot(b, 64, 64);
    fail_reservation(1);
    cors = flatten_image(b, W, H, return_correction_array, x_and_y, linear);
    check(cors == NULL, "flatten_image", "the correction array fails: NULL");
    fail_reservation(0);
    cors = flatten_image(b, W, H, return_correction_array, x_and_y, linear);
    check(cors != NULL && cors != b, "flatten_image", "with no failure, a new correction array");
    free(cors);
}

int main(void)
{
    test_align_image();
    test_flatten_image();
    printf("\n%d failure(s)\n", failures);
    return failures == 0 ? 0 : 1;
}
