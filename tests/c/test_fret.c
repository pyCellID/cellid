/*
 * Tests of module fret (src/fret/), compiled with that module and regions
 * (tests/test_modules.py, DEPENDENCIES).
 *
 * fret takes its points from the pool of geometry (point_malloc(),
 * point_free()). This program defines both with malloc() and free(), as
 * geometry does today, so fret links without geometry: a link seam
 * (Feathers 2004). The tests pin down what the code does today
 * (characterization tests); calculate_split_offset() is not tested yet. The
 * program prints one line per check and exits with 1 if any fails.

 */

#include <stdio.h>
#include <stdlib.h>

#include "fret/fret.h"
#include "memory_for_tests.h"

struct point *point_malloc(void)
{
    return malloc(sizeof(struct point));
}

void point_free(struct point *p)
{
    free(p);
}

static int failures = 0;

static void check(int condition, const char *test, const char *what)
{
    printf("%s  %s: %s\n", condition ? "ok  " : "FAIL", test, what);
    if (!condition) {
        failures++;
    }
}

/* A split image of 40x300 pixels: two halves at 100 and a dark band at 10
 * from row 140 to row 159. */
static void test_find_split_regions(void)
{
    int xmax = 40, ymax = 300;
    float *fl = malloc(xmax * ymax * sizeof(float));
    for (int j = 0; j < ymax; j++) {
        for (int i = 0; i < xmax; i++) {
            fl[j * xmax + i] = (j >= 140 && j < 160) ? 10.0f : 100.0f;
        }
    }
    int *split = NULL;
    cellid_status status = find_split_regions(fl, xmax, ymax, &split);
    check(status == CELLID_OK && split != NULL, "find_split_regions", "CELLID_OK and an array");

    int upper = 1, band = 1, lower = 1;
    for (int i = 0; i < xmax; i++) {
        for (int j = 0; j < ymax; j++) {
            int label = split[j * xmax + i];
            if (j < 140) {
                upper = upper && label == 2;
            } else if (j < 160) {
                band = band && label == 0;
            } else {
                lower = lower && label == 1;
            }
        }
    }
    check(upper, "find_split_regions", "rows 0 to 139 are the upper half (2)");
    check(band, "find_split_regions", "the dark band is between the halves (0)");
    check(lower, "find_split_regions", "rows 160 to 299 are the lower half (1)");
    free(split);
    free(fl);
}

/* With fewer than 200 rows there is no room for the band the function looks
 * for around the middle: it wrote outside its array (B34); now it refuses
 * the image. 200 rows is the smallest it handles. */
static void test_find_split_regions_small_image(void)
{
    int xmax = 50;
    float *fl = calloc(xmax * 200, sizeof(float));
    for (int i = 0; i < xmax * 200; i++) {
        fl[i] = 100.0f;
    }
    int *split = NULL;
    cellid_status status = find_split_regions(fl, xmax, 150, &split);
    check(status == CELLID_ERR_IMAGE && split == NULL, "find_split_regions_small_image",
          "150 rows: CELLID_ERR_IMAGE and no array (B34)");
    status = find_split_regions(fl, xmax, 199, &split);
    check(status == CELLID_ERR_IMAGE && split == NULL, "find_split_regions_small_image",
          "199 rows: CELLID_ERR_IMAGE (B34)");
    status = find_split_regions(fl, xmax, 200, &split);
    check(status != CELLID_ERR_IMAGE, "find_split_regions_small_image", "200 rows: accepted");
    free(split);
    free(fl);
}

/* A contour of two points, (10,200) and (11,201). */
static struct point *two_points(void)
{
    struct point *a = point_malloc();
    struct point *b = point_malloc();
    a->i = 10;
    a->j = 200;
    a->prev = NULL;
    a->next = b;
    b->i = 11;
    b->j = 201;
    b->prev = a;
    b->next = NULL;
    return a;
}

static void free_points(struct point *p)
{
    while (p != NULL) {
        struct point *next = p->next;
        point_free(p);
        p = next;
    }
}

/* With the offset x + 2, y - 150, flag 0 moves a contour from the bottom
 * half to the top one and flag 1 moves it back. Offsets are rounded with
 * (int)(v + 0.5), and a cast truncates towards zero: -150 becomes -149. The
 * fit in calculate_split_offset() rounds in the same way, so both agree. */
static void test_copy_cell(void)
{
    fret_mx = 0.0f;
    fret_bx = 2.0f;
    fret_my = 0.0f;
    fret_by = -150.0f;
    struct point *contour = two_points();

    struct point *up = NULL;
    cellid_status status = copy_cell_for_split_regions(contour, 0, &up);
    check(status == CELLID_OK && up != NULL, "copy_cell", "flag 0: CELLID_OK and a copy");
    check(up->i == 12 && up->j == 51 && up->next->i == 13 && up->next->j == 52 &&
              up->next->next == NULL,
          "copy_cell", "flag 0: (10,200) (11,201) become (12,51) (13,52)");
    check(up->prev == NULL && up->next->prev == up, "copy_cell", "flag 0: a linked list");

    struct point *down = NULL;
    status = copy_cell_for_split_regions(up, 1, &down);
    check(status == CELLID_OK && down->i == 10 && down->j == 200 && down->next->i == 11 &&
              down->next->j == 201 && down->next->next == NULL,
          "copy_cell", "flag 1: back to (10,200) (11,201)");

    free_points(contour);
    free_points(up);
    free_points(down);
}

/* No contour is not an error: no copy. An unknown flag is an error. */
static void test_copy_cell_other_cases(void)
{
    struct point not_null;
    struct point *copy = &not_null;
    cellid_status status = copy_cell_for_split_regions(NULL, 0, &copy);
    check(status == CELLID_OK && copy == NULL, "copy_cell_other_cases",
          "no contour: CELLID_OK and NULL");

    struct point *contour = two_points();
    status = copy_cell_for_split_regions(contour, 2, &copy);
    check(status == CELLID_ERR_INTERNAL && copy == NULL, "copy_cell_other_cases",
          "unknown flag: CELLID_ERR_INTERNAL and NULL");
    free_points(contour);
}

/* Errors and memory (after 1.6.0): find_split_regions() reserves its array
 * and calls do_contiguous_search() many times, each with its own reservations.
 * The reservations of a whole call are counted, and each fails in turn: the
 * function returns CELLID_ERR_INTERNAL and no array; then, with no failure, it
 * finds the halves again. */
static void test_find_split_regions_failed_reservations(void)
{
    int xmax = 40, ymax = 300;
    float *fl = malloc(xmax * ymax * sizeof(float));
    for (int j = 0; j < ymax; j++) {
        for (int i = 0; i < xmax; i++) {
            fl[j * xmax + i] = (j >= 140 && j < 160) ? 10.0f : 100.0f;
        }
    }
    int *split = NULL;
    fail_reservation(0);
    find_split_regions(fl, xmax, ymax, &split);
    free(split);
    int total = reservations_made();
    check(total > 1, "find_split_regions_failed_reservations", "a call makes several reservations");

    int all_failed = 1;
    for (int n = 1; n <= total; n++) {
        split = NULL;
        fail_reservation(n);
        cellid_status status = find_split_regions(fl, xmax, ymax, &split);
        if (status != CELLID_ERR_INTERNAL || split != NULL) {
            all_failed = 0;
        }
        free(split);
    }
    check(all_failed, "find_split_regions_failed_reservations",
          "each reservation failing: CELLID_ERR_INTERNAL and no array");

    fail_reservation(0);
    split = NULL;
    cellid_status status = find_split_regions(fl, xmax, ymax, &split);
    check(status == CELLID_OK && split != NULL && split[0] == 2 && split[(ymax - 1) * xmax] == 1,
          "find_split_regions_failed_reservations", "with no failure, the two halves again");
    free(split);
    free(fl);
}

int main(void)
{
    test_find_split_regions();
    test_find_split_regions_failed_reservations();
    test_find_split_regions_small_image();
    test_copy_cell();
    test_copy_cell_other_cases();
    printf("%s: %d failed\n", failures ? "FAIL" : "OK", failures);
    return failures ? 1 : 0;
}
