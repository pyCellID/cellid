/*
 * Tests of module regions (src/regions/), compiled with that module alone.
 *
 * Each test builds a small image by hand, calls do_contiguous_search() and
 * checks the regions it returns. They pin down what the code does today
 * (characterization tests): the behaviour is described in contiguous.c and
 * in docs/behavior.md (C20, B20). tests/test_modules.py compiles and runs
 * this program; it prints one line per check and exits with 1 if any fails.
 *
 * Coordinates: i is the column (x), j the row (y); pixel (i,j) is at
 * index j*xmax+i of the arrays.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "memory_for_tests.h"
#include "regions/regions.h"

static int failures = 0;

static void check(int condition, const char *test, const char *what)
{
    printf("%s  %s: %s\n", condition ? "ok  " : "FAIL", test, what);
    if (!condition) {
        failures++;
    }
}

/* An image of xmax x ymax pixels from a string of rows, top row first:
 * '#' is 10, '+' is 5, '.' is 0. */
static float *image_from_rows(const char *rows, int xmax, int ymax)
{
    float *data = malloc(xmax * ymax * sizeof(float));
    for (int j = 0; j < ymax; j++) {
        for (int i = 0; i < xmax; i++) {
            char p = rows[j * xmax + i];
            data[j * xmax + i] = (p == '#') ? 10.0f : (p == '+') ? 5.0f : 0.0f;
        }
    }
    return data;
}

static struct contiguous_search search(float *data, int *labels, int xmax, int ymax, int behavior)
{
    struct contiguous_search s;
    memset(&s, 0, sizeof(s));
    s.p = NULL; // the whole image
    s.data_array = data;
    s.label_array = labels;
    s.xmax = xmax;
    s.ymax = ymax;
    s.cut_behavior = behavior;
    return s;
}

/* Number of pixels of region k and its first pixel. */
static int region_size(struct contiguous_search *s, int k)
{
    return s->npoints_in_list[k];
}
static int first_x(struct contiguous_search *s, int k)
{
    return s->list_found_x[s->list_start[k]];
}
static int first_y(struct contiguous_search *s, int k)
{
    return s->list_found_y[s->list_start[k]];
}

/* Neighbours are the four pixels left, right, up and down: two blocks that
 * touch only at a corner are two regions. */
static void test_four_neighbours(void)
{
    const char *rows = "##...."
                       "##...."
                       "..##.."
                       "..##..";
    float *data = image_from_rows(rows, 6, 4);
    struct contiguous_search s = search(data, NULL, 6, 4, cut_above);
    s.cut_high = 7.0f;
    do_contiguous_search(&s);
    check(s.n_lists_found == 2, "four_neighbours", "blocks touching at a corner are 2 regions");
    check(s.n_lists_found == 2 && region_size(&s, 0) == 4 && region_size(&s, 1) == 4,
          "four_neighbours", "4 pixels each");
    free(data);
}

/* The thresholds are strict: a pixel equal to the threshold is out. */
static void test_strict_thresholds(void)
{
    const char *rows = "#+.";
    float *data = image_from_rows(rows, 3, 1); // 10, 5, 0

    struct contiguous_search s = search(data, NULL, 3, 1, cut_above);
    s.cut_high = 5.0f;
    do_contiguous_search(&s);
    check(s.n_lists_found == 1 && region_size(&s, 0) == 1, "strict_thresholds",
          "cut_above: the pixel equal to cut_high is out");

    s = search(data, NULL, 3, 1, cut_below);
    s.cut_low = 5.0f;
    do_contiguous_search(&s);
    check(s.n_lists_found == 1 && region_size(&s, 0) == 1 && first_x(&s, 0) == 2,
          "strict_thresholds", "cut_below: the pixel equal to cut_low is out");

    s = search(data, NULL, 3, 1, cut_between);
    s.cut_low = 0.0f;
    s.cut_high = 10.0f;
    do_contiguous_search(&s);
    check(s.n_lists_found == 1 && region_size(&s, 0) == 1 && first_x(&s, 0) == 1,
          "strict_thresholds", "cut_between: both ends are out");
    free(data);
}

/* The image is scanned column by column, from the left, and each column from
 * the top (row 0): regions come out in that order, and the first pixel of
 * each is its leftmost one, the topmost among equals (C20). */
static void test_order_and_first_pixel(void)
{
    const char *rows = "....#"
                       ".###."
                       "..#.."
                       "#....";
    float *data = image_from_rows(rows, 5, 4);
    struct contiguous_search s = search(data, NULL, 5, 4, cut_above);
    s.cut_high = 7.0f;
    do_contiguous_search(&s);
    check(s.n_lists_found == 3, "order_and_first_pixel", "3 regions");
    if (s.n_lists_found == 3) {
        check(first_x(&s, 0) == 0 && first_y(&s, 0) == 3, "order_and_first_pixel",
              "first region: the one in column 0");
        check(first_x(&s, 1) == 1 && first_y(&s, 1) == 1 && region_size(&s, 1) == 4,
              "order_and_first_pixel", "second region starts at its leftmost pixel");
        check(first_x(&s, 2) == 4 && first_y(&s, 2) == 0, "order_and_first_pixel",
              "third region: the one in the last column");
    }
    free(data);
}

/* With labels, a pixel belongs when its label is the one searched; the
 * label_cut variants also apply the threshold. */
static void test_labels(void)
{
    const char *rows = "#+.#";
    float *data = image_from_rows(rows, 4, 1); // 10, 5, 0, 10
    int labels[4] = {2, 2, 2, 3};

    struct contiguous_search s = search(data, labels, 4, 1, equal_to_labels);
    s.label_value = 2;
    do_contiguous_search(&s);
    check(s.n_lists_found == 1 && region_size(&s, 0) == 3, "labels", "label 2: 3 pixels");

    s = search(data, labels, 4, 1, equal_to_labels_cut_above);
    s.label_value = 2;
    s.cut_high = 7.0f;
    do_contiguous_search(&s);
    check(s.n_lists_found == 1 && region_size(&s, 0) == 1, "labels",
          "label 2 and above 7: 1 pixel");

    s = search(data, labels, 4, 1, equal_to_labels_cut_below);
    s.label_value = 2;
    s.cut_low = 7.0f;
    do_contiguous_search(&s);
    check(s.n_lists_found == 1 && region_size(&s, 0) == 2, "labels",
          "label 2 and below 7: 2 pixels");
}

/* With a list of starting points, only the regions that contain them are
 * collected, each once; points outside the image are ignored. */
static void test_starting_points(void)
{
    const char *rows = "##..#"
                       "##..#";
    float *data = image_from_rows(rows, 5, 2);
    struct point p[3];
    p[0].i = 0;
    p[0].j = 0;
    p[0].next = &p[1];
    p[1].i = 1;
    p[1].j = 1;
    p[1].next = &p[2]; // same region as p[0]
    p[2].i = 9;
    p[2].j = 0;
    p[2].next = NULL; // outside the image

    struct contiguous_search s = search(data, NULL, 5, 2, cut_above);
    s.p = p;
    s.cut_high = 7.0f;
    do_contiguous_search(&s);
    check(s.n_lists_found == 1 && region_size(&s, 0) == 4, "starting_points",
          "only the region of the starting points, once");
    free(data);
}

/* A region that fills the whole image: the worst case of the explicit stack,
 * which was one place short until 1.5.0 (B20). Run under the sanitizers it
 * would show a write past the end. */
static void test_whole_image(void)
{
    int xmax = 300, ymax = 300;
    float *data = malloc(xmax * ymax * sizeof(float));
    for (int u = 0; u < xmax * ymax; u++) {
        data[u] = 10.0f;
    }
    struct contiguous_search s = search(data, NULL, xmax, ymax, cut_above);
    s.cut_high = 7.0f;
    do_contiguous_search(&s);
    check(s.n_lists_found == 1 && region_size(&s, 0) == xmax * ymax, "whole_image",
          "one region with every pixel");
    free(data);
}

/* Calls with images of different sizes: the buffers are reserved again. */
static void test_size_change(void)
{
    const char *small = "#.#";
    float *a = image_from_rows(small, 3, 1);
    struct contiguous_search s = search(a, NULL, 3, 1, cut_above);
    s.cut_high = 7.0f;
    do_contiguous_search(&s);
    check(s.n_lists_found == 2, "size_change", "3x1 image: 2 regions");

    const char *large = "#..#"
                        "#..#"
                        "####";
    float *b = image_from_rows(large, 4, 3);
    s = search(b, NULL, 4, 3, cut_above);
    s.cut_high = 7.0f;
    do_contiguous_search(&s);
    check(s.n_lists_found == 1 && region_size(&s, 0) == 8, "size_change",
          "then 4x3 image: 1 region of 8 pixels");
    free(a);
    free(b);
}

/* An unknown criterion prints a message and finds no region. */
static void test_unknown_criterion(void)
{
    float data[1] = {10.0f};
    struct contiguous_search s = search(data, NULL, 1, 1, 99);
    do_contiguous_search(&s);
    check(s.n_lists_found == 0, "unknown_criterion", "no regions");
}

/* Errors and memory (after 1.6.0): each of the six
 * reservations of do_contiguous_search() is made to fail in turn. The five
 * arrays it keeps between calls are reserved again only when the size of the
 * image changes, so each case starts with a new size. A failure returns
 * CELLID_ERR_INTERNAL and no region; the next call, with no failure, works and
 * finds the same regions, so nothing was left half reserved. */
static void test_failed_reservations(void)
{
    const char *rows = "##...."
                       "##...."
                       "..##.."
                       "..##..";
    float *data = image_from_rows(rows, 6, 4);
    float tiny[1] = {0.0f};
    struct contiguous_search s;
    char what[80];
    cellid_status status;

    for (int n = 1; n <= 6; n++) {
        /* Another size first, so that the five arrays are reserved again
           (reservations 1 to 5) before the stack (reservation 6). */
        s = search(tiny, NULL, 1, 1, cut_above);
        s.cut_high = 7.0f;
        do_contiguous_search(&s);

        fail_reservation(n);
        s = search(data, NULL, 6, 4, cut_above);
        s.cut_high = 7.0f;
        s.n_lists_found = 99;
        status = do_contiguous_search(&s);
        snprintf(what, sizeof what, "reservation %d fails: CELLID_ERR_INTERNAL and no region", n);
        check(status == CELLID_ERR_INTERNAL && s.n_lists_found == 0, "failed_reservations", what);
        /* The five arrays are reserved together and then checked; after a
           failure among them the stack (the sixth) is not reserved. */
        check(reservations_made() == (n <= 5 ? 5 : 6), "failed_reservations",
              "the stack is not reserved after a failed array");

        fail_reservation(0);
        status = do_contiguous_search(&s);
        snprintf(what, sizeof what,
                 "after reservation %d failed, the next call finds the 2 regions", n);
        check(status == CELLID_OK && s.n_lists_found == 2 && region_size(&s, 0) == 4,
              "failed_reservations", what);
    }
    free(data);
}

int main(void)
{
    test_four_neighbours();
    test_strict_thresholds();
    test_order_and_first_pixel();
    test_labels();
    test_starting_points();
    test_whole_image();
    test_size_change();
    test_unknown_criterion();
    test_failed_reservations();
    printf("%s: %d failed\n", failures ? "FAIL" : "OK", failures);
    return failures ? 1 : 0;
}
