/*
 * Tests of module core (src/core/), compiled with that module and geometry,
 * which core/state.c uses (tests/test_modules.py, DEPENDENCIES).
 *
 * read_parameters_file(): its defaults, a file that sets values, and the two
 * errors it returns. The rules of parameters.txt are in
 * docs/user/parameters.md; the tests of every parameter run cell
 * (tests/test_parameters.py).
 *
 * load_global_arrays(): its first call reserves the map of marked pixels;
 * if that fails it returns CELLID_ERR_INTERNAL and the next call works.
 * tests/test_modules.py compiles and runs this
 * program in a temporary folder; it prints one line per check and exits with
 * 1 if any fails.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "cellid.h"
#include "core/parameters.h"
#include "core/state.h"
#include "geometry/geometry.h"
#include "memory_for_tests.h"

static int failures = 0;

static void check(int condition, const char *test, const char *what)
{
    printf("%s  %s: %s\n", condition ? "ok  " : "FAIL", test, what);
    if (!condition) {
        failures++;
    }
}

static void write_file(const char *name, const char *text)
{
    FILE *fp = fopen(name, "w");
    fputs(text, fp);
    fclose(fp);
}

/* An empty file leaves every default; the settings start at 0, except the
 * ones with a default of their own. */
static void test_defaults(void)
{
    struct parameters parameters;
    struct run_options options;
    memset(&parameters, 0x55, sizeof(parameters));
    memset(&options, 0x55, sizeof(options));
    write_file("empty.txt", "# only a note\n\n");
    cellid_status status = read_parameters_file("empty.txt", &parameters, &options);
    check(status == CELLID_OK, "defaults", "an empty file is valid");
    check(parameters.max_pixels_per_cell == 1500 && parameters.min_pixels_per_cell == 75,
          "defaults", "max_pixels_per_cell 1500, min_pixels_per_cell 75");
    check(parameters.background_reject_factor == 3.0 && parameters.I_over_U_for_match == 0.2,
          "defaults", "background_reject_factor 3, tracking_comparison 0.2");
    check(parameters.nucleus_radii[0] == 2 && parameters.nucleus_radii[5] == 7, "defaults",
          "nucleus radii 2 to 7");
    check(parameters.image_type == bright_field && parameters.third_image_type == no_third_image &&
              parameters.overall_id_offset == -1,
          "defaults", "bright field, no third image, no id offset");
    check(options.max_d_over_s_cut == 6.0 && options.max_split_d_over_minor == 0.5, "defaults",
          "max_dist_over_waist 6, max_split_over_minor 0.5");
    check(options.max_d_over_s_cut_t0 == -999.0 && options.max_split_d_over_minor_t0 == -999.0,
          "defaults", "no values for t0");
    check(options.bf_fl_mapping == bf_fl_mapping_time && options.paw_output == 0 &&
              options.fret_image == 0 && options.nuclear_fret_lower == -1,
          "defaults", "mapping by time, no paw_output, no FRET");
    check(options.n_recomb_cuts == 0 && options.align_fl == 0 &&
              strcmp(options.str_image_type, "brightfield") == 0 &&
              options.str_third_img_label[0] == '\0',
          "defaults", "no recombination, no alignment, image type brightfield");
}

/* Values in the file replace the defaults. */
static void test_values(void)
{
    struct parameters parameters;
    struct run_options options;
    write_file("values.txt", "max_pixels_per_cell 2000 # a note\n"
                             "max_dist_over_waist 8.5\n"
                             "paw_output\n"
                             "bf_fl_mapping list\n");
    cellid_status status = read_parameters_file("values.txt", &parameters, &options);
    check(status == CELLID_OK, "values", "a valid file");
    check(parameters.max_pixels_per_cell == 2000 && parameters.min_pixels_per_cell == 75, "values",
          "max_pixels_per_cell read, min_pixels_per_cell default");
    check(options.max_d_over_s_cut == 8.5, "values", "max_dist_over_waist read");
    check(options.paw_output == 1 && options.bf_fl_mapping == bf_fl_mapping_list, "values",
          "a switch and a word");
}

/* A file with errors is invalid, and a missing one is another error. */
static void test_errors(void)
{
    struct parameters parameters;
    struct run_options options;
    write_file("errors.txt", "max_pixels_per_cell 2000.5\n"
                             "no_such_parameter 1\n"
                             "paw_output 1\n");
    check(read_parameters_file("errors.txt", &parameters, &options) == CELLID_ERR_PARAMETERS,
          "errors", "an invalid file: CELLID_ERR_PARAMETERS (exit code 2)");
    check(read_parameters_file("missing.txt", &parameters, &options) == CELLID_ERR_FILE, "errors",
          "a missing file: CELLID_ERR_FILE (exit code 7)");
}

/* The first call reserves the map (reservation 1); when it fails, the image
 * is not registered. */
static void test_load_global_arrays(void)
{
    static float fl[4 * 3];
    struct images images = {0, 0, 0, NULL, NULL, NULL, NULL, NULL};
    struct overlap_map map = {NULL, 0, 0, 0, 0};
    cellid_status status;

    fail_reservation(1);
    status = load_global_arrays(&images, &map, 1, fl, NULL, 4, 3);
    check(status == CELLID_ERR_INTERNAL && map.over == NULL && images.fl == NULL,
          "load_global_arrays", "the map fails: CELLID_ERR_INTERNAL, the image not registered");
    fail_reservation(0);
    status = load_global_arrays(&images, &map, 1, fl, NULL, 4, 3);
    check(status == CELLID_OK && map.over != NULL && images.fl == fl && map.over_array_max == 12,
          "load_global_arrays", "the next call reserves the map and registers the image");
    free(map.over);
}

int main(void)
{
    test_defaults();
    test_values();
    test_errors();
    test_load_global_arrays();
    printf("%d failure(s)\n", failures);
    return failures == 0 ? 0 : 1;
}
