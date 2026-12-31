/*
 * Tests of module io (src/io/), compiled with that module alone and libtiff.
 *
 * Each test writes small files in the current folder (tests/test_modules.py
 * runs this program in a temporary folder), calls the functions of io.h and
 * checks what they return. They pin down what the code does today
 * (characterization tests), bugs included: B10, B11 and B32 in
 * docs/behavior.md. The program prints one line per check and exits with 1
 * if any fails.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <tiffio.h>

#include "io/io.h"
#include "memory_for_tests.h"

static int failures = 0;

static void check(int condition, const char *test, const char *what)
{
    printf("%s  %s: %s\n", condition ? "ok  " : "FAIL", test, what);
    if (!condition) {
        failures++;
    }
}

static void write_text(const char *file, const char *text)
{
    FILE *fp = fopen(file, "w");
    fputs(text, fp);
    fclose(fp);
}

/* An 8-bit TIFF of 2x1 pixels with the given DateTime tag, or none (NULL).
 * Written with libtiff directly, to choose the DateTime. */
static void write_tif_with_datetime(const char *file, const char *datetime)
{
    unsigned char row[2] = {1, 2};
    TIFF *tif = TIFFOpen(file, "w");
    TIFFSetField(tif, TIFFTAG_IMAGEWIDTH, 2);
    TIFFSetField(tif, TIFFTAG_IMAGELENGTH, 1);
    TIFFSetField(tif, TIFFTAG_BITSPERSAMPLE, 8);
    TIFFSetField(tif, TIFFTAG_PHOTOMETRIC, PHOTOMETRIC_MINISBLACK);
    if (datetime != NULL) {
        TIFFSetField(tif, TIFFTAG_DATETIME, datetime);
    }
    TIFFWriteScanline(tif, row, 0, 0);
    TIFFClose(tif);
}

/* digits_to_string() pads with zeros to the width of the maximum. It
 * replaces the contents of the string: it does not append to them. */
static void test_digits_to_string(void)
{
    char s[20];
    strcpy(s, "abc");
    digits_to_string(s, 7, 102);
    check(strcmp(s, "007") == 0, "digits_to_string", "7 up to 102 is 007");
    digits_to_string(s, 102, 102);
    check(strcmp(s, "102") == 0, "digits_to_string", "102 up to 102 is 102");
    digits_to_string(s, 5, 10);
    check(strcmp(s, "05") == 0, "digits_to_string", "5 up to 10 is 05");
    digits_to_string(s, 0, 9);
    check(strcmp(s, "0") == 0, "digits_to_string", "0 up to 9 is 0");
}

/* Int_To_Hours_Minutes_Seconds() splits seconds since midnight. It goes
 * through hours in floating point and truncates, so about half of the
 * seconds of a day come out one second early (B32). */
static void test_hours_minutes_seconds(void)
{
    int h, m, s;
    Int_To_Hours_Minutes_Seconds(45296, &h, &m, &s);
    check(h == 12 && m == 34 && s == 56, "hours_minutes_seconds", "45296 s is 12:34:56");
    Int_To_Hours_Minutes_Seconds(3599, &h, &m, &s);
    check(h == 0 && m == 59 && s == 59, "hours_minutes_seconds", "3599 s is 00:59:59");
    Int_To_Hours_Minutes_Seconds(3661, &h, &m, &s);
    check(h == 1 && m == 1 && s == 0, "hours_minutes_seconds", "3661 s gives 01:01:00 (B32)");
    Int_To_Hours_Minutes_Seconds(86399, &h, &m, &s);
    check(h == 23 && m == 59 && s == 58, "hours_minutes_seconds", "86399 s gives 23:59:58 (B32)");

    int early = 0, other = 0;
    for (unsigned int t = 0; t < 86400; t++) {
        Int_To_Hours_Minutes_Seconds(t, &h, &m, &s);
        int difference = (int)t - (h * 3600 + m * 60 + s);
        if (difference == 1) {
            early++;
        } else if (difference != 0) {
            other++;
        }
    }
    check(early > 0 && other == 0, "hours_minutes_seconds",
          "over a whole day, never more than one second early");
}

/* get_date_and_time() reads the standard DateTime tag at fixed positions:
 * the day is a Julian number (JulianToYMD() turns it into a date) and the
 * time is in milliseconds since midnight. The month comes out one too high
 * (B10). */
static void test_datetime_tag(void)
{
    int d, t;
    float x, y;
    unsigned short year;
    unsigned char month, day;

    write_tif_with_datetime("date.tif", "2019:10:21 18:10:26");
    int found = get_date_and_time("date.tif", &d, &t, &x, &y);
    JulianToYMD(d, &year, &month, &day);
    check(found == 1, "datetime_tag", "found");
    check(t == 65426000, "datetime_tag", "18:10:26 is 65426000 ms");
    check(year == 2019 && month == 11 && day == 21, "datetime_tag",
          "2019:10:21 gives 2019-11-21 (B10)");
    check(x == -1.0f && y == -1.0f, "datetime_tag", "no stage position: -1");

    /* From November 30 to December 1 is one day; the dates read are
     * "December 30" and "month 13, day 1", two days apart. */
    int d_nov30, d_dec1, d_dec31, d_jan1;
    write_tif_with_datetime("date.tif", "2019:11:30 12:00:00");
    get_date_and_time("date.tif", &d_nov30, &t, &x, &y);
    write_tif_with_datetime("date.tif", "2019:12:01 12:00:00");
    get_date_and_time("date.tif", &d_dec1, &t, &x, &y);
    write_tif_with_datetime("date.tif", "2019:12:31 12:00:00");
    get_date_and_time("date.tif", &d_dec31, &t, &x, &y);
    write_tif_with_datetime("date.tif", "2020:01:01 12:00:00");
    get_date_and_time("date.tif", &d_jan1, &t, &x, &y);
    check(d_dec1 - d_nov30 == 2, "datetime_tag", "end of November: 2 days instead of 1 (B10)");
    check(d_jan1 - d_dec31 == 1, "datetime_tag", "end of December: 1 day");
}

/* A DateTime in another format is read at the same positions, without a
 * warning (B11); a TIFF without DateTime, or no file, gives 0. */
static void test_datetime_other_cases(void)
{
    int d, t;
    float x, y;

    write_tif_with_datetime("date.tif", "20191021 18:10:26.792");
    int found = get_date_and_time("date.tif", &d, &t, &x, &y);
    check(found == 1 && t == 369707000, "datetime_other_cases",
          "MetaSeries format: found, more than 100 hours (B11)");

    write_tif_with_datetime("date.tif", NULL);
    found = get_date_and_time("date.tif", &d, &t, &x, &y);
    check(found == 0 && d == 0 && t == 0, "datetime_other_cases", "no DateTime: 0");

    found = get_date_and_time("missing.tif", &d, &t, &x, &y);
    check(found == 0, "datetime_other_cases", "no file: 0");
}

/* A 16-bit image is written and read back as it is; values out of range are
 * clipped to 0 and 65535. */
static void test_tif_16_bits(void)
{
    float data[6] = {0.0f, 1.0f, 1000.0f, 65535.0f, -5.0f, 70000.0f};
    int written = output_data_to_tif_file("image16.tif", data, 3, 2, NULL, 0, 16, 0, 0);
    int xmax = 0, ymax = 0;
    float *read = get_data_from_tif_file("image16.tif", 0, NULL, &xmax, &ymax);
    check(written == 1 && read != NULL, "tif_16_bits", "written and read");
    check(xmax == 3 && ymax == 2, "tif_16_bits", "3x2 pixels");
    check(read[0] == 0.0f && read[1] == 1.0f && read[2] == 1000.0f && read[3] == 65535.0f,
          "tif_16_bits", "same values");
    check(read[4] == 0.0f && read[5] == 65535.0f, "tif_16_bits", "clipped to 0 and 65535");
    free(read);
}

/* An 8-bit image is scaled from minimum to maximum into 0..255, truncating;
 * a uniform image becomes 0. */
static void test_tif_8_bits(void)
{
    float data[3] = {100.0f, 150.0f, 200.0f};
    output_data_to_tif_file("image8.tif", data, 3, 1, NULL, 0, 8, 0, 0);
    int xmax, ymax;
    float *read = get_data_from_tif_file("image8.tif", 0, NULL, &xmax, &ymax);
    check(read[0] == 0.0f && read[1] == 127.0f && read[2] == 255.0f, "tif_8_bits",
          "100, 150, 200 become 0, 127, 255");
    free(read);

    float uniform[3] = {42.0f, 42.0f, 42.0f};
    output_data_to_tif_file("image8.tif", uniform, 3, 1, NULL, 0, 8, 0, 0);
    read = get_data_from_tif_file("image8.tif", 0, NULL, &xmax, &ymax);
    check(read[0] == 0.0f && read[2] == 0.0f, "tif_8_bits", "uniform image becomes 0");
    free(read);
}

/* On reading, a dark image is subtracted, and inverting turns each value v
 * into max - v (max after subtracting). */
static void test_dark_and_invert(void)
{
    float data[3] = {10.0f, 20.0f, 30.0f};
    float dark[3] = {1.0f, 2.0f, 3.0f};
    output_data_to_tif_file("image16.tif", data, 3, 1, NULL, 0, 16, 0, 0);
    int xmax, ymax;
    float *read = get_data_from_tif_file("image16.tif", 0, dark, &xmax, &ymax);
    check(read[0] == 9.0f && read[1] == 18.0f && read[2] == 27.0f, "dark_and_invert",
          "dark subtracted");
    free(read);
    read = get_data_from_tif_file("image16.tif", 1, dark, &xmax, &ymax);
    check(read[0] == 18.0f && read[1] == 9.0f && read[2] == 0.0f, "dark_and_invert",
          "inverted after subtracting");
    free(read);
}

/* With -l (mask_output 1) a cell pixel is written as 65535 - cellID - 1 and
 * the rest is black, in 16 bits even if 8 were asked for (C70, C72). */
static void test_labels_with_masks(void)
{
    float data[3] = {100.0f, 200.0f, 300.0f};
    int labels[3] = {0, cellid_offset + 3, cell_label};
    output_data_to_tif_file("masks.tif", data, 3, 1, labels, 0, 8, 0, 1);
    int xmax, ymax;
    float *read = get_data_from_tif_file("masks.tif", 0, NULL, &xmax, &ymax);
    check(read[0] == 0.0f, "labels_with_masks", "background is 0");
    check(read[1] == 65531.0f, "labels_with_masks", "cell 3 is 65531, in 16 bits");
    check(read[2] == 65535.0f, "labels_with_masks", "cell number pixels are 65535");
    free(read);
}

/* Files that cannot be read or written give NULL or 0; libtiff prints why. */
static void test_unreadable_and_unwritable(void)
{
    int xmax, ymax;
    check(get_data_from_tif_file("missing.tif", 0, NULL, &xmax, &ymax) == NULL,
          "unreadable_and_unwritable", "missing image: NULL");
    write_text("text.tif", "not an image\n");
    check(get_data_from_tif_file("text.tif", 0, NULL, &xmax, &ymax) == NULL,
          "unreadable_and_unwritable", "a text file: NULL");
    float data[1] = {1.0f};
    check(output_data_to_tif_file(".", data, 1, 1, NULL, 0, 16, 0, 0) == 0,
          "unreadable_and_unwritable", "writing to a folder: 0 (B29)");
}

/* A TIFF of 4x3 pixels with three samples per pixel (RGB), 8 or 16 bits. */
static void write_rgb_tif(const char *file, int bits)
{
    unsigned char row[4 * 3 * 2];
    memset(row, 7, sizeof(row));
    TIFF *tif = TIFFOpen(file, "w");
    TIFFSetField(tif, TIFFTAG_IMAGEWIDTH, 4);
    TIFFSetField(tif, TIFFTAG_IMAGELENGTH, 3);
    TIFFSetField(tif, TIFFTAG_BITSPERSAMPLE, bits);
    TIFFSetField(tif, TIFFTAG_SAMPLESPERPIXEL, 3);
    TIFFSetField(tif, TIFFTAG_PHOTOMETRIC, PHOTOMETRIC_RGB);
    TIFFSetField(tif, TIFFTAG_PLANARCONFIG, PLANARCONFIG_CONTIG);
    for (int r = 0; r < 3; r++) {
        TIFFWriteScanline(tif, row, r, 0);
    }
    TIFFClose(tif);
}

/* A TIFF whose header declares width x height pixels; only the first row
 * is written. */
static void write_header_tif(const char *file, unsigned int width, unsigned int height)
{
    unsigned char *row = calloc(width, 1);
    TIFF *tif = TIFFOpen(file, "w");
    TIFFSetField(tif, TIFFTAG_IMAGEWIDTH, width);
    TIFFSetField(tif, TIFFTAG_IMAGELENGTH, height);
    TIFFSetField(tif, TIFFTAG_BITSPERSAMPLE, 8);
    TIFFSetField(tif, TIFFTAG_PHOTOMETRIC, PHOTOMETRIC_MINISBLACK);
    TIFFSetField(tif, TIFFTAG_ROWSPERSTRIP, height);
    TIFFWriteScanline(tif, row, 0, 0);
    TIFFClose(tif);
    free(row);
}

/* A tiled TIFF of 32x32 pixels, all 9. */
static void write_tiled_tif(const char *file)
{
    unsigned char tile[16 * 16];
    memset(tile, 9, sizeof(tile));
    TIFF *tif = TIFFOpen(file, "w");
    TIFFSetField(tif, TIFFTAG_IMAGEWIDTH, 32);
    TIFFSetField(tif, TIFFTAG_IMAGELENGTH, 32);
    TIFFSetField(tif, TIFFTAG_BITSPERSAMPLE, 8);
    TIFFSetField(tif, TIFFTAG_PHOTOMETRIC, PHOTOMETRIC_MINISBLACK);
    TIFFSetField(tif, TIFFTAG_TILEWIDTH, 16);
    TIFFSetField(tif, TIFFTAG_TILELENGTH, 16);
    for (int y = 0; y < 32; y += 16) {
        for (int x = 0; x < 32; x += 16) {
            TIFFWriteTile(tif, tile, x, y, 0, 0);
        }
    }
    TIFFClose(tif);
}

/* Images Cell-ID cannot read are refused, not read past their memory or
 * read as garbage: more than one sample per pixel (B35: a 16-bit RGB image
 * wrote outside the array), more pixels than an int counts (B36: 70000 x
 * 70000 overflowed xmax*ymax) and tiles (B37: the pixels were never read). */
static void test_unsupported_images(void)
{
    int xmax, ymax;
    write_rgb_tif("rgb16.tif", 16);
    check(get_data_from_tif_file("rgb16.tif", 0, NULL, &xmax, &ymax) == NULL, "unsupported_images",
          "16-bit RGB: NULL (B35)");
    write_rgb_tif("rgb8.tif", 8);
    check(get_data_from_tif_file("rgb8.tif", 0, NULL, &xmax, &ymax) == NULL, "unsupported_images",
          "8-bit RGB: NULL (B35)");
    write_header_tif("huge.tif", 70000, 70000);
    check(get_data_from_tif_file("huge.tif", 0, NULL, &xmax, &ymax) == NULL, "unsupported_images",
          "70000 x 70000 pixels: NULL (B36)");
    write_tiled_tif("tiled.tif");
    check(get_data_from_tif_file("tiled.tif", 0, NULL, &xmax, &ymax) == NULL, "unsupported_images",
          "tiled: NULL (B37)");
}

/* A file with a TIFF header whose first tag directory (at byte 8) has no
 * tags and points to next_directory (0: none). */
static void write_directory_tif(const char *file, unsigned int next_directory)
{
    unsigned char bytes[14] = {'I', 'I', 42, 0, 8, 0, 0, 0, 0, 0};
    for (int k = 0; k < 4; k++) {
        bytes[10 + k] = (next_directory >> (8 * k)) & 0xff;
    }
    FILE *fp = fopen(file, "wb");
    fwrite(bytes, 1, sizeof(bytes), fp);
    fclose(fp);
}

/* read_tags(), the TIFF tag reader of get_date_and_time(), on damaged files:
 * a directory without tags made it dereference NULL (B38), and a directory
 * that points to itself made it loop for ever (B38). Both give 0, no time. */
static void test_damaged_tag_directories(void)
{
    int d, t;
    float x, y;
    write_directory_tif("empty_directory.tif", 0);
    check(get_date_and_time("empty_directory.tif", &d, &t, &x, &y) == 0, "damaged_tag_directories",
          "a directory without tags: 0 (B38)");
    write_directory_tif("cycle.tif", 8);
    check(get_date_and_time("cycle.tif", &d, &t, &x, &y) == 0, "damaged_tag_directories",
          "a directory that points to itself: 0 (B38)");
}

/* get_exposure() looks for the text "Exposure: " anywhere in the file and
 * reads the number after it; without it, -999 (C04). */
static void test_exposure(void)
{
    write_text("exposure.txt", "MetaMorph data Exposure: 250 ms\n");
    check(get_exposure("exposure.txt") == 250.0f, "exposure", "Exposure: 250 ms is 250");
    write_text("exposure.txt", "no exposure here\n");
    check(get_exposure("exposure.txt") == -999.0f, "exposure", "not found: -999");
    check(get_exposure("missing.txt") == -999.0f, "exposure", "no file: -999");
    write_text("exposure.txt", "Exposure: 250");
    check(get_exposure("exposure.txt") == 250.0f, "exposure",
          "Exposure: 250 at the end of the file is 250 (B33)");
}

/* Errors and memory (after 1.6.0): each reservation of io fails in turn. Out of
 * memory, io answers as for a file it cannot read or write (exit codes 4 and 7
 * in cell): reading returns NULL, writing returns 0, the tags are not read. The
 * next call, with no failure, works again. */
static void test_failed_reservations(void)
{
    float data[3] = {10.0f, 20.0f, 30.0f};
    int xmax, ymax, d, t;
    float x, y;
    float *read;
    char what[90];

    /* Writing: one reservation, the buffer of 8 or 16 bits. */
    fail_reservation(1);
    check(output_data_to_tif_file("fail16.tif", data, 3, 1, NULL, 0, 16, 0, 0) == 0,
          "failed_reservations", "writing 16 bits, its buffer fails: 0");
    fail_reservation(1);
    check(output_data_to_tif_file("fail8.tif", data, 3, 1, NULL, 0, 8, 0, 0) == 0,
          "failed_reservations", "writing 8 bits, its buffer fails: 0");
    fail_reservation(0);
    check(output_data_to_tif_file("fail16.tif", data, 3, 1, NULL, 0, 16, 0, 0) == 1,
          "failed_reservations", "writing works again");
    output_data_to_tif_file("fail8.tif", data, 3, 1, NULL, 0, 8, 0, 0);

    /* Reading: the image (reservation 1) and the 16 or 8 bits read (2). */
    for (int n = 1; n <= 2; n++) {
        const char *files[2] = {"fail16.tif", "fail8.tif"};
        for (int k = 0; k < 2; k++) {
            fail_reservation(n);
            read = get_data_from_tif_file((char *)files[k], 0, NULL, &xmax, &ymax);
            snprintf(what, sizeof what, "reading %s, reservation %d fails: NULL", files[k], n);
            check(read == NULL, "failed_reservations", what);
            free(read);
        }
    }
    fail_reservation(0);
    read = get_data_from_tif_file("fail16.tif", 0, NULL, &xmax, &ymax);
    check(read != NULL && read[2] == 30.0f, "failed_reservations", "reading works again");
    free(read);

    /* The TIFF tags: the start of the list (1) and each tag (2 is the first). */
    write_tif_with_datetime("date.tif", "2019:10:21 18:10:26");
    for (int n = 1; n <= 2; n++) {
        fail_reservation(n);
        snprintf(what, sizeof what, "reading the tags, reservation %d fails: 0", n);
        check(get_date_and_time("date.tif", &d, &t, &x, &y) == 0, "failed_reservations", what);
    }
    fail_reservation(0);
    check(get_date_and_time("date.tif", &d, &t, &x, &y) == 1, "failed_reservations",
          "the tags are read again");
}

int main(void)
{
    test_digits_to_string();
    test_hours_minutes_seconds();
    test_datetime_tag();
    test_datetime_other_cases();
    test_tif_16_bits();
    test_tif_8_bits();
    test_dark_and_invert();
    test_labels_with_masks();
    test_unreadable_and_unwritable();
    test_unsupported_images();
    test_damaged_tag_directories();
    test_exposure();
    test_failed_reservations();
    printf("%s: %d failed\n", failures ? "FAIL" : "OK", failures);
    return failures ? 1 : 0;
}
