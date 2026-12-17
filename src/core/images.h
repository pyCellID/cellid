/* The images of the current time point (module core): their size and the
 * arrays in use, as a structure passed to the functions that need them
 * (const struct images *). load_global_arrays() fills it. Stage 2 of
 * docs/developer/reorganization.md: during the transition the same values are
 * also in global variables (core/state.c), until no function reads them. */

#ifndef CELLID_CORE_IMAGES_H
#define CELLID_CORE_IMAGES_H

/**
 * @brief The images of the current time point and their size.
 *
 * Passed as a pointer to const: a function cannot change which array a field
 * points to, but it can write the pixels (find_cells() subtracts the minimum
 * from c, the labels are written in d).
 *
 * @ingroup core
 */
struct images {
  int xmax, ymax;     /**< size in pixels, the same for every image of a run */
  int xmax_ymax;      /**< xmax*ymax */
  float *c;           /**< bright field */
  float *fl;          /**< fluorescence */
  float *third_image; /**< third image, when there is one */
  int *d;             /**< labels in use (bright field or third image labels) */
  int *fret_labels;   /**< FRET split image: the half of each pixel (find_split_regions()) */
};

#endif
