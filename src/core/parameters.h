/* Parameters of Cell-ID (module core): what main() reads from parameters.txt
 * and the modules only read, as a structure passed to the functions that need
 * it (const struct parameters *). Formerly image_type.h (the constants below)
 * and parameters.h (global variables, now in the structure). Stage 2 of
 * docs/developer/reorganization.md; the parameters that change during a run
 * are still global variables, in core/state.h. */

#ifndef CELLID_CORE_PARAMETERS_H
#define CELLID_CORE_PARAMETERS_H

#define bright_field 0
#define metamorph_deconvolution 1
#define hexagonal_grid 2
#define membrane_tagged_fl 3
#define no_third_image 4
#define nuclear_label 5
#define vacuole_label 6
#define fret_bf_bottom_only 7
#define fret_bf_top_only 8
#define fret_bf_bottom_and_top 9
#define unknown_image_type 10
#define confocal_transmission 11

/**
 * @brief The parameters that do not change during a run.
 *
 * main() sets their defaults, reads parameters.txt into them and then passes
 * a pointer to const: the compiler refuses any function that writes them.
 *
 * @ingroup core
 */
struct parameters {
  int image_type;               /**< bright_field, ..., confocal_transmission */
  int third_image_type;         /**< no_third_image, nuclear_label or vacuole_label */
  int overall_id_offset;        /**< added to every cell id */
  int nucleus_radii[6];         /**< V1.4.5 radii size initialization */
  int max_pixels_per_cell;
  int min_pixels_per_cell;
  //V1.2a The double variable were float in the previous version.
  //Using double for compatibility with GOptions library
  double background_reject_factor;
  double I_over_U_for_match;
};

#endif
