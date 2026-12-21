/* Parameters of Cell-ID (module core): what main() reads from parameters.txt
 * and the modules only read, as a structure passed to the functions that need
 * it (const struct parameters *). Formerly image_type.h (the constants below)
 * and parameters.h (global variables, now in the structure). Stage 2 of
 * docs/developer/reorganization.md. read_parameters_file() (core/parameters.c)
 * sets their defaults and reads the file. */

#ifndef CELLID_CORE_PARAMETERS_H
#define CELLID_CORE_PARAMETERS_H

#include "cellid.h"  // cellid_status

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
 * read_parameters_file() sets their defaults and reads parameters.txt into
 * them; main() then passes a pointer to const: the compiler refuses any function that writes them.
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

//V1.2a Mapping bright field an fluorescence images (formerly in file_type.h)
#define bf_fl_mapping_time 0
#define bf_fl_mapping_list 1

#define n_recomb_cuts_max 100

/**
 * @brief The settings that main() reads from parameters.txt and that only
 *        main() uses; the modules get what they need as arguments.
 *
 * Until 1.6.0 these were local variables of main() (bf_fl_mapping, a global).
 */
struct run_options {
  int align_fl;
  int align_individual_cells;
  int align_individual_cells_boundary;
  int force_nucleus_in_center;
  int output_individual_cells;
  int fret_image;               /**< 1: the images are FRET split images */
  double max_d_over_s_cut;      /**< max_dist_over_waist, as read: main() works on a copy */
  double max_split_d_over_minor; /**< max_split_over_minor, as read: main() works on a copy */
  int nuclear_fret_lower;
  double max_d_over_s_cut_t0;   /**< max_dist_over_waist_t0 */
  double max_split_d_over_minor_t0; /**< max_split_over_minor_t0 */
  float recombination_cuts[n_recomb_cuts_max];
  int recombination_cuts_type[n_recomb_cuts_max];
  int recombination_cuts_flag[n_recomb_cuts_max];
  int do_recombination;
  int n_recomb_cuts;
  int treat_brightfield_as_fluorescence;
  int bf_fl_mapping;            /**< bf_fl_mapping_time or bf_fl_mapping_list */
  int paw_output;               /**< V1.3a */
  char str_image_type[500];
  char str_third_img_label[500];
};

cellid_status read_parameters_file(const char *param_file,struct parameters *parameters,struct run_options *options);

#endif
