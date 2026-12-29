/* Module tracking (docs/developer/reorganization.md): following each cell
 * between time points and recombining buds. Declarations moved from
 * segment.h. */

#include "core/parameters.h"
#include "core/images.h"
#include "core/limits.h"

#ifndef CELLID_CELL_HISTORY_H
#define CELLID_CELL_HISTORY_H
struct blob;  // core/state.h
/**
 * @brief The cells followed over time: one record (struct blob) per cell,
 * with the earlier time points linked through prev.
 *
 * Tracking fills it (update_list_of_found_cells(), recombination_check());
 * output reads it, and output_cells() and output_cells_single_file() also
 * sort cs[] in place before writing (longest-lived cells first), so they
 * receive it without const. Formerly global variables of core/state.c; main()
 * has one, static (about 1.6 MB). Stage 2 of
 * docs/developer/reorganization.md.
 *
 * @ingroup tracking
 */
struct cell_history {
  struct blob *cs[max_cells];
  int n_known;
};
#endif

void free_pixels_from_earlier_time_points(const struct cell_history *);
struct cell_fluorescence;  // measurements/measurements.h
struct cell_shape;         // geometry/geometry.h
struct overlap_map;        // geometry/geometry.h
struct found_cells;        // segmentation/segmentation.h
struct time_background;    // measurements/measurements.h
void update_list_of_found_cells(const struct parameters *,const struct cell_fluorescence *,const struct cell_shape *,struct overlap_map *,const struct found_cells *,struct cell_history *,int,int,int,int);
void next_prev_fl_comparison(const struct images *,const struct cell_shape *,const struct found_cells *);
int recombination_check(const struct images *,struct overlap_map *,struct found_cells *,const struct time_background *,struct cell_history *,int,int,int *,int *,float *);
