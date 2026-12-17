/* Module tracking (docs/developer/reorganization.md): following each cell
 * between time points and recombining buds. Declarations moved from
 * segment.h. */

#include "core/parameters.h"
#include "core/images.h"

void free_pixels_from_earlier_time_points();
struct cell_fluorescence;  // measurements/measurements.h
struct cell_shape;         // geometry/geometry.h
struct overlap_map;        // geometry/geometry.h
struct found_cells;        // segmentation/segmentation.h
struct time_background;    // measurements/measurements.h
void update_list_of_found_cells(const struct parameters *,const struct cell_fluorescence *,const struct cell_shape *,struct overlap_map *,const struct found_cells *,int,int,int);
void next_prev_fl_comparison(const struct images *,const struct cell_shape *,const struct found_cells *);
int recombination_check(const struct images *,struct overlap_map *,struct found_cells *,const struct time_background *,int,int,int *,int *,float *);
