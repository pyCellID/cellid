/* Module tracking (docs/developer/reorganization.md): following each cell
 * between time points and recombining buds. Declarations moved from
 * segment.h. */

#include "core/parameters.h"
#include "core/images.h"

void free_pixels_from_earlier_time_points();
struct cell_fluorescence;  // measurements/measurements.h
void update_list_of_found_cells(const struct parameters *,const struct cell_fluorescence *,int,int,int);
void next_prev_fl_comparison(const struct images *);
int recombination_check(const struct images *,int,int,int *,int *,float *);
