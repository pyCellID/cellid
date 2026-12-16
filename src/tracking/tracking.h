/* Module tracking (docs/developer/reorganization.md): following each cell
 * between time points and recombining buds. Declarations moved from
 * segment.h. */

void free_pixels_from_earlier_time_points();
void update_list_of_found_cells(int,int,int);
void next_prev_fl_comparison(void);
int recombination_check(int,int,int *,int *,float *);
