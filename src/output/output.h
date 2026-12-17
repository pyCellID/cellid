/* Module output (docs/developer/reorganization.md): out_all, masks, PAW,
 * individual cells and annotated images. Joins the former nums.h and the
 * output functions declared in segment.h. */

#ifndef _point_
   #define _point_
   #include "point.h"
#endif
#include "core/parameters.h"
#include "core/images.h"

/* From segment.h */
struct found_cells;      // segmentation/segmentation.h
struct time_background;  // measurements/measurements.h
struct cell_history;     // tracking/tracking.h
void add_cell_number_to_the_data(const struct parameters *,const struct images *,const struct cell_history *,int);
int output_cells(const struct found_cells *,const struct time_background *,struct cell_history *,char *,char *,int *);
//V1.2a
int output_cells_single_file(const struct images *,const struct found_cells *,const struct time_background *,struct cell_history *,char *,char *,int *, int);
void add_boundary_points_to_data(const struct images *,const struct found_cells *,struct point *);
void add_cell_mask_data(const struct parameters *,const struct images *,const struct cell_history *,struct point *, int, int, int, int);
void add_points_to_data(const struct images *,struct point *, int);
int  output_individual_cells_to_file(const struct cell_history *,int,char *,
				     float *,
				     int,int,
				     int,int,int,int);

/* From nums.h */
void add_numbers_to_data(int,int,int, int *, int, int);

/* Transitional (docs/developer/reorganization.md): variable of nums.c that
 * the code moved to src/legacy/legacy.c uses. */
extern char *numbers[];
