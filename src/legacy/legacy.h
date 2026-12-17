/* Declarations of the functions of module legacy that are not in fit.h or
 * oif.h. Nothing outside src/legacy/ includes this header. */

#ifndef _point_
   #define _point_
   #include "point.h"
#endif

/**
 * @brief Not used. Only declared: its definition is inside commented-out code.
 *
 * @ingroup legacy
 */
void check_mem(void);

/* Declared in segment.h, never defined. */
int calculate_fluorescence(void);
float circumference_squared_over_area(int);
float integrate_data_along_cell_boundary(struct point *);

/* From segment.c and segment.h */
void sort_list_by_fl(struct point *);
struct point *fix_spirals(struct point *);
struct point *clean_up_tails(struct point *);
float area_of_cell(struct point *);
struct point *circularize_points(struct point *, float);
void neighbor_interpolation(int,int,float,float,float *,float *,float *);
int get_median(int,int,int,float *,float *,float *,float *);
int get_median_deviations(int,int,float,float *,float *);
int mark_distance_from_boundary(struct point *, int);
float calculate_volume_cone_old(struct point *);
int get_data_from_text_file(char *);
void all_free(void);
struct found_cells;  // segmentation/segmentation.h
void debug_test(const struct found_cells *,int);

/* From fl_dist.h */
void maximum_contiguous_pixels(float *,int,int,
			       struct point *,
			       int **,int **, int *);
void get_gauss_2d_parameters(float *,int,int,float,
			     struct point *,
			     float *,float *,float *,
			     int **,int **, int *);

/* From nums.h */
int search_data_for_number(int,int*,int*,int,int*,int,int);
