/* Module measurements (docs/developer/reorganization.md): fluorescence,
 * annuli, nucleus, vacuole and background. Joins the former fl_dist.h and
 * the measurement functions declared in segment.h. */

/* From fl_dist.h */
#ifndef _point_
   #define _point_
   #include "point.h"
#endif
#include "core/parameters.h"
#include "core/images.h"
#include "core/limits.h"

/**
 * @brief What module measurements measures in each cell of the current image:
 * fluorescence, areas, nucleus, vacuole and local background.
 *
 * One array per measurement, indexed by the cell (0 to n_found-1, the cells
 * found by segmentation): the cell i is the same in every structure of the
 * cells. Only measurements writes it; tracking copies it into the cells'
 * records (struct blob) through a pointer to const. Formerly global variables
 * of core/state.c; main() has one, static, because it is large (about 30 MB).
 * Stage 2 of docs/developer/reorganization.md.
 *
 * @ingroup measurements
 */
struct cell_fluorescence {
  //For "local background correction"
  float back_p5[max_cells];
  float pixels_back_p5[max_cells];
  float pixels_total_p5[max_cells];
  float back_phalfminor[max_cells];
  float pixels_back_phalfminor[max_cells];
  float pixels_total_phalfminor[max_cells];

  float fluorescence[max_cells];
  float fluorescence_p1[max_cells];
  float fluorescence_m1[max_cells];
  float fluorescence_m2[max_cells];
  float fluorescence_m3[max_cells];

  float vacuole_area[max_cells];
  float vacuole_fl[max_cells];
  float cell_area[max_cells];
  float cell_area_p1[max_cells];
  float cell_area_m1[max_cells];
  float cell_area_m2[max_cells];
  float cell_area_m3[max_cells];
  int x_nucl[max_cells];
  int y_nucl[max_cells];

  float fl_nucleus[max_cells][nucleus_distribution_types];
  float area_nucleus[max_cells][nucleus_distribution_types];
  float fl_nucleus_from_search[max_cells][nucleus_distribution_types];
};

/**
 * @brief The background of each time point: the mode of the pixels outside
 * the cells, written by background_level() (f.bg in the output tables).
 *
 * Indexed by the time point, not by the cell; _1 and _2 are the two halves
 * of a FRET split image. Only measurements writes it; output and tracking
 * read it through a pointer to const. Formerly global variables of
 * core/state.c; main() has one, static (about 600 kB). Stage 2 of
 * docs/developer/reorganization.md.
 *
 * @ingroup measurements
 */
struct time_background {
  //Calculate the mode of the background for each of the time points
  float back_pixels[max_time];
  float back_pixels_1[max_time];
  float back_pixels_2[max_time];
};

void maximum_pixels_within_fixed_radius(float *,int,int,
					struct point *,float,
					int **,int **, int *,struct point **);
void find_vacuole(struct point *, float *,int,int, int **,int **,int *);

/* Transitional (docs/developer/reorganization.md): variables of fl_dist.c
 * that the code moved to src/legacy/legacy.c uses. */
extern int *work;
extern int work_xmax;
extern int work_ymax;
extern int list_x[];
extern int list_y[];
extern int label_cur;

/* From segment.h */
struct overlap_map;  // geometry/geometry.h
struct found_cells;  // segmentation/segmentation.h
int calculate_fluorescence_with_r_info(const struct images *,struct cell_fluorescence *,struct overlap_map *,const struct found_cells *);
void background_level(const struct images *,struct overlap_map *,const struct found_cells *,struct time_background *,int);
struct cell_shape;  // geometry/geometry.h
void internal_structure(const struct parameters *,const struct images *,struct cell_fluorescence *,const struct cell_shape *,const struct found_cells *,int *,int,int);
