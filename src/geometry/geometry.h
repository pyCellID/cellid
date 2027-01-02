/* Module geometry (docs/developer/reorganization.md): contours and lists of
 * points, interior, radii, perimeter, volumes, FFT. Joins the former fft.h,
 * fft_stats.h and the geometry functions declared in segment.c and segment.h. */

#ifndef _point_
   #define _point_
   #include "point.h"
#endif

#include "cellid.h"  // cellid_status
#include "core/limits.h"
#include "core/images.h"

#ifndef CELLID_OVERLAP_MAP_H
#define CELLID_OVERLAP_MAP_H
/**
 * @brief Which pixels belong to the cell or set of cells being compared.
 *
 * One byte per pixel: a pixel is marked when it holds the current mark,
 * overlap_value. update_overlap_value() starts a new set by raising the mark
 * (and reserves over the first time), so the array need not be cleared;
 * fill_overlap_array_with_point_list() marks a cell and overlap() counts how
 * many points of another one are marked. Formerly the global variables over
 * and overlap_value; geometry, segmentation, tracking, measurements and
 * corrections use it, the last four also directly. main() has one; legacy has
 * its own. Stage 2 of docs/developer/reorganization.md; hiding the mark behind
 * functions is planned for stage 3.
 *
 * @ingroup geometry
 */
struct overlap_map {
  unsigned char *over;          /**< one byte per pixel, NULL until reserved */
  unsigned char overlap_value;  /**< the current mark */
  int xmax, ymax;               /**< size of the images, set by load_global_arrays() */
  int over_array_max;           /**< xmax*ymax, the length of over */
};
#endif

#ifndef CELLID_CELL_SHAPE_H
#define CELLID_CELL_SHAPE_H
/**
 * @brief What module geometry measures in each cell of the current image:
 * centre, axes, volumes, perimeter, surface and FFT ratio.
 *
 * One array per measurement, indexed by the cell (0 to n_found-1, the cells
 * found by segmentation): the cell i is the same in every structure of the
 * cells. Only calculate_global_stats_from_interior_and_boundary() writes it;
 * tracking and measurements read it through a pointer to const. Formerly
 * global variables of core/state.c; main() has one, static, because it is
 * large (about 14 MB). Stage 2 of docs/developer/reorganization.md.
 *
 * @ingroup geometry
 */
struct cell_shape {
  float mean_x[max_cells],mean_y[max_cells];

  float fft_stat[max_cells];
  float vol_rotation[max_cells];
  float vol_cone[max_cells];
  float vol_sphere[max_cells];
  float surface_area[max_cells];
  float vol_eff_1[max_cells];
  float vol_eff_2[max_cells];
  float vol_eff_3[max_cells];
  float vol_eff_4[max_cells];
  float vol_eff_5[max_cells];
  float vol_eff_6[max_cells];
  float circumference[max_cells];
  float major_axis1[max_cells],minor_axis1[max_cells];
  float major_axis2[max_cells],minor_axis2[max_cells];
};
#endif

/* From fft.h */
#ifndef _complex_
   #define _complex_
   #include "complex.h"
#endif
struct complex *FFT_1d(struct complex *, int, int);
struct complex *FFT_2d(struct complex *, int, int);

/* From fft_stats.h */
#ifndef _point_
   #define _point_
   #include "point.h"
#endif
cellid_status FFT_of_r_vs_theta(struct point *,struct complex **);
cellid_status FFT_ratio(struct point *,double *);

/* Sizes and the pool of points (point_malloc), moved from segment.c */
#define n_points_r_vs_theta 128
#define n_mem_blocks 1
#define mem_size 10000
struct point_mem{
  struct point p;
  struct point_mem *next;
};
extern struct point_mem *mem_blocks[];
extern struct point_mem *pmem_cur;
extern struct point_mem *pmem_start;
extern int next_block;

/* From segment.h */
int overlap(const struct overlap_map *,struct point *,int,int);
int do_segments_intersect(float, float,
                          float, float,
                          float, float,
                          float, float,
                          float *, float *);
void fill_overlap_array_with_point_list_offset(struct overlap_map *,struct point *,int,int);
void point_list_adjust(struct point *,int,int);
struct point *point_malloc(void);
struct point *find_interior_points(const struct images *,struct point *);
void point_free(struct point *);
void point_list_free(struct point *);
float circumference_of_cell(struct point *);
cellid_status update_overlap_value(struct overlap_map *);
void fill_overlap_array_with_point_list(struct overlap_map *,struct point *);

/* From segment.c */
cellid_status r_vs_theta_from_boundary(struct point*);
struct point *boundary_from_r_vs_theta(void);
cellid_status fill_cos_sin_arrays(void);
void statistics_from_r_vs_theta(int,
				float *,float *,float *,float *,
				float *,float *);
cellid_status calculate_volume(const struct images *,struct point *,struct point *,
		     float *,float *,
		     float *,float *,
		     float *,float *,
		     float *,float *);
float integrate_gaussian_from_0_to_x(float,float);
struct found_cells;  // segmentation/segmentation.h
cellid_status calculate_global_stats_from_interior_and_boundary(const struct images *,struct cell_shape *,struct found_cells *);
