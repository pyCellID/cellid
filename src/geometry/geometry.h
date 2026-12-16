/* Module geometry (docs/developer/reorganization.md): contours and lists of
 * points, interior, radii, perimeter, volumes, FFT. Joins the former fft.h,
 * fft_stats.h and the geometry functions declared in segment.c and segment.h. */

#ifndef _point_
   #define _point_
   #include "point.h"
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
struct complex *FFT_of_r_vs_theta(struct point *);
double FFT_ratio(struct point *);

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
extern int over_array_max;

/* From segment.h */
int overlap(struct point *,int,int);
int do_segments_intersect(float, float,
                          float, float,
                          float, float,
                          float, float,
                          float *, float *);
void fill_overlap_array_with_point_list_offset(struct point *,int,int);
void point_list_adjust(struct point *,int,int);
struct point *point_malloc(void);
struct point *find_interior_points(struct point *);
void point_free(struct point *);
void point_list_free(struct point *);
float circumference_of_cell(struct point *);
void update_overlap_value(void);
void fill_overlap_array_with_point_list(struct point *);

/* From segment.c */
void r_vs_theta_from_boundary(struct point*);
struct point *boundary_from_r_vs_theta(void);
void fill_cos_sin_arrays(void);
void statistics_from_r_vs_theta(int,
				float *,float *,float *,float *,
				float *,float *);
int calculate_volume(struct point *,struct point *,
		     float *,float *,
		     float *,float *,
		     float *,float *,
		     float *,float *);
float integrate_gaussian_from_0_to_x(float,float);
void calculate_global_stats_from_interior_and_boundary();
