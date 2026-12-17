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
int calculate_fluorescence_with_r_info(const struct images *);
void background_level(const struct images *,int);
void internal_structure(const struct parameters *,const struct images *,int,int);
