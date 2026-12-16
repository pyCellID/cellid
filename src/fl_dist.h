#ifndef _point_
   #define _point_
   #include "point.h"
#endif
 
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
