#include "cellid.h"
#ifndef _point_
   #define _point_
   #include "point.h"
#endif

cellid_status find_split_regions(float *, int, int, int **);
void calculate_split_offset(int *,float *,
			    float *,float *,float *,float *,int, int);
cellid_status copy_cell_for_split_regions(struct point *,int,struct point **);
extern float fret_mx,fret_my,fret_bx,fret_by;
