/* Module segmentation (docs/developer/reorganization.md): threshold, finding
 * and splitting cells, overlaps. Declarations moved from segment.h. */

#ifndef _point_
   #define _point_
   #include "point.h"
#endif
#include "core/parameters.h"
#include "core/images.h"

struct cell_shape;  // geometry/geometry.h
int find_cells(const struct parameters *,const struct images *,struct cell_shape *,struct point ***,struct point ***);
void remove_overlaps(void);
