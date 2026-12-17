/* Module segmentation (docs/developer/reorganization.md): threshold, finding
 * and splitting cells, overlaps. Declarations moved from segment.h. */

#ifndef _point_
   #define _point_
   #include "point.h"
#endif
#include "core/parameters.h"
#include "core/images.h"

struct cell_shape;   // geometry/geometry.h
struct overlap_map;  // geometry/geometry.h
int find_cells(const struct parameters *,const struct images *,struct cell_shape *,struct overlap_map *,struct point ***,struct point ***);
void remove_overlaps(struct overlap_map *);
