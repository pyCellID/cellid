/* Module segmentation (docs/developer/reorganization.md): threshold, finding
 * and splitting cells, overlaps. Declarations moved from segment.h. */

#ifndef _point_
   #define _point_
   #include "point.h"
#endif
#include "core/parameters.h"

int find_cells(const struct parameters *,struct point ***,struct point ***);
void remove_overlaps(void);
