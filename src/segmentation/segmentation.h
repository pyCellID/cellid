/* Module segmentation (docs/developer/reorganization.md): threshold, finding
 * and splitting cells, overlaps. Declarations moved from segment.h. */

#ifndef _point_
   #define _point_
   #include "point.h"
#endif

int find_cells(struct point ***,struct point ***);
void remove_overlaps(void);
