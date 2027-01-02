/* Module segmentation (docs/developer/reorganization.md): threshold, finding
 * and splitting cells, overlaps. Declarations moved from segment.h. */

#ifndef _point_
   #define _point_
   #include "point.h"
#endif
#include "core/parameters.h"
#include "core/images.h"
#include "core/limits.h"

#ifndef CELLID_FOUND_CELLS_H
#define CELLID_FOUND_CELLS_H
/**
 * @brief The cells found in the current image: their contours and counts.
 *
 * Indexed by the cell, 0 to n_found-1: the cell i is the same in every
 * structure of the cells (struct cell_shape, struct cell_fluorescence).
 * Segmentation creates them in each image (find_cells(), remove_overlaps());
 * geometry adds the rings (_p1, _m1..._m3, _p5, _phalfminor), corrections
 * moves the contours and tracking joins cells when recombining; the other
 * functions read it through a pointer to const. Formerly global variables of
 * core/state.c; main() has one, static, because it is large (about 20 MB).
 * Stage 2 of docs/developer/reorganization.md.
 *
 * @ingroup segmentation
 */
struct found_cells {
  //We define a "cell" as a closed set of segments.
  struct point *boundary[max_cells];
  struct point *interior[max_cells];
  struct point *boundary_p1[max_cells];
  struct point *interior_p1[max_cells];
  struct point *boundary_m1[max_cells];
  struct point *interior_m1[max_cells];
  struct point *boundary_m2[max_cells];
  struct point *interior_m2[max_cells];
  struct point *boundary_m3[max_cells];
  struct point *interior_m3[max_cells];
  //For "local background correction" (the values are in struct cell_fluorescence)
  struct point *boundary_p5[max_cells];
  struct point *boundary_phalfminor[max_cells];
  int n_points[max_cells];
  int fret_copy_type[max_cells];

  int n_found;
  int n_before_fret_copy;
  int have_fret_image;  //0 until the first call to find_cells() (design doc, "Cells, FRET")
};
#endif

struct cell_shape;   // geometry/geometry.h
struct overlap_map;  // geometry/geometry.h
cellid_status find_cells(const struct parameters *,const struct images *,struct cell_shape *,struct overlap_map *,struct found_cells *,double,double,struct point ***,struct point ***,int *);
void remove_overlaps(struct overlap_map *,struct found_cells *);
