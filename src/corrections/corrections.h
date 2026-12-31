/* Module corrections (docs/developer/reorganization.md): flattening the
 * illumination, aligning images and cells. Joins the former flatten.h and
 * align_image.h. */

#include "cellid.h"  // cellid_status

/* From flatten.h */
enum flatten_action_overwrite {overwrite_image,return_correction_array};
enum flatten_action_xy {x_and_y,x_only,y_only};
enum flatten_action_linear {linear,nonlinear};
float *flatten_image(float *,int,int,
		     enum flatten_action_overwrite,
		     enum flatten_action_xy,
		     enum flatten_action_linear);

/* From align_image.h */
cellid_status align_image(float *,int,int,int);

/* From segment.c */
#include "core/images.h"
struct overlap_map;  // geometry/geometry.h
struct found_cells;  // segmentation/segmentation.h
void align_found_cells_to_fl(const struct images *,struct overlap_map *,struct found_cells *,int);
