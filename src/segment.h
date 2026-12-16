#ifndef _point_
   #define _point_
   #include "point.h"
#endif

int find_cells(struct point ***,struct point ***);
int calculate_fluorescence(void);
void remove_overlaps(void);
int overlap(struct point *,int,int);
float circumference_squared_over_area(int);


float integrate_data_along_cell_boundary(struct point *);
int do_segments_intersect(float, float,
                          float, float,
                          float, float,
                          float, float,
                          float *, float *);
void load_global_arrays(int, float *, int *, int, int);

extern int new_phase;

/* Transitional (docs/developer/reorganization.md): definitions of segment.c
 * that code moved to the module folders (src/legacy/, src/fret/,
 * src/corrections/, src/output/, src/tracking/, src/measurements/) uses. Each goes to the header of the module that owns it
 * when that module moves. */
#define max_cells 200000
extern int n_found;
extern struct point *interior[], *interior_m2[], *interior_m3[], *interior_p1[];
extern struct point *boundary[], *boundary_m1[], *boundary_m2[], *boundary_m3[], *boundary_p1[];
void point_list_adjust(struct point *,int,int);
void fill_overlap_array_with_point_list_offset(struct point *,int,int);
#define fret_offset 1000
extern int *d;
extern int n_known;
extern int have_fret_image;
extern float back_pixels[], back_pixels_1[], back_pixels_2[];
// Declare the cell "blob"
struct blob {
  int index;      //A unique number to label this cell list
  int flag;       //for whatever use
  float x,y;      //mean of interior points to cell
  float a;        //Area of interior of cell
  int n;          //Number of interior pixels to cell
  float fluor;    //Sum of fluorescence from fluorescence picture
  float fluor_p1; //Sum of fluorescence from fluorescene picture
  float fluor_m1; //Sum of fluorescence from fluorescence picture
  float fluor_m2; //Sum of fluorescence from fluorescence picture
  float fluor_m3; //Sum of fluorescence from fluorescence picture
  float area_p1;
  float area_m1;
  float area_m2;
  float area_m3;
  float vacuole_area;
  float vacuole_fl;

  //Some local background stuff
  float back_p5;
  float pixels_back_p5;
  float pixels_total_p5;
  float back_phalfminor;
  float pixels_back_phalfminor;
  float pixels_total_phalfminor;

  int i_time; //Which loop was this found in
  int secs; //Time in seconds, starting at first image.  Time stamp is
  //take from metamorph's tag in the tiff file
  float i_over_u; //Intersection over Union with previous time point
  float fft_stat;
	int x_nucleus, y_nucleus; //V1.4.5
  float area_nucleus1;
  float area_nucleus2;
  float area_nucleus3;
  float area_nucleus4;
  float area_nucleus5;
  float area_nucleus6;
  float area_nucleus7;
  float area_nucleus8;
  float fl_nucleus1;
  float fl_nucleus2;
  float fl_nucleus3;
  float fl_nucleus4;
  float fl_nucleus5;
  float fl_nucleus6;
  float fl_nucleus7;
  float fl_nucleus8;
  float fl_nucleus_from_search1;
  float fl_nucleus_from_search2;
  float fl_nucleus_from_search3;
  float fl_nucleus_from_search4;
  float fl_nucleus_from_search5;
  float fl_nucleus_from_search6;
  float fl_nucleus_from_search7;
  float fl_nucleus_from_search8;

  //Some variables for the measure of the comparison of the current
  //fluorescence with the previous image.
  float pos_sig_mean_x;
  float pos_sig_mean_y;
  float pos_sig_mean_r;
  float pos_sig_rms_r;
  float neg_sig_mean_x;
  float neg_sig_mean_y;
  float neg_sig_mean_r;
  float neg_sig_rms_r;

  float vol_rotation;
  float vol_cone;
  float vol_sphere;
  float surface_area;
  float vol_eff_1;
  float vol_eff_2;
  float vol_eff_3;
  float vol_eff_4;
  float vol_eff_5;
  float vol_eff_6;
  float circumference;
  float major_axis_length1;
  float minor_axis_length1;
  float major_axis_length2;
  float minor_axis_length2;

  struct point *boundary;
  struct point *interior;
  struct blob *next;
  struct blob *prev;
};
extern struct blob *cs[];
#define max_time 50000
#define nucleus_distribution_types 6
extern float area_nucleus[][nucleus_distribution_types];
extern float fl_nucleus[][nucleus_distribution_types];
extern float fl_nucleus_from_search[][nucleus_distribution_types];
extern float back_p5[], back_phalfminor[], cell_area[], cell_area_m1[];
extern float cell_area_m2[], cell_area_m3[], cell_area_p1[], circumference[];
extern float fft_stat[], fluorescence[], fluorescence_m1[];
extern float fluorescence_m2[], fluorescence_m3[], fluorescence_p1[];
extern float major_axis1[], major_axis2[], mean_x[], mean_y[], minor_axis1[];
extern float minor_axis2[], pixels_back_p5[], pixels_back_phalfminor[];
extern float pixels_total_p5[], pixels_total_phalfminor[], surface_area[];
extern float vacuole_area[], vacuole_fl[], vol_cone[], vol_eff_1[];
extern float vol_eff_2[], vol_eff_3[], vol_eff_4[], vol_eff_5[], vol_eff_6[];
extern float vol_rotation[], vol_sphere[];
extern int fret_copy_type[], n_points[], x_nucl[], y_nucl[];
extern int n_before_fret_copy;
#define nbins_for_cut_calculation 1000
extern struct point *boundary_p5[], *boundary_phalfminor[];
extern int *fret_labels;
extern float *third_image;
struct point_mem{
  struct point p;
  struct point_mem *next;
};
extern float *c;
extern float *fl;
extern int xmax,ymax;
extern int xmax_ymax;
extern unsigned char *over;
extern unsigned char overlap_value;
extern struct point_mem *mem_blocks[];
extern struct point_mem *pmem_cur;
extern struct point_mem *pmem_start;
extern int next_block;
extern struct point *interior_m1[];
struct point *point_malloc(void);
struct point *find_interior_points(struct point *);
void point_free(struct point *);
void point_list_free(struct point *);
float circumference_of_cell(struct point *);
void update_overlap_value(void);
void fill_overlap_array_with_point_list(struct point *);
