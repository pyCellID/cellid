#ifndef _point_
   #define _point_
   #include "point.h"
#endif

int find_cells(struct point ***,struct point ***);
void free_pixels_from_earlier_time_points();
int calculate_fluorescence(void);
int calculate_fluorescence_with_r_info(void);
void add_cell_number_to_the_data(int);
void remove_overlaps(void);
int overlap(struct point *,int,int);
float circumference_squared_over_area(int);
void update_list_of_found_cells(int,int,int);
int output_cells(char *,char *,int *);

//V1.2a
int output_cells_single_file(char *,char *,int *, int);

float integrate_data_along_cell_boundary(struct point *);
int do_segments_intersect(float, float,
                          float, float,
                          float, float,
                          float, float,
                          float *, float *);
void background_level(int);
void internal_structure(int,int);
void next_prev_fl_comparison(void);
void load_global_arrays(int, float *, int *, int, int);
void add_boundary_points_to_data(struct point *);
void add_cell_mask_data(struct point *, int, int, int, int);
void add_points_to_data(struct point *, int);
int recombination_check(int,int,int *,int *,float *);
int  output_individual_cells_to_file(int,char *,
				     float *,
				     int,int,
				     int,int,int,int);

extern int new_phase;

/* Transitional (docs/developer/reorganization.md): definitions of segment.c
 * that code moved to the module folders (src/legacy/, src/fret/,
 * src/corrections/) uses. Each goes to the header of the module that owns it
 * when that module moves. */
#define max_cells 200000
extern int n_found;
extern struct point *interior[], *interior_m2[], *interior_m3[], *interior_p1[];
extern struct point *boundary[], *boundary_m1[], *boundary_m2[], *boundary_m3[], *boundary_p1[];
void point_list_adjust(struct point *,int,int);
void fill_overlap_array_with_point_list_offset(struct point *,int,int);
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
void point_free(struct point *);
void point_list_free(struct point *);
float circumference_of_cell(struct point *);
void update_overlap_value(void);
void fill_overlap_array_with_point_list(struct point *);
