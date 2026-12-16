/*

Cell-ID is intended to identify cells in images and to calculate a
number of statistics, including statistics derived from corresponding
fluorescence images.
Copyright (C) 2005 Andrew Gordon

This library is free software; you can redistribute it and/or
modify it under the terms of the GNU Lesser General Public
License as published by the Free Software Foundation; either
version 2.1 of the License, or (at your option) any later version.

This library is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
Lesser General Public License for more details.

You should have received a copy of the GNU Lesser General Public
License along with this library; if not, write to the Free Software
Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA

Andrew Gordon can be contacted at
agordon@molsci.org
Molecular Sciences Institute
2168 Shattuck Ave, 2nd Floor
Berkeley, CA  94704

**********************************************************************
Start-copyright-notice-for-libtiff
Libtiff software is used by Cell-ID for some of the reading in of
TIF image file data and also for creating new TIF files. Libtiff is
available at http://www.remotesensing.org/libtiff/. The libtiff software
was written by Sam Leffler while working for Silicon Graphics and
contains the following copyright notice:

   "Copyright (c) 1988-1997 Sam Leffler
    Copyright (c) 1991-1997 Silicon Graphics, Inc.

    Permission to use, copy, modify, distribute, and sell this software and
    its documentation for any purpose is hereby granted without fee, provided
    that (i) the above copyright notices and this permission notice appear in
    all copies of the software and related documentation, and (ii) the names
    of Sam Leffler and Silicon Graphics may not be used in any advertising or
    publicity relating to the software without the specific, prior written
    permission of Sam Leffler and Silicon Graphics.

    THE SOFTWARE IS PROVIDED "AS-IS" AND WITHOUT WARRANTY OF ANY KIND,
    EXPRESS, IMPLIED OR OTHERWISE, INCLUDING WITHOUT LIMITATION, ANY
    WARRANTY OF MERCHANTABILITY OR FITNESS FOR A PARTICULAR PURPOSE.

    IN NO EVENT SHALL SAM LEFFLER OR SILICON GRAPHICS BE LIABLE FOR
    ANY SPECIAL, INCIDENTAL, INDIRECT OR CONSEQUENTIAL DAMAGES OF ANY KIND,
    OR ANY DAMAGES WHATSOEVER RESULTING FROM LOSS OF USE, DATA OR PROFITS,
    WHETHER OR NOT ADVISED OF THE POSSIBILITY OF DAMAGE, AND ON ANY THEORY OF
    LIABILITY, ARISING OUT OF OR IN CONNECTION WITH THE USE OR PERFORMANCE
    OF THIS SOFTWARE."

End-copyright-notice-for-Libtiff
*********************************************




*/

/*
 * Shared state of Cell-ID (module core, docs/developer/reorganization.md):
 * the global variables that several modules use, moved verbatim from
 * segment.c, and load_global_arrays(), which reserves them. Stage 2 turns
 * them into arguments and structures (the cell, the image, the parameters).
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "state.h"
#include "geometry/geometry.h"

int xmax,ymax;    // Note: made static on contiguous.c
int xmax_ymax;    // Note: these were made static on contiguous.c

// declare locally thsese "extern" variables from header files, because the compiler failed
int nucleus_radii[6];              // from parameters.h - will this help with: cellMagick.so: undefined symbol: nucleus_radii ??
double max_d_over_s_cut;           // from parameters.h
int max_pixels_per_cell;           // from parameters.h
int min_pixels_per_cell;           // from parameters.h
double max_split_d_over_minor;     // from parameters.h
double background_reject_factor;   // from parameters.h
double I_over_U_for_match;         // from parameters.h
int recalculate_internal;          // from image_type.h
int overall_id_offset;             // from image_type.h
int third_image_type;              // from image_type.h
int image_type;                    // from image_type.h - it seems to help and be harmless: https://stackoverflow.com/questions/36040861/multiple-definitions-of-a-global-variable
// end declare locally


//Global Arrays
float *c=NULL;    //Bright field image array
float *fl=NULL;   //Fluorescence image array
float *third_image=NULL;
int *d=NULL;

int *work_array=NULL;

float cut,cut_high,cut_low; //Cuts from gaussian fit to histogram
//of pixels.

//Calculate the mode of the background for each of the time points
float back_pixels[max_time];
float back_pixels_1[max_time];
float back_pixels_2[max_time];

//Use over[] array to record where the cells are for overlap calculation.
//Put it up here so don't have to keep re-allocating the space.  Will
//calloc() space for it below, so it must be initialized to NULL otherwise
//space won't be allocated for it.
unsigned char *over=NULL;
unsigned char overlap_value=0;

//We define a "cell" as a closed set of segments.
//struct point *vacuole[max_cells];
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




//For "local background correction"
struct point *boundary_p5[max_cells];
float back_p5[max_cells];
float pixels_back_p5[max_cells];
float pixels_total_p5[max_cells];
struct point *boundary_phalfminor[max_cells];
float back_phalfminor[max_cells];
float pixels_back_phalfminor[max_cells];
float pixels_total_phalfminor[max_cells];

float mean_x[max_cells],mean_y[max_cells];

float fft_stat[max_cells];
float vol_rotation[max_cells];
float vol_cone[max_cells];
float vol_sphere[max_cells];
float surface_area[max_cells];
float vol_eff_1[max_cells];
float vol_eff_2[max_cells];
float vol_eff_3[max_cells];
float vol_eff_4[max_cells];
float vol_eff_5[max_cells];
float vol_eff_6[max_cells];
float circumference[max_cells];
float major_axis1[max_cells],minor_axis1[max_cells];
float major_axis2[max_cells],minor_axis2[max_cells];
int n_points[max_cells];
float fluorescence[max_cells];
float fluorescence_p1[max_cells];
float fluorescence_m1[max_cells];
float fluorescence_m2[max_cells];
float fluorescence_m3[max_cells];

float vacuole_area[max_cells];
float vacuole_fl[max_cells];
float cell_area[max_cells];
float cell_area_p1[max_cells];
float cell_area_m1[max_cells];
float cell_area_m2[max_cells];
float cell_area_m3[max_cells];
int x_nucl[max_cells];
int y_nucl[max_cells];

float fl_nucleus[max_cells][nucleus_distribution_types];
float area_nucleus[max_cells][nucleus_distribution_types];
float fl_nucleus_from_search[max_cells][nucleus_distribution_types];
int fret_copy_type[max_cells];

int n_found=0;
int n_before_fret_copy=0;
//For connection between bottom and top of split images
int *fret_labels=NULL;

int have_fret_image=0;

struct blob *cs[max_cells];
int n_known=0;

/**
 * @brief Registers an image for the segmentation and measurement functions.
 *
 * Copies the pointer (not the data) into the global array for its role: the
 * bright field (c), the fluorescence (fl) or the third image.
 *
 * @param type     Role of the image.
 * @param v1       Image (floats).
 * @param v2       Label array, when used.
 * @param xmax_in  Width.
 * @param ymax_in  Height.
 *
 * @ingroup core
 */
void load_global_arrays(int type, float *v1, int *v2,int xmax_in, int ymax_in){
  // load_global_arrays() just copies the pointer
  xmax=xmax_in;
  ymax=ymax_in;
  xmax_ymax=xmax*ymax;
  over_array_max=xmax_ymax;
  if (work_array==NULL){
    work_array=(int *)malloc(xmax_ymax*sizeof(int));
  }
  if (over==NULL){
    update_overlap_value(); //Will malloc over() if over==NULL
  }
  if (type==0){
    c=v1;
  }else if (type==1){
    fl=v1;
  }else if (type==2){
    third_image=v1;
  }else if (type==3){
    d=v2;
  }else if (type==4){
    fret_labels=v2;
  }else{
    printf("Unknown global array type in load_global_arrays()\n");
    fflush(stdout);
    exit(9);  // Exit code for an internal error (M18; was 0 until 1.5.0)
  }
}
