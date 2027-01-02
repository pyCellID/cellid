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
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <zlib.h>

#include "io/io.h"
#include "core/state.h"
#include "segmentation.h"
#include "tracking/tracking.h"
#include "output/output.h"
#include "geometry/geometry.h"
#include "core/parameters.h"
#include "fret/fret.h"
#include "regions/regions.h"
#include "measurements/measurements.h"
#include "corrections/corrections.h"

#include <inttypes.h>  // Include this header for PRIiPTR

#define pi 3.1415926535
#define twopi 2.0*3.1415926535
// #define I_over_U_for_match 0.2--> now in parameters.txt
#define isect_max 1000
//#define min_pixels_per_cell 75
#define min_pixels_per_cell_hard 100

#define ccd_floor 128.0
#define ccd_floorp1 129.0


void calculate_cut(const struct parameters *,const struct images *,const struct found_cells *);
float mid; //Cuts from gaussian fit to histogram
//of pixels. cut, cut_high and cut_low are static: only this file uses them.
static float cut,cut_high,cut_low;
//Scratch array of find_cells() and make_boundary_list(), one int per pixel,
//reserved on first use. Private: geometry has its own (formerly one global).
static int *work_array=NULL;
float max_d_over_s(struct point *, struct point **, struct point **);


float smallest_circumference;


//Pointers to save the pixels which constitute the largest background.
//These pixels will be used to calculate the background level in the
//fluorescence image, and they'll be calculated from the BF image.
unsigned short int *pixels_for_background_x=NULL;
unsigned short int *pixels_for_background_y=NULL;
int n_pixels_for_background;

//Make maximum overlap_value the maximum for a signed short (ie,
// 7fff, ie, assume 2-bytes.  This should be by far large enough
//since at most it needs to be larger than the number of cells found
//in any given image (0x7fff=32767). (On the other hand, an
//unsigned char (max=255) would probably be too small sometimes.)
#define overlap_value_max 254

float med_fl[max_cells];
float mad_fl[max_cells];
float mcd_fl[max_cells];
float mcd_rms_fl[max_cells];

//Some variables for the pixel-by-pixel comparison of current
//image to the previous



int pixel_list[max_cells];
#define lower_fret_region 1
#define higher_fret_region 2
int fret_region_use;


#define n_fft_max 100

#define max_offsets 1000
int nucleus_offset_x[max_offsets];
int nucleus_offset_y[max_offsets];
int nucleus_n_offset=0;



struct point *make_boundary_list(const struct images *,int,int,int);
int neighboring_points(const struct images *,int, int, int);

//For my own data allocation system
//#define n_mem_blocks 1000
//Not using anymore (as of 5/22/03) so just make it 1

/*************************************************************/
/**
 * @brief copy_cell_for_split_regions(), ending Cell-ID with exit code 9 on
 * error, as it did until 1.6.0.
 *
 * Transitional: find_cells() cannot return a status yet; it will in stage 2
 * of docs/developer/reorganization.md, and this function will go.
 *
 * @ingroup segmentation
 */
static struct point *copy_cell_or_exit(struct point *p_in, int flag){
  struct point *p_out;
  if (copy_cell_for_split_regions(p_in,flag,&p_out)!=CELLID_OK){
    exit(9);  // Exit code for an internal error (M18; was 0 until 1.5.0)
  }
  return p_out;
}

/*************************************************************/
/**
 * @brief Finds the cut of a deconvolved image (image_type
 *        metamorph_deconvolution): raises cut_low in steps and keeps the cut
 *        with most very small regions and the one with the best ratio of
 *        regions the size of a cell to very small ones; cut_high is their mean.
 *
 * Sets the file's cut_low and cut_high, as calculate_cut() does for bright
 * fields. Until 1.6.0 this was part of find_cells().
 *
 * @param parameters The parameters (image_type).
 * @param images     The arrays of the images (its brightest pixel bounds the
 *                   search).
 * @param csearch    The contiguous search of find_cells(), used over the whole
 *                   image.
 *
 * The search stops one step past the brightest pixel; if no very small region
 * was found at any cut, the cut is NaN and the image gives no cells, with a
 * warning (B47). If no region had the size of a cell, cut_high is the cut with
 * most very small regions (B50).
 * @ingroup segmentation
 */
static void deconvolution_cut(const struct parameters *parameters,const struct images *images,struct contiguous_search *csearch){
  int i;
  float tmp1,tmp2,r,r_max;
  int have_tmp2=0;  //tmp2 is set only when some region has the size of a cell (B50)
  float c_max;      //The brightest pixel: past it the regions no longer change (B47)
  int n_small,n_norm,n_small_max;
  float cut_step;
  int n_contiguous;

  //Deconvolution case, calculate cut differently
  //We're going to vary the low cut and keep track of the number of very
  //small contiguous regions and the number of normal ones.  We're going to
  //find the cut values that maximize the number of very small ones and then
  //maximizes  the ratio of the small to normal ones.  (The number of small
  //grows as  the giant background regions start to break up.)  The number
  //of normal ones starts to decline as we cut into the good regions.
  cut_step=10.0;
  cut_low=0.5;
  cut_high=1.0e30;
  n_small_max=0;
  r_max=0.0;
  //The background are the points between cut_low and cut_high
  csearch->cut_behavior=cut_between;
  (csearch->p)=NULL; //No point list means loop over entire array
  c_max=images->c[0];
  for(i=1;i<images->xmax_ymax;i++){
    if(images->c[i]>c_max) c_max=images->c[i];
  }

decon_start:

  csearch->cut_low=cut_low;
  csearch->cut_high=cut_high;
  do_contiguous_search(csearch);
  //Now search results
  n_small=0;
  n_norm=0;
  for(i=0;i<(csearch->n_lists_found);i++){
    n_contiguous=(csearch->npoints_in_list)[i];
    if((n_contiguous>150)&&(n_contiguous<1000)){
	      n_norm++;
    }else if((n_contiguous>0)&&(n_contiguous<20)){
	      n_small++;
    }
  }
  printf("For cut_low=%e nsmall=%i, nnorm=%i.\n",
	   cut_low,n_small,n_norm);fflush(stdout);
  if (n_small>n_small_max){
    tmp1=cut_low;
    n_small_max=n_small;
    r_max=0.0; //don't consider max ratio until after we find the n_small max
  } else if (n_small>0){
    r=((float)n_norm)/((float)n_small);
    if (r>r_max){
	      tmp2=cut_low;
	      have_tmp2=1;
	      r_max=r;
    }
  }else{
    r=-1.0;
  }

  if ((r>=r_max)||(n_small>=n_small_max)){
    if (cut_low<=c_max){  //One step past the brightest pixel at most (B47)
      cut_low+=cut_step;
      goto decon_start;
    }
  }

  if (n_small_max==0){  //No very small region at any cut: nothing to choose the cut from (B47)
    printf("Warning: this deconvolved image has no very small regions (under 20 "
           "pixels) at any cut, so its cut cannot be chosen: no cells are found "
           "in it.\n");
    fflush(stdout);
    cut_low=NAN;  //find_cells() then finds no cells, as for bright fields (B18)
    cut_high=NAN;
    return;
  }

  if (have_tmp2==1){
    cut_high=(tmp1+tmp2)/2.0;
  }else{
    cut_high=tmp1;  //No region had the size of a cell (B50)
  }
  cut_low=cut_high+5.0;
  printf("Decon cut values are low=%e and high=%e\n",cut_low,cut_high);
}

/*************************************************************/
/**
 * @brief Finds the cut of an image of objects on a hexagonal grid (image_type
 *        hexagonal_grid): keeps the six strongest frequencies of its Fourier
 *        transform, replaces the image with the inverse transform, shifted so
 *        that it is never below 0, and puts cut_high at 0.4 of its range.
 *
 * Changes images->c. Sets the file's cut_low and cut_high, as calculate_cut()
 * does for bright fields. find_cells() checks nothing: segment_bright_field()
 * has checked that the image is square with a side that is a power of 2 (B44).
 * Until 1.6.0 this was part of find_cells().
 *
 * @param images The arrays of the images (c[] is transformed in place).
 * @ingroup segmentation
 */
static void hexagonal_grid_cut(const struct images *images){
  int i,j,k,l;
  int n_fft_cur;
  int n_fft;
  int i_fft[n_fft_max];
  int j_fft[n_fft_max];
  double re_fft[n_fft_max];
  double im_fft[n_fft_max];
  struct complex *fft_in=NULL;
  struct complex *fft_out=NULL;
  double dtmp;
  double max1,cur_max;
  double min1;
  float tmp1;


  //We have a giant hexagonal grid.  Use a fourier transform to pick
  //it out.

  free(fft_in);
  free(fft_out);
  fft_in=(struct complex *)malloc(images->xmax_ymax*sizeof(struct complex));
  for(k=0;k<images->xmax_ymax;k++){  // was i<, a typo (B44)
    fft_in[k].r=(double)(images->c[k]);
    fft_in[k].i=0.0;
  }

  fft_out=FFT_2d(fft_in,images->xmax,1);

  //Find top six locations
  max1=1.0e50;
  cur_max=-1.0;
  n_fft=6;
  n_fft_cur=0;
  l=0;
  while(l<n_fft){
    for(i=0;i<images->xmax;i++){
	      for(j=0;j<images->ymax;j++){
	        if((i==0)&&(j==0)) continue;  //Skip the 0-frequency part.
	        k=(j*images->xmax+i);
	        dtmp=(fft_out[k].r)*(fft_out[k].r)+(fft_out[k].i)*(fft_out[k].i);
	        if(dtmp>=max1) continue;
	        if(dtmp>cur_max){
	          cur_max=dtmp;
	          i_fft[n_fft_cur]=i;
	          j_fft[n_fft_cur]=j;
	          re_fft[n_fft_cur]=fft_out[k].r;
	          im_fft[n_fft_cur]=fft_out[k].i;
	        }
	      }
    }
    max1=cur_max;
    cur_max=-1.0;
    n_fft_cur++;

    l++;
  }
  n_fft=n_fft_cur;

  //Zero everything but the top n_fft points
  for(k=0;k<(images->xmax_ymax);k++){
    fft_in[k].r=0.0;
    fft_in[k].i=0.0;
  }
  for(l=0;l<n_fft;l++){
    i=i_fft[l];
    j=j_fft[l];
    k=(j*images->xmax+i);
    fft_in[k].r=re_fft[l];
    fft_in[k].i=im_fft[l];
    printf("(%i,%i)=(%e,%e)\n",i,j,fft_in[k].r,fft_in[k].i);
  }

  free(fft_out); //To prevent memory leak
  fft_out=FFT_2d(fft_in,images->xmax,-1);

  //Now reset c[] to be the real part of the fixed image.
  max1=-1.0e50;
  min1=1.0e50;
  for(i=0;i<images->xmax;i++){
    for(j=0;j<images->ymax;j++){
	      k=(j*images->xmax+i);
	      dtmp=fft_out[k].r;
	      images->c[k]=(float)(dtmp);
	      if(dtmp>max1) max1=dtmp;
	      if(dtmp<min1) min1=dtmp;
    }
  }
  //Subtract off minimum so c[] is always >=0
  tmp1=(float)min1;
  for(i=0;i<images->xmax_ymax;i++){
	    images->c[i]-=tmp1;
  }

  cut_high=0.4*((float)(max1-min1));
  cut_low=cut_high+5.0;
  printf("Cut=%e\n",cut_high); fflush(stdout);
  printf("Cut-max=%e, Cut-min=%e\n",max1,min1); fflush(stdout);  //Only this branch sets them (B39)
  free(fft_in);   //Both were lost at every bright field (B51)
  free(fft_out);
}

/*************************************************************/
/**
 * @brief Removes the cells cut by a zero border of a deconvolved image: walks
 *        rings from the edge inwards, marking the zero pixels as cell_in, and
 *        removes every cell_in pixel connected to the corner (0,0).
 *
 * The border of a deconvolved image may be set to 0; without this step the
 * "half-cells" cut by it would be found. The rings stop at the first point
 * where their four sides are not zero. Until 1.6.0 this was part of
 * find_cells().
 *
 * @param images  The arrays of the images: reads c[], changes d[].
 * @param csearch The contiguous search of find_cells(), already set to search
 *                d[] by labels.
 * @ingroup segmentation
 */
static void remove_zero_border(const struct images *images,struct contiguous_search *csearch){
  int i,j,k,l,u;
  int jy; //The bottom row of a ring (B52)
  int list_cur;
  int n_contiguous;
  int *clist_x;
  int *clist_y;


  for(k=0;(k<images->xmax)&&(k<images->ymax);k++){
    j=images->xmax-1-k;   //The right column of the ring
    jy=images->ymax-1-k;  //Its bottom row: rings of the image, not of a square of side xmax (B52)
    for(i=k;(i<=j)||(i<=jy);i++){ //Proceed around border in decreasing rectangles
	      l=0;
	      if (i<=jy){ //Rows of the left and right columns
	        u=(i*images->xmax+k);
	        if (images->c[u]<0.5){
	          images->d[u]=cell_in;
	        }else{
	          l++; //count how many of the four cases failed.
	        }
	        u=(i*images->xmax+j);
	        if (images->c[u]<0.5){
	          images->d[u]=cell_in;
	        }else{
	          l++; //count how many of the four cases failed.
	        }
	      }
	      if (i<=j){  //Columns of the top and bottom rows
	        u=(k*images->xmax+i);
	        if (images->c[u]<0.5){
	          images->d[u]=cell_in;
	        }else{
	          l++; //count how many of the four cases failed.
	        }
	        u=(jy*images->xmax+i);
	        if (images->c[u]<0.5){
	          images->d[u]=cell_in;
	        }else{
	          l++; //count how many of the four cases failed.
	        }
	      }
	      if (l==4){ //All four are non-zero
	        goto done_square_loop; //Stop at first zero pixel
	      }
    }
  }

  done_square_loop:

  if (k>0) {
    //Find all contiguous "cell_in" pixels starting in this border region.
    (csearch->p)=point_malloc();
    (csearch->p)->i=0;
    (csearch->p)->j=0;
    (csearch->p)->prev=NULL;
    (csearch->p)->next=NULL;
    (csearch->label_value)=cell_in;
    (csearch->label_value)=cell_in;
    do_contiguous_search(csearch);
    //Remove all of found pixels since they overlap the border.
    //printf("n,k=%i,%i\n",list_cur,n_contiguous);
    if ((csearch->n_lists_found)>0){
	     list_cur=(csearch->list_start)[0];
	     n_contiguous=(csearch->npoints_in_list)[0];
	     clist_x=(csearch->list_found_x);
	     clist_y=(csearch->list_found_y);
	     for(k=list_cur;k<(list_cur+n_contiguous);k++){
	       images->d[(clist_y[k]*images->xmax)+(clist_x[k])]=pixel_removed;
	     }
    }
    point_free(csearch->p);
  }
}

/*************************************************************/
/**
 * @brief Sorts the background regions of a bright field: the large ones (more
 *        than max_size pixels) are removed from the image, and the small ones
 *        become inside of cells (cell_in), since inside cells has some noise.
 *
 * For bright field, confocal transmission and FRET images. Until 1.6.0 this
 * was part of find_cells().
 *
 * @param images   The arrays of the images: changes d[].
 * @param csearch  The contiguous search of find_cells().
 * @param max_size The largest background region that becomes cell_in.
 * @ingroup segmentation
 */
static void remove_background_regions(const struct images *images,struct contiguous_search *csearch,int max_size){
  int i,k;
  int list_cur;
  int n_contiguous;
  int *clist_x;
  int *clist_y;


  //Change background groups that are too small to cell_in

  (csearch->p)=NULL; //Use entire array
  (csearch->cut_behavior)=equal_to_labels;
  (csearch->label_array)=images->d;
  (csearch->label_value)=cell_out;
  do_contiguous_search(csearch);
  (clist_x)=(csearch->list_found_x);
  (clist_y)=(csearch->list_found_y);
  for(i=0;i<(csearch->n_lists_found);i++){
    n_contiguous=(csearch->npoints_in_list)[i];
    list_cur=(csearch->list_start)[i];
    if(n_contiguous>max_size){ //These guys are solidly background, so
	                               //remove them from image
	    //First check if they're so big that we should average their
	    //fluorescence level to get the background.
	    //if (n_contiguous>n_pixels_for_background){ //Save for below
	    //  free(pixels_for_background_x);
	    //  free(pixels_for_background_y);
	    //  pixels_for_background_x=(unsigned short int *)
	    //    malloc(n_contiguous*sizeof(unsigned short int));
	    //  pixels_for_background_y=(unsigned short int *)
	    //    malloc(n_contiguous*sizeof(unsigned short int));
	    //  n_pixels_for_background=0;
	    //  for(k=list_cur;k<(list_cur+n_contiguous);k++){
	    //    pixels_for_background_x[n_pixels_for_background]=clist_x[k];
	    //    pixels_for_background_y[n_pixels_for_background]=clist_y[k];
	    //    n_pixels_for_background++;
	    //  }
      //}
	      //Now remove these pixels
	      for(k=list_cur;k<(list_cur+n_contiguous);k++){
	        images->d[(clist_y[k]*images->xmax)+(clist_x[k])]=pixel_removed;
	      }
    }else{ //Otherwise set them to cell_in to correct interior of
	           //cells for background
      for(k=list_cur;k<(list_cur+n_contiguous);k++){
	        images->d[(clist_y[k]*images->xmax)+(clist_x[k])]=cell_in;
      }
    }
  }
}

/*************************************************************/
/**
 * @brief Traces the contour of each labelled region and keeps it as a cell,
 *        unless the contour touches the edge of the image or, with a FRET
 *        image, has a neighbour outside the half in use (fret_region_use).
 *
 * The regions are those labelled 100+i in d[]; pixel_list[i] is where the
 * pixels of region i start in clist_x and clist_y. Until 1.6.0 this was part
 * of find_cells().
 *
 * @param images     The arrays of the images (d[] and, with FRET, fret_labels).
 * @param cells      Where the contours kept are added (boundary, n_found).
 * @param pixel_list Where each region starts in clist_x and clist_y.
 * @param n_cells    The number of regions.
 * @param clist_x    The x of the pixels of the regions.
 * @param clist_y    The y of the pixels of the regions.
 * @ingroup segmentation
 */
static void trace_cell_contours(const struct images *images,struct found_cells *cells,const int *pixel_list,int n_cells,const int *clist_x,const int *clist_y){
  int i,j,u;
  struct point *p;
  struct point *ptmp;
  struct point *ptmp2;


  //Treat each contiguous list of white cells as a potential cell.
  //We have the start of each location in the clist_x,clist_y arrays
  //in pixel_list[n_cells].  Now take each blob and make a border.
  //Set work_array[] to 0 since make_boundary_list() uses it.
  if (work_array==NULL){
    work_array=(int *)malloc(images->xmax_ymax*sizeof(int));
  }
  memset(work_array,0,(images->xmax_ymax)*sizeof(int));

  for(i=0;i<n_cells;i++){
    j=pixel_list[i];
    p=make_boundary_list(images,clist_x[j],clist_y[j],100+i);

    //Remove cells that have a border point on edge of image
    j=0;
    for(ptmp=p;ptmp!=NULL;ptmp=ptmp->next){
      if((ptmp->i==0)||(ptmp->i==(images->xmax-1))||(ptmp->j==0)||(ptmp->j==(images->ymax-1))){
	      j=1;
	      break;
      }
      //Do same for the split image edges
      if(cells->have_fret_image==1){
	      u=((ptmp->j)+1)*images->xmax+(ptmp->i);
	      if (u>=images->xmax_ymax){
	        j=1;
	        break;
	      }else{
	        if (images->fret_labels[u]!=fret_region_use){
	          j=1;
	          break;
	        }
	      }
	      u=((ptmp->j)-1)*images->xmax+(ptmp->i);
	      if (u<0){
	        j=1;
	        break;
	      }else{
	        if (images->fret_labels[u]!=fret_region_use){
	          j=1;
	          break;
	        }
	      }
	      u=(ptmp->j)*images->xmax+((ptmp->i)+1);
	      if (u>=images->xmax_ymax){
	        j=1;
	        break;
	      }else{
	        if (images->fret_labels[u]!=fret_region_use){
	          j=1;
	          break;
	        }
	      }
	      u=(ptmp->j)*images->xmax+((ptmp->i)-1);
	      if (u<0){
	        j=1;
	        break;
	      }else{
	        if (images->fret_labels[u]!=fret_region_use){
	          j=1;
	          break;
	        }
	      }
      }
    }

    if(j==0){
      if(p!=NULL){
	      cells->boundary[cells->n_found]=p;
	      cells->n_found++;
      }
    }else{ //free points
      for(ptmp=p;ptmp!=NULL;ptmp=ptmp2){
	      ptmp2=ptmp->next;
	      point_free(ptmp);
      }
    }

  }
}

/*************************************************************/
/**
 * @brief Splits the cells that look pinched: when the largest ratio of the
 *        distance between two points of a contour to the length along it
 *        (max_d_over_s()) is above max_d_over_s_cut, the contour is cut there
 *        into two cells, unless the cut would be long against the minor axis
 *        of either part. Removes contours too short to measure.
 *
 * Until 1.6.0 this was part of find_cells().
 *
 * @param cells                  The cells found: their contours may be
 *                               split, removed or added (boundary, n_found).
 * @param max_d_over_s_cut       Above it, a cell is split.
 * @param max_split_d_over_minor A split is undone when the cut is at least
 *                               this long against a minor axis.
 * @ingroup segmentation
 */
static void split_pinched_cells(struct found_cells *cells,double max_d_over_s_cut,double max_split_d_over_minor){
  int i;
  float tmp;
  float minor_s0,major_s0,minor_s1,major_s1;
  int di_split,dj_split;
  struct point *p;
  struct point *s0;
  struct point *s1;


  //Calculate maximum of s/d where s is length along circumference
  //and d is distance between any two points.  If this is very high, it
  //means cell is pinched and we probably should split it into two cells.
  for(i=0;i<cells->n_found;i++){
    tmp=max_d_over_s(cells->boundary[i],&s0,&s1);
    if(tmp<=0.0){ //Remove the points entirely (this happens if
      //circumference is too small)
      point_list_free(cells->boundary[i]);
      cells->boundary[i]=cells->boundary[cells->n_found-1]; //Put last in list here
      cells->n_found--;
      i--; //Check this point again
    }else if(tmp>max_d_over_s_cut){
      //s0 and s1 point to the two points for whom d/s is maximum
      //Split the boundary at this point and make two new cells
      //s0 is the earlier in the list and s1 the later
      //To make the split, first remove the NULL at the end of the list
      //and the NULL at the beginning of the list
      for(p=cells->boundary[i];(p->next)!=NULL;p=p->next) ;
      p->next=cells->boundary[i]; //p is end of the list
      cells->boundary[i]->prev=p; //boundary[i] is beginning

      //Put NULL's at the end of the new lists
      (s0->prev)->next=NULL;
      (s1->prev)->next=NULL;
      //And the beginnings also
      s0->prev=NULL;
      s1->prev=NULL;

      //Pause here to check that we really want to split this cell.
      //compare the distance between the two points we're going to
      //split it at, with the minor axis of the two new cells.
      r_vs_theta_from_boundary(s0);
      statistics_from_r_vs_theta(0,&tmp,&major_s0,&minor_s0,
				 &tmp,&tmp,&tmp);
      r_vs_theta_from_boundary(s1);
      statistics_from_r_vs_theta(0,&tmp,&major_s1,&minor_s1,
				 &tmp,&tmp,&tmp);
      di_split=((s0->i)-(s1->i));
      dj_split=((s0->j)-(s1->j));
      tmp=((float)sqrt((double)(di_split*di_split+dj_split*dj_split)));
      if (
	      ((tmp/minor_s0)<max_split_d_over_minor)&&
	      ((tmp/minor_s1)<max_split_d_over_minor)){

        //Go ahead with split
	      cells->boundary[i]=s0; //Overwrite current position with first cell
	      cells->boundary[cells->n_found]=s1; //Put second at the end of the list
	      cells->n_found++;
	      i--;                  //Repeat the check on the first cell
      }else{
	      //printf("Undoing split: %i (%e,%e,%e)\n",i,tmp,minor_s0,minor_s1); // mask_mod: comente esto que tiraba mensajes a lo pavote

	      //Undo the mess we made above. (Recombine the two cells)
	      for(p=s0;(p->next)!=NULL;p=(p->next)) ; //End of s0
	      //Heal the split here
	      (p->next)=s1;
	      (s1->prev)=p;
	      cells->boundary[i]=s0; //Doesn't matter where we start it
      }
    }
  }
}

/*************************************************************/
/**
 * @brief With "fret bf_bottom_only" or "bf_top_only", copies every cell found
 *        in its half to the other half; the copies are marked as copies
 *        (fret_copy_type 1).
 *
 * Until 1.6.0 this was part of find_cells().
 *
 * @param parameters The parameters (image_type).
 * @param images     The arrays of the images (find_interior_points()).
 * @param cells      The cells found: the copies are added after them
 *                   (n_before_fret_copy, boundary, interior, n_points,
 *                   fret_copy_type, n_found).
 * @ingroup segmentation
 */
static void copy_cells_to_other_half(const struct parameters *parameters,const struct images *images,struct found_cells *cells){
  int i;
  int n_p;
  struct point *p;


  //Only half the image has data
  //For this case, we simply copy all the cells we found
  //in the bottom or top part of the image to the opposte part.

  //Run over all the found boundaries and make a copy of
  //them in the upper image, and increment n_found.
  //Note that boundary[i] is such that the first n_before_fret_copy
  //are for id<fret_offset, and the fret_offset+ cells are all
  //labeled _after_ the id<fret_offset cells.
  cells->n_before_fret_copy=cells->n_found;
  for(i=0;i<cells->n_before_fret_copy;i++){
    if (parameters->image_type==fret_bf_bottom_only){ //bottom to top
	cells->boundary[cells->n_found]=copy_cell_or_exit(cells->boundary[i],0);
    }else{ //top to bottom
	cells->boundary[cells->n_found]=copy_cell_or_exit(cells->boundary[i],1);
    }
    cells->interior[cells->n_found]=find_interior_points(images,cells->boundary[cells->n_found]);
    //Number of interior points might be slightly different than
    //n_points[i].
    n_p=0;
    for(p=cells->interior[cells->n_found];p!=NULL;p=(p->next))n_p++;
    cells->n_points[cells->n_found]=n_p;

    cells->fret_copy_type[i]=0; //0 means not a copy
    cells->fret_copy_type[cells->n_found]=1; //1 means is a copy

    cells->n_found++; //Just made a copy
  }
}

/*************************************************************/
/**
 * @brief Finds the cell of the upper FRET half that best matches the lower
 *        cell i: marks cell i, shifted by the offset between the halves
 *        (fret_bx, fret_mx, fret_by, fret_my), in the overlap map, and keeps
 *        the upper cell with the largest intersection over union.
 *
 * The fit of the offset and the matching of the halves used two copies of
 * this search until 1.6.0.
 *
 * @param images         The arrays of the images (their size).
 * @param map            The overlap map; cell i is marked in it.
 * @param cells          The cells found; the upper ones start at
 *                       n_before_fret_copy+i.
 * @param i              The lower cell.
 * @param best_I_over_U  Where the largest intersection over union is stored
 *                       (-9999 if there is no upper cell to compare).
 * @return The upper cell of that largest intersection over union, or -1.
 * @ingroup segmentation
 */
static int best_match_in_upper_half(const struct images *images,struct overlap_map *map,const struct found_cells *cells,int i,float *best_I_over_U){
  int j,k,u;
  int ix,iy;
  int isection,uon;
  int fret_offx,fret_offy;
  float tmp;
  float I_over_U,I_over_U_max;
  struct point *p;


  //Fill the overlap array in its upper region with cell data from
  //the lower region so can check for lower/upper overlaps.
  update_overlap_value(map);
  for(p=cells->interior[i];p!=NULL;p=(p->next)){
    tmp=((float)(p->i));
    fret_offx=((int)(fret_bx+fret_mx*tmp+0.5));
    fret_offy=((int)(fret_by+fret_my*tmp+0.5));
    ix=(p->i)+fret_offx; //Note it may not be in image!
    iy=(p->j)+fret_offy;
    if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
      u=(iy*images->xmax+ix);
      map->over[u]=map->overlap_value;
    }
  }
  //Now find best overlap of all the higher cells (note above we can't
  //just do overlap(interior[j],0,joffset) since the offset from
  //bottom to the top isn't just a constant.
  k=-1;
  I_over_U_max=-9999.0;
  for(j=(cells->n_before_fret_copy+i);j<cells->n_found;j++){
    isection=overlap(map,cells->interior[j],0,0);//Compare jth with ith point
    uon=cells->n_points[i]+cells->n_points[j]-isection; //union of points
    if (uon>0){ //just in case
      I_over_U=((float)isection)/((float)uon);
    }else{
      I_over_U=1.0;
    }
    if (I_over_U>I_over_U_max){
      I_over_U_max=I_over_U;
      k=j;
    }
  }
  *best_I_over_U=I_over_U_max;
  return k;
}

/*************************************************************/
/**
 * @brief Fits again the offset between the FRET halves (fret_mx, fret_bx,
 *        fret_my, fret_by) from the cells that match: for each match, the
 *        vector from the centre of the lower cell to the centre of the upper
 *        one, fitted as a straight line of the x of the lower cell.
 *
 * Keeps the offset it had when a matched cell has two pixels or fewer, or
 * there are three matches or fewer. Until 1.6.0 this was part of find_cells(),
 * where those cases jumped past it with goto skip_new_offset_function.
 *
 * @param parameters The parameters (I_over_U_for_match).
 * @param images     The arrays of the images (best_match_in_upper_half()).
 * @param map        The overlap map (best_match_in_upper_half()).
 * @param cells      The cells found in both halves.
 * @ingroup segmentation
 */
static void fit_fret_offset(const struct parameters *parameters,const struct images *images,struct overlap_map *map,const struct found_cells *cells){
  int i,k;
  int recalc_fret_offsets_loop;
  float I_over_U_max;
  float tmp1,tmp2;
  float tmp_x,tmp_y,tmp;
  float sum1_xy,sum_xx,sum_x,sum1_y,sum_n;
  float sum2_xy,sum2_y;
  struct point *p;


  for(recalc_fret_offsets_loop=0;recalc_fret_offsets_loop<1;
	recalc_fret_offsets_loop++){
    //First find all the matches and then use those to re-define
    //fret_bx,fret_mx, etc. The do it again.
    //(added 10/22/03)
    sum1_xy=0.0;sum_xx=0.0;sum_x=0.0;sum1_y=0.0;sum_n=0.0;
    sum2_xy=0.0;sum2_y=0.0;
    //Loop over all found lower cells
    for(i=0;i<cells->n_before_fret_copy;i++){
	k=best_match_in_upper_half(images,map,cells,i,&I_over_U_max);
	if(I_over_U_max>=parameters->I_over_U_for_match){ //Found a match
	  //Make dx and dy from the means of the two cells.
	  //(Unfortunately haven't calculated that yet, so waste time
	  //calculating again here)
	  tmp1=0.0;
	  tmp2=0.0;
	  tmp_x=0.0;
	  tmp_y=0.0;
	  tmp=0.0;
	  for(p=cells->interior[i];p!=NULL;p=(p->next)){
	    tmp1+=((float)(p->i));
	    tmp2+=((float)(p->j));
	    tmp+=1.0;
	  }
	  if (tmp<=2.0){
	    return;  //Was a goto to the end of this block
	  }
	  tmp1/=tmp;
	  tmp2/=tmp;
	  tmp=0.0;
	  for(p=cells->interior[k];p!=NULL;p=(p->next)){
	    tmp_x+=((float)(p->i));
	    tmp_y+=((float)(p->j));
	    tmp+=1.0;
	  }
	  if (tmp<=2.0){
	    return;  //Was a goto to the end of this block
	  }
	  tmp_x/=tmp;
	  tmp_y/=tmp;

	  //Accumulate dx,dy statistics to calculate new slope
	  //and intercept from these.
	  tmp_x-=tmp1;
	  tmp_y-=tmp2; //Vector from lower to upper region
	  //For fitting del(x)=mx+b and del(y)=mx+b
	  sum1_xy+=(tmp_x*tmp1);
	  sum1_y+=(tmp_x);
	  sum2_xy+=(tmp_y*tmp1);
	  sum2_y+=(tmp_y);
	  sum_xx+=(tmp1*tmp1);
	  sum_x+=(tmp1);
	  sum_n+=1.0;
	}
    }
    //Now use the sum's to calculate a new linear fit to the matching
    //found cells.
    if (sum_n<=3.0){
	return;  //Was a goto to the end of this block
    }
    sum1_xy/=sum_n;
    sum1_y/=sum_n;
    sum2_xy/=sum_n;
    sum2_y/=sum_n;
    sum_xx/=sum_n;
    sum_x/=sum_n;

    tmp=sum_xx-sum_x*sum_x;
    if (tmp>0.0){
	printf("----->%e %e ",fret_mx,fret_bx);
	fret_mx=(sum1_xy-sum_x*sum1_y)/tmp;
	fret_bx=(-sum1_xy*sum_x+sum1_y*sum_xx)/tmp;
	printf("----->%e %e\n",fret_mx,fret_bx);
	printf("----->%e %e ",fret_my,fret_by);
	fret_my=(sum2_xy-sum_x*sum2_y)/tmp;
	fret_by=(-sum2_xy*sum_x+sum2_y*sum_xx)/tmp;
	printf("----->%e %e\n",fret_my,fret_by);
    }
  }
  fflush(stdout);
}

/*************************************************************/
/**
 * @brief Matches each lower FRET cell with an upper one and puts the match at
 *        index i+n_before_fret_copy. Without a good match: when the two cells
 *        overlap, the smaller is replaced by a copy of the larger; when nothing
 *        overlaps, a cell under min_pixels_per_cell_hard is removed and a
 *        larger one gets a copy in the upper half. Copies are marked
 *        (fret_copy_type 1), matched cells are not.
 *
 * Until 1.6.0 this was part of find_cells().
 *
 * @param parameters The parameters (I_over_U_for_match).
 * @param images     The arrays of the images.
 * @param map        The overlap map (best_match_in_upper_half()).
 * @param cells      The cells found in both halves: re-arranged, copied and
 *                   removed in place (n_before_fret_copy, n_found).
 * @ingroup segmentation
 */
static void match_fret_halves(const struct parameters *parameters,const struct images *images,struct overlap_map *map,struct found_cells *cells){
  int i,j,k,ix;
  int n_p;
  float I_over_U_max;
  struct point *p;
  struct point *ptmp;
  struct point *ptmp2;


  //Loop over all found lower cells
  for(i=0;i<cells->n_before_fret_copy;i++){
    k=best_match_in_upper_half(images,map,cells,i,&I_over_U_max);
    if (I_over_U_max<parameters->I_over_U_for_match){ //No good match

	if (I_over_U_max>0.0){
	  //We're going to delete the smaller of the two cells, and then
	  //copy the better one onto it with copy_cell_...()
	  //j will be the cell we delete and then overwrite below:
	  if (cells->n_points[i]<cells->n_points[k]){
	    j=i;
	  }else{
	    j=k;
	  }
	  //Free the points for cell j
	  point_list_free(cells->interior[j]);
	  point_list_free(cells->boundary[j]);
	}else{ //If I_over_U_max==0.0 (or is -9999.0 which can happen if
	  //there aren't any upper cells), then we didn't find anything
	  //at all. In this case, make a new cell for the upper region
	  //and copy the lower onto it,
	  //but first do an extra quality cut since maybe the cell
	  //wasn't found in the upper region because it's a bad cell
	  if (cells->n_points[i]<min_pixels_per_cell_hard){ //Remove the cell
	    point_list_free(cells->interior[i]);
	    point_list_free(cells->boundary[i]);
	    //Overwrite this point (note we haven't yet looked for
	    //a match at n_before_fret_copy-1)
	    if (i<(cells->n_before_fret_copy-1)){
	      cells->boundary[i]=cells->boundary[cells->n_before_fret_copy-1];
	      cells->interior[i]=cells->interior[cells->n_before_fret_copy-1];
	      cells->n_points[i]=cells->n_points[cells->n_before_fret_copy-1];
	      cells->fret_copy_type[i]=cells->fret_copy_type[cells->n_before_fret_copy-1];
	    }
	    cells->n_before_fret_copy--;
	    //Move all the upper region points down by 1 since
	    //they should all be offset from i by n_before_fret_copy, but
	    //we just decremented n_before_fret_copy;
	    for(j=cells->n_before_fret_copy;j<(cells->n_found-1);j++){
	      cells->boundary[j]=cells->boundary[j+1];
	      cells->interior[j]=cells->interior[j+1];
	      cells->n_points[j]=cells->n_points[j+1];
	      cells->fret_copy_type[j]=cells->fret_copy_type[j+1];
	    }
	    cells->n_found--;
	    i--; //Must check the current value of i in loop
	    continue; //Don't do anything more for cell number i
	  }else{ //no match at all, but large enough to consider a cell
	    j=cells->n_found; //Will be a new cell
	    k=cells->n_found; //Best match to the cell for below
	    cells->n_found++;
	  }
	}
	if (j>=cells->n_before_fret_copy){
	  //The cell copy will be from i (which is lower) to j (which
	  //is upper)
	  cells->boundary[j]=copy_cell_or_exit(cells->boundary[i],0);
	  cells->fret_copy_type[i]=0; //This cell was the original
	  cells->fret_copy_type[j]=1; //This cell was a copy.
	}else{
	  //The cell copy will be from k (not i) (which is upper) to
	  //j (which is lower)
	  cells->boundary[j]=copy_cell_or_exit(cells->boundary[k],1);
	  cells->fret_copy_type[k]=0; //This cell was the original
	  cells->fret_copy_type[j]=1; //This cell was a copy.
	}
	cells->interior[j]=find_interior_points(images,cells->boundary[j]);
	//Number of interior points might be slightly different than
	//n_points[i or k].
	n_p=0;
	for(p=cells->interior[j];p!=NULL;p=(p->next))n_p++;
	cells->n_points[j]=n_p;
    }else{
	//We have a good match between lower and upper (i and k)
	//Mark both cells as non-copies. Below we'll re-arrange
	//the upper-cell location so it's offset by n_before_fret_copy
	//from the lower.
	cells->fret_copy_type[i]=0;
	cells->fret_copy_type[k]=0;
    }

    //End of check of if we don't have a match. If we're here then
    //either we have a match, or we didn't have one, but made one
    //by copying a cell and setting k appropriately.
    //Now make it so indices are such that
    //j=i+n_before_fret_copy (for both cases that we have a match
    //and that we don't have a match, but that we copied the one
    //regions's cell onto the others.
    j=i+cells->n_before_fret_copy;
    ptmp=cells->boundary[k];
    ptmp2=cells->interior[k];
    n_p=cells->n_points[k];
    ix=cells->fret_copy_type[k];
    cells->boundary[k]=cells->boundary[j];
    cells->interior[k]=cells->interior[j];
    cells->n_points[k]=cells->n_points[j];
    cells->fret_copy_type[k]=cells->fret_copy_type[j];
    cells->boundary[j]=ptmp;
    cells->interior[j]=ptmp2;
    cells->n_points[j]=n_p;
    cells->fret_copy_type[j]=ix;
  }
}

/*************************************************************/
/**
 * @brief Handles the upper FRET cells left without a match after
 *        match_fret_halves(): one under min_pixels_per_cell_hard is removed;
 *        a larger one gets a copy in the lower half (fret_copy_type 1), which
 *        keeps each upper cell at index i+n_before_fret_copy of its lower one.
 *
 * Until 1.6.0 this was part of find_cells().
 *
 * @param images The arrays of the images (find_interior_points()).
 * @param cells  The cells found in both halves: changed in place
 *               (n_before_fret_copy, n_found).
 * @ingroup segmentation
 */
static void add_unmatched_upper_cells(const struct images *images,struct found_cells *cells){
  int i,j;
  int n_p;
  struct point *p;


  //We're now done the loop over matching the lower cells to the upper.
  //For each of the lower cells we started with, we either matched it
  //to an upper (by deleting upper and copying in some cases) or
  //added a new upper cell. In either case, we now have that the number
  //of upper cells is >= number of lower cells.
  //The excess (unmatched) upper cells all show up between
  //(n_before_fret_copy*2) and n_found since n_before_fret_copy is the
  //number of lower cells and each of those now has a match whose index
  //is i+n_before_fret_copy.
  for(i=(2*cells->n_before_fret_copy);i<cells->n_found;i++){
    //looping over unmatched upper cells
    //Do an extra quality cut since maybe the cell
    //wasn't found in the lower region because it's a bad cell
    if (cells->n_points[i]<min_pixels_per_cell_hard){ //Remove the cell

	point_list_free(cells->interior[i]);
	point_list_free(cells->boundary[i]);

	//Overwrite this point (note we haven't yet looked for
	//a match at n_found-1) with last point
	cells->boundary[i]=cells->boundary[cells->n_found-1];
	cells->interior[i]=cells->interior[cells->n_found-1];
	cells->n_points[i]=cells->n_points[cells->n_found-1];
	cells->fret_copy_type[i]=cells->fret_copy_type[cells->n_found-1];
	i--;
	cells->n_found--;
    }else{ //We're going to consider current a good cell and add a copy
	//to the lower regions
	//First move all the upper cells up one to make space for new
	//lower cell
	for (j=(cells->n_found-1);j>=cells->n_before_fret_copy;j--){
	  cells->boundary[j+1]=cells->boundary[j];
	  cells->interior[j+1]=cells->interior[j];
	  cells->n_points[j+1]=cells->n_points[j];
	  cells->fret_copy_type[j+1]=cells->fret_copy_type[j];
	}
	i++; //Must increment since we moved all cells up one
	//Put the new lower cell at the location n_before_fret_copy
	j=cells->n_before_fret_copy;
	cells->boundary[j]=copy_cell_or_exit(cells->boundary[i],1);
	cells->interior[j]=find_interior_points(images,cells->boundary[j]);
	cells->fret_copy_type[i]=0; //This cell is the original
	cells->fret_copy_type[j]=1; //This cell is a copy
	//Number of interior points might be slightly different than
	//n_points[i].
	n_p=0;
	for(p=cells->interior[j];p!=NULL;p=(p->next))n_p++;
	cells->n_points[j]=n_p;
	cells->n_before_fret_copy++;
	cells->n_found++;
	//Note that we moved all the upper cells up one index, so
	//they should still all be correctly offset from the lower
	//cells since we just incremented n_before_fret_copy
    }
  }
}

/*************************************************************/
/**
 * @brief Finds the cells in one region of the image: the whole image, or the
 *        half of a FRET image given by fret_region_use. Calculates the cut for
 *        the image type, classifies the pixels, removes border and background
 *        regions, labels the regions, traces and splits their contours,
 *        removes bad and overlapping cells. The cells are added to cells
 *        after the n_before_fret_copy already found.
 *
 * With "fret bf_bottom_and_top" it is called twice, for the lower and then
 * the upper half. Until 1.6.0 this was the body of find_cells() that
 * goto fret_loop repeated; the regions were then numbered on from those of
 * the first pass (n_cells was not reset), and the second pass traced again,
 * for nothing, the regions of the first (C106).
 *
 * @param parameters             The parameters.
 * @param images                 The arrays of the images.
 * @param map                    The overlap map (remove_overlaps()).
 * @param cells                  The cells found.
 * @param csearch                The contiguous search of find_cells(), set up
 *                               on the images.
 * @param max_d_over_s_cut       The cut of split_pinched_cells().
 * @param max_split_d_over_minor The other cut of split_pinched_cells().
 * @return CELLID_OK, or CELLID_ERR_INTERNAL if the circularity of a cell
 *         could not reserve its memory (FFT_ratio(); until 1.6.0 the cell
 *         was removed, B54).
 * @ingroup segmentation
 */
static cellid_status find_cells_in_region(const struct parameters *parameters,const struct images *images,struct overlap_map *map,struct found_cells *cells,struct contiguous_search *csearch,double max_d_over_s_cut,double max_split_d_over_minor){
  int i,k;
  int n_p;
  float tmp;
  double fft_ratio;
  struct point *p;
  int n_cells=0;  //Regions of this call (C106)
  int max_size;
  int smallest_white_area=75;
  int *clist_x;
  int *clist_y;
  int n_contiguous=0;
  int list_cur=0;


  if (cells->have_fret_image==1){
    if (fret_region_use==lower_fret_region){
      printf("Searching lower part of split BF image for cells.\n");
    }else{
      printf("Searching higher part of split BF image for cells.\n");
    }
  }

  //Calculate cut to put on the data for the searching
  if((parameters->image_type==bright_field)||(parameters->image_type==confocal_transmission)
                               ||(cells->have_fret_image==1)){
    calculate_cut(parameters,images,cells);
    smallest_white_area=75;
    smallest_circumference=(float)sqrt(((double)smallest_white_area)/3.14159)
      *2.0*3.14159;
  }else if(parameters->image_type==metamorph_deconvolution){
    deconvolution_cut(parameters,images,csearch);

    //V1.2a TODO hard coded!
    smallest_white_area=75;
    smallest_circumference=(float)sqrt(((double)smallest_white_area)/3.14159)
      *2.0*3.14159;

  }else if(parameters->image_type==hexagonal_grid){
    hexagonal_grid_cut(images);
    smallest_white_area=0;
    smallest_circumference=0.0;
    max_d_over_s_cut=6.0e30; //Remove cut basically

  }else if(parameters->image_type==membrane_tagged_fl){
    //Nothing yet....
    //TODO
  } //end of cut calculation for different image types

  printf("BF-cut-low=%e, BF-cut-high=%e\n",cut_low,cut_high); fflush(stdout);
  if(((!isfinite(cut_low))||(!isfinite(cut_high)))&&
     (parameters->image_type!=metamorph_deconvolution)){  //deconvolution_cut() says why (B47)
    //The image is skipped as before 1.5.1, but no longer silently (B18).
    printf("Warning: the thresholds of this bright-field image are not finite "
           "(a black image, or a very bright and nearly uniform one?): no cells "
           "are found in it.\n");
    fflush(stdout);
  }
  //Now, the cells are surrounded by a dark region and inside the cells is
  //higher than the background. Divide the pixels into high pixels, low
  //pixels and middle pixels (background).
  for(i=0;i<images->xmax_ymax;i++){
    if(images->c[i]>cut_high){      //inside cells
      images->d[i]=cell_in;
    }else if(images->c[i]>cut_low){ //background
      images->d[i]=cell_out;
    }else{
      images->d[i]=cell_border;
    }
  }

  //Change the behavior of the contiguous search to use the
  //integer array d[]

  (csearch->label_array)=images->d;
  (csearch->cut_behavior)=equal_to_labels;
  (csearch->p)=NULL; //No point list means use entire image

  //If we have a deconvolution image then the border regions might be set
  //to 0.  If this is the case, then we don't want "half-cells" that get
  //cut off by the border region.  To prevent the program from picking them
  //up, we set the border regions to be "cell_in" and then find all the
  //contiguous pixels starting at a point in the border, and then removing
  //all of those from the image.  This will pick up the cells that are partly
  //in the border region and then remove them.
  if((parameters->image_type==bright_field)||(parameters->image_type==confocal_transmission)
                               ||(cells->have_fret_image==1)){
    //V1.2a TODO hard coded!
    max_size=1000; //Normal case, inside cells has some noise, use this
    //to set some noise regions to be "inside cells"
  }else if(parameters->image_type==metamorph_deconvolution){ //deconvolution case
    max_size=1000;

    remove_zero_border(images,csearch);

  }else{
    max_size=100000;
  }


  if ((parameters->image_type==bright_field)||(parameters->image_type==confocal_transmission)
                                ||(cells->have_fret_image==1)){
    remove_background_regions(images,csearch,max_size);
  }

  //Change cell_border groups that are too small to cell_in
  if(parameters->image_type!=hexagonal_grid){

    (csearch->p)=NULL; //Use entire array
    (csearch->cut_behavior)=equal_to_labels;
    (csearch->label_array)=images->d;
    (csearch->label_value)=cell_border;
    do_contiguous_search(csearch);
    (clist_x)=(csearch->list_found_x);
    (clist_y)=(csearch->list_found_y);
    for(i=0;i<(csearch->n_lists_found);i++){
      n_contiguous=(csearch->npoints_in_list)[i];
      list_cur=(csearch->list_start)[i];
      if(n_contiguous<50){ //Set them to cell_in
	      for(k=list_cur;k<(list_cur+n_contiguous);k++){
	        images->d[(clist_y[k]*images->xmax)+(clist_x[k])]=cell_in;
	      }
      }
    }

  }


  //Remove groups of white that are too small, and give the others
  //their own label
  (csearch->p)=NULL; //Use entire array
  (csearch->cut_behavior)=equal_to_labels;
  (csearch->label_array)=images->d;
  (csearch->label_value)=cell_in;
  do_contiguous_search(csearch);
  (clist_x)=(csearch->list_found_x);
  (clist_y)=(csearch->list_found_y);
  for(i=0;i<(csearch->n_lists_found);i++){
    n_contiguous=(csearch->npoints_in_list)[i];
    list_cur=(csearch->list_start)[i];
    if(n_contiguous<smallest_white_area){ //Remove points
      for(k=list_cur;k<(list_cur+n_contiguous);k++){
	      images->d[(clist_y[k]*images->xmax)+(clist_x[k])]=pixel_removed;
      }
    }else{ //Save these guys with their own label
      n_p=100+n_cells;
      for(k=list_cur;k<(list_cur+n_contiguous);k++){
	      images->d[(clist_y[k]*images->xmax)+(clist_x[k])]=n_p;
      }
      pixel_list[n_cells]=list_cur;
      n_cells++;
    }
  }

  trace_cell_contours(images,cells,pixel_list,n_cells,clist_x,clist_y);

  split_pinched_cells(cells,max_d_over_s_cut,max_split_d_over_minor);

  //Check for bad fft's. (Note that I calculate fft again below.
  //The reason is that when I remove the cells I have to remove all
  //the global arrays associated with them. (I really should have all
  //of those compacted into a structure.) But if I remove them here,
  //I don't have to do that since no data has yet been calculated.
  for(i=0;i<cells->n_found;i++){
    if(FFT_ratio(cells->boundary[i],&fft_ratio)!=CELLID_OK){
      return CELLID_ERR_INTERNAL; //Out of memory: not a bad fft (B54)
    }
    tmp=(float)fft_ratio;
    if(tmp<=0.0){ //Remove the points entirely (this happens
      //if can't get a good calculation of fft. It implies
      //cells are convex I think. In the data it looks to happen
      //for spurious cells that look like "halos" around other cells.)
      point_list_free(cells->boundary[i]);
      cells->boundary[i]=cells->boundary[cells->n_found-1]; //Put last in list here
      cells->n_found--;
      i--; //Check this point again
    }
  }


  //Calculate interior of each of these and remove cells that
  //overlap too much (We have to calculate interior[] lists up here
  //since remove_overlaps() uses them. It also uses the number of points
  //in the array n_points[], so we have to calculate that here also.
  for(i=cells->n_before_fret_copy;i<cells->n_found;i++){
    cells->interior[i]=find_interior_points(images,cells->boundary[i]);
    n_p=0;
    for(p=cells->interior[i];p!=NULL;p=(p->next))n_p++;
    //Remove cells that are too large or too small
    if ((n_p>parameters->max_pixels_per_cell)||(n_p<parameters->min_pixels_per_cell)){
      //Free all points
      point_list_free(cells->interior[i]);
      point_list_free(cells->boundary[i]);
      cells->boundary[i]=cells->boundary[cells->n_found-1];
      cells->n_found--;
      i--; //Check i again
    }else{
      cells->n_points[i]=n_p;
    }
  }

  remove_overlaps(map,cells);
  return CELLID_OK;
}

/*************************************************************/
/**
 * @brief Finds the cells in the current bright-field image (global array c).
 *
 * 1. Bright field only: subtracts the illumination plane, in place
 *    (flatten_image(), C17).
 * 2. Thresholds with calculate_cut(): pixels above cut_high are cell interior,
 *    below cut_low cell border, the rest background (C10). The deconvolution
 *    type searches its threshold instead (see the user guide).
 * 3. Cleans the classes with do_contiguous_search() and hard-coded sizes:
 *    background regions over 1000 pixels are background, border regions under
 *    50 become interior, interior regions under 75 are dropped (C12).
 * 4. Traces each contour (make_boundary_list(), C20) and drops cells touching
 *    the image edge (C13).
 * 5. Splits pinched regions (max_d_over_s(); P04) and drops cells whose
 *    circularity cannot be computed (FFT_ratio() <= 0, C15).
 * 6. Fills each contour (find_interior_points()), applies
 *    min/max_pixels_per_cell to the interior (P07), removes overlaps
 *    (remove_overlaps()) and computes the shape statistics
 *    (calculate_global_stats_from_interior_and_boundary()).
 *
 * Removed cells are replaced by the last one in the arrays, so cell numbers
 * depend on internal details (C16).
 *
 * @param parameters The parameters (read only, core/parameters.h).
 * @param max_d_over_s_cut Cut of this image (main() picks the _t0 value for
 *        the first one); a copy: hexagonal_grid sets it to 6e30 here only.
 * @param max_split_d_over_minor Cut of this image, chosen the same way.
 * @param boundary_out Receives the array of contours (linked lists of points).
 * @param interior_out Receives the array of interiors.
 * @param n_found_out  Receives the number of cells found (until 1.6.0, the
 *                     value returned).
 * @return CELLID_OK, or CELLID_ERR_INTERNAL if memory could not be reserved
 *         for the circularity (B54), the radii or the volumes of a cell;
 *         then the outputs are not written.
 *
 * @par Columns of out_all
 * num.pix: the pixels of each interior (n_points[]), the number the size
 * limits are checked against (C38).
 *
 * @ingroup segmentation
 */
cellid_status find_cells(const struct parameters *parameters,const struct images *images,struct cell_shape *shape,struct overlap_map *map,struct found_cells *cells,double max_d_over_s_cut,double max_split_d_over_minor,struct point ***boundary_out,struct point ***interior_out,int *n_found_out){

  int i;

  //double theta,ctheta,stheta;
  //int n_norm_max;






  struct contiguous_search *csearch;
  struct contiguous_search csearch_memory;

  //For connection between bottom and top of split images

  static int first=1;

  //float *ftmp;
  //float laplace[]=
  //  {
  //    0.0, 0.0, -1.0, 0.0, 0.0,
  //    0.0, -1.0, -2.0, -1.0, 0.0,
  //    -1.0, -2.0, 16.0, -2.0, -1.0,
  //    0.0, -1.0, -2.0, -1.0, 0.0,
  //    0.0, 0.0, -1.0, 0.0, 0.0
  //  };
  //int laplace_lims;
  //int laplace_size=5;
  //int ux,uy;
  //int jlim;
  //double r_dot_x,r_dot_y;
  //double rmax,rmin;

  int u;

  if (first==1){
    first=0;
    //Do some initialiations here even though it's not
    //strictly necessary. (Note that in C external and
    //static variables are supposed to be initialized to
    //0, but 1) 0 isn't necessarily NULL for pointers, although
    //in reality it probably always is, and 2) I may want
    //to make these boundary, interior, etc variables non-global
    //at some point, and weird crashes might ensue.
    for(u=0;u<max_cells;u++){
      cells->boundary[u]=NULL;
      cells->interior[u]=NULL;
      cells->boundary_p1[u]=NULL;
      cells->interior_p1[u]=NULL;
      cells->boundary_m1[u]=NULL;
      cells->interior_m1[u]=NULL;
      cells->boundary_m2[u]=NULL;
      cells->interior_m2[u]=NULL;
      cells->boundary_m3[u]=NULL;
      cells->interior_m3[u]=NULL;
      cells->boundary_p5[u]=NULL;
      cells->boundary_phalfminor[u]=NULL;
    }
  }

  *boundary_out=NULL; //to default to
  *interior_out=NULL;

  csearch=(&csearch_memory);
  //Define some arrays for the contiguous searching.
  (csearch->data_array)=images->c;
  (csearch->label_array)=images->d;
  (csearch->xmax)=images->xmax;
  (csearch->ymax)=images->ymax;

  n_pixels_for_background=0;


  if (parameters->image_type==bright_field){
    flatten_image(images->c,images->xmax,images->ymax,overwrite_image,x_and_y,linear);
  }
  if ((parameters->image_type==fret_bf_bottom_only)||
      (parameters->image_type==fret_bf_top_only)||
      (parameters->image_type==fret_bf_bottom_and_top)){

    cells->have_fret_image=1;
    //x-projection only
    flatten_image(images->c,images->xmax,images->ymax,overwrite_image,x_only,nonlinear);
  }

  //Which region of BF to use. (If we're doing bottom and top, then
  //start with bottom.)
  fret_region_use=lower_fret_region;
  if (parameters->image_type==fret_bf_top_only){
    fret_region_use=higher_fret_region;
  }


  if (cells->have_fret_image==1){

    if(images->fret_labels==NULL){
      printf("Haven't calculated upper and lower regions from");
      printf("fluorescence image (while removing edge points).\n");
      fflush(stdout);
      exit(9);  // Exit code for an internal error (M18; was 0 until 1.5.0)
    }
    //Calculate offset from bottom to top of image
    fret_mx=0.0; //Starting values passed in
    fret_my=0.0;
    fret_bx=0.0;
    fret_by=-(float)(images->ymax/2);
    if (parameters->image_type!=fret_bf_bottom_and_top){
      calculate_split_offset(images->fret_labels,
			     images->fl,
			     &fret_mx,
			     &fret_bx,
			     &fret_my,
			     &fret_by,
			     images->xmax,images->ymax);
    }else{
      calculate_split_offset(images->fret_labels,
			     //c,
			     images->fl,
			     &fret_mx,
			     &fret_bx,
			     &fret_my,
			     &fret_by,
			     images->xmax,images->ymax);
    }

  }

  cells->n_found=0;

  for(i=0;i<max_cells;i++){
    //fret_copy_type[] will be used to flag whether the cells we
    //end up with were found in the image, or were copied from the
    //lower or upper region to the opposite region.
    //0==>original, 1==>a copy.
    //Set to -999 here just to make sure that it gets set for every id.
    //(We'll check it below, not being set is bad.)
    cells->fret_copy_type[i]=-999;
  }

  cells->n_before_fret_copy=0;

  //Set a marker for doing fret_region_use=lower_ and then higher_fret_region
  //(Note n_found will continue to be incremented on second pass.
  if(find_cells_in_region(parameters,images,map,cells,csearch,max_d_over_s_cut,max_split_d_over_minor)!=CELLID_OK){  //The whole image, or the lower FRET half
    return CELLID_ERR_INTERNAL;  //Out of memory (B54)
  }

  //Take care of FRET stuff comparing bottom and top, etc.
  if ((parameters->image_type==fret_bf_bottom_only)||
      (parameters->image_type==fret_bf_top_only)){
    copy_cells_to_other_half(parameters,images,cells);
  }else if (parameters->image_type==fret_bf_bottom_and_top){
    //Continue fret split image stuff if we're searching both top and
    //bottom separately for cells
    fret_region_use=higher_fret_region;
    cells->n_before_fret_copy=cells->n_found; //To mark how many already found
    printf("Number new cells found in lower region: %i\n",cells->n_found);
    if(find_cells_in_region(parameters,images,map,cells,csearch,max_d_over_s_cut,max_split_d_over_minor)!=CELLID_OK){  //The upper half (until 1.6.0, goto fret_loop)
      return CELLID_ERR_INTERNAL;  //Out of memory (B54)
    }
    //If we're here then we've already done two passes. We re-sort the
    //cells so that the bottom and top cells match. Ie, for the cells
    //0<=i<n_before_copy, the match should be cell i+n_before_fret_copy.
    //This will mark the cells as matches for later stuff.

    printf("Number new cells found in upper region: %i\n",
	   cells->n_found-cells->n_before_fret_copy);

    fit_fret_offset(parameters,images,map,cells);



    match_fret_halves(parameters,images,map,cells);

    add_unmatched_upper_cells(images,cells);

  }
  printf("-----> After comparison: Total lower=%i and total upper=%i\n",
	 cells->n_before_fret_copy,cells->n_found-cells->n_before_fret_copy);

  //Done with the top and bottom fret images.

  //Make interior lists for +- radii, etc. and calculate some
  //statistics.

  //Push the next part off to a subroutine so can change arrays more
  //easily.
  if(calculate_global_stats_from_interior_and_boundary(images,shape,cells)!=CELLID_OK){
    return CELLID_ERR_INTERNAL;  //Out of memory
  }

  *boundary_out=cells->boundary;
  *interior_out=cells->interior;
  *n_found_out=cells->n_found;

  return CELLID_OK;
}















/*************************************************************/
/**
 * @brief Traces the boundary of the cell labelled @p v.
 *
 * The boundary is made of background pixels touching the cell (an outer
 * ring), not of cell pixels. Starting from (x, y) it moves left until it
 * leaves the cell and takes the neighbouring background pixel with the most
 * neighbours in the cell. Then it repeatedly moves to the unvisited
 * 8-connected background pixel with the most neighbours in the cell (see
 * neighboring_points()), backtracking at dead ends.
 *
 * The walk stops when the next point would be the first one, or at a dead end
 * within one pixel of it. The first point is not repeated at the end: callers
 * close the polygon by joining the last point to the first.
 *
 * In find_cells() (x, y) is the first pixel of the cell's contiguous region,
 * which is its leftmost pixel (topmost among equals).
 *
 * @param x  Column of a pixel inside the cell.
 * @param y  Row of a pixel inside the cell.
 * @param v  Label of the cell in the global label array d.
 * @return   Linked list of boundary points, or NULL if no boundary was found.
 *
 * @ingroup segmentation
 */
struct point *make_boundary_list(const struct images *images,int x, int y, int v){

  int xcur,ycur;
  struct point *p;
  struct point *pstart;

  int xstart,ystart;
  int xtmp,ytmp;
  int n,nmax,imax,jmax;
  int xloop[]={-1, -1, -1, 0, 0, 1, 1, 1};
  int yloop[]={-1,  0,  1,-1, 1,-1, 0, 1};
  int i;
  int u;

  //printf("Boundary list for (%i,%i): ",x,y);
  //fflush(stdout);

  u=(y*images->xmax+x);
  //Make sure we're in the region we're interested in
  if(images->d[u]!=v) return NULL;

  p=point_malloc();
  p->prev=NULL; //To mark start of list
  pstart=p;

  //Go one pixel past the edge in any direction
  xcur=x;
  ycur=y;
  u=ycur*images->xmax;
  while(images->d[(u+xcur)]==v){
    xcur--;
    if(xcur<0){
      xcur++;
      break;
    }
  }
  //Now find maximum around this point for starting point
  nmax=-1;
  imax=-1;
  jmax=-1;
  for(i=0;i<8;i++){
    xtmp=xcur+xloop[i];
    ytmp=ycur+yloop[i];
    if((xtmp>=0)&&(xtmp<images->xmax)&&(ytmp>=0)&&(ytmp<images->ymax)){
      u=(ytmp*images->xmax+xtmp);
      if((images->d[u]!=v)||(xtmp==0)||(ytmp==0)||(xtmp==images->xmax-1)||(ytmp==images->ymax-1)){
	      //Search points that aren't in the region, or the boundary
	      n=neighboring_points(images,xtmp,ytmp,v);
	      if(n>nmax){
	        nmax=n;
	        imax=xtmp;
	        jmax=ytmp;
	      }
      }
    }
  }

  if(nmax>0){
    p->i=imax;
    p->j=jmax;
    p->next=point_malloc();
    (p->next)->prev=p;
    p=p->next; //Ready for next point
    u=(jmax*images->xmax+imax);
    work_array[u]=v;
    xcur=imax;
    ycur=jmax;
  }
  xstart=xcur;
  ystart=ycur;

  //Continue until we make a full loop back to the start, don't allow
  //previously used point to be used again.
  for(;;){

    nmax=-1;
    imax=-1;
    jmax=-1;
    //printf("(%i,%i) ",xcur,ycur);
    //fflush(stdout);
    for(i=0;i<8;i++){
      xtmp=xcur+xloop[i];
      ytmp=ycur+yloop[i];
      if((xtmp>=0)&&(xtmp<images->xmax)&&(ytmp>=0)&&(ytmp<images->ymax)){
	      u=(ytmp*images->xmax+xtmp);
	      if(work_array[u]!=v){
	        if((images->d[u]!=v)||(xtmp==0)||(ytmp==0)||(xtmp==images->xmax-1)||(ytmp==images->ymax-1)){
	          //Search points that aren't in the region, or the boundary
	          n=neighboring_points(images,xtmp,ytmp,v);
	          if(n>nmax){
	            nmax=n;
	            imax=xtmp;
	            jmax=ytmp;
	          }
	        }
	      }
      }
    }

    if(nmax>0){
      if((imax==(pstart->i))&&(jmax==(pstart->j))) break; //done loop
      p->i=imax;
      p->j=jmax;
      p->next=point_malloc();
      (p->next)->prev=p;
      p=p->next; //Ready for next point
      xcur=imax;
      ycur=jmax;
      u=(ycur*images->xmax+xcur);
      work_array[u]=v;
    }else{

      //Check if we've gone full circle
      if(((xcur-xstart)<=1)&&((xstart-xcur)<=1)&&((ycur-ystart)<=1)&&
	                                                     ((ystart-ycur)<=1)){
	      //printf("Full circle ");
	      //fflush(stdout);
	      break;
      }
      //We've gone down a tunnel.  We need to back up until we
      //have a point again.  We won't repeat this because we now
      //have set work_array[xcur][ycur]=v;
      if((p->prev)==NULL){
	      point_free(p);
	      //printf("Done boundary, no points\n");
	      //fflush(stdout);
	      return NULL; //No points
      }
      p=(p->prev);
      point_free(p->next);
      //p is now the next free location as it should be.
      //Set (xcur,ycur) to the one just before this one
      if((p->prev)==NULL){
	      point_free(p);
	      //printf("Done boundary !!!!, no points\n");
	      //fflush(stdout);
	      return NULL; //No points
      }
      xcur=(p->prev)->i;
      ycur=(p->prev)->j;
      //printf("Backup ");
      //fflush(stdout);

    }
  }

  if((p->prev)==NULL){
    point_free(p);
    //printf("Done boundary, SURPRISINGLY no points\n");
    //fflush(stdout);
    return NULL;
  }

  //Fix up dangling ends
  (p->prev)->next=NULL;
  point_free(p);

  //printf("Done boundary, return normal.\n");
  //fflush(stdout);
  return pstart;
}

/*************************************************************/
/**
 * @brief Counts the 8-connected neighbours of pixel (x, y) labelled @p v.
 *
 * make_boundary_list() uses this count to choose the next boundary pixel.
 * Reads the global label image d (row-major: pixel (x, y) is d[y*xmax + x])
 * and the image size xmax, ymax.
 *
 * @param x  Column of the pixel.
 * @param y  Row of the pixel.
 * @param v  Label of the cell being traced (100 + cell index in find_cells()).
 * @return   Number of neighbours labelled @p v, as counted by the code below.
 *
 * @bug In the row below, d[u3] is tested three times instead of d[u3],
 *      d[u3+1] and d[u3-1]: the pixel below is counted three times and the two
 *      lower diagonal neighbours are never counted. Present since Cell-ID 1.0.
 *      Kept because it is the reference behaviour: fixing it changes the
 *      contour of most cells. Entry B01 of docs/behavior.md; see also
 *      ejercicios/01_vecinos.
 *
 * @ingroup segmentation
 */
int neighboring_points(const struct images *images,int x, int y, int v){
  //Count how many of the 8 neighboring points are equal to v.  If we leave
  //the image area, then count those non-pixels are not equal to v.

  //Just write out all the possibilities
  int n;

  int u1,u2,u3;

  n=0;

  u1=y*images->xmax+x;
  u2=u1-images->xmax;
  u3=u1+images->xmax;

  if((x+1)<images->xmax){
    if(images->d[u1+1]==v)n++;
  }
  if((x-1)>=0){
    if(images->d[u1-1]==v)n++;
  }

  if((y-1)>=0){
    if(images->d[u2]==v)n++;
    if((x+1)<images->xmax){
      if(images->d[u2+1]==v)n++;
    }
    if((x-1)>=0){
      if(images->d[u2-1]==v)n++;
    }
  }

  if((y+1)<images->ymax){
    if(images->d[u3]==v)n++;
    if((x+1)<images->xmax){
      if(images->d[u3]==v)n++;
    }
    if((x-1)>=0){
      if(images->d[u3]==v)n++;
    }
  }

  return n;
}









/***********************************************************/
/**
 * @brief Removes cells whose interiors overlap.
 *
 * Compares the interiors of every pair of cells. If they overlap by more than
 * 30% (hard-coded, C12), the smaller one is removed or, when both have a
 * similar size, the less round one (larger perimeter squared over area).
 *
 * @ingroup segmentation
 */
void remove_overlaps(struct overlap_map *map,struct found_cells *cells){
  //Compare the interior points of the different cells, and if two cells
  //overlap too much, remove the smaller.

  int a;
  int i,j;
  int remove_point;

  struct point *istart;
  int isection;

  float tmp;
  float overlap_cut=0.3;

  // float circ,area;
  //  float c_over_a1,c_over_a2;

  for(i=cells->n_before_fret_copy;i<(cells->n_found-1);i++){

    istart=cells->interior[i]; //Use to clear the array below since i index

    /*
    p=istart;
    while(p!=NULL){
      printf("(%i,%i)(p=%i,n=%i,c=%i)\n",
	     p->i,p->j,p->prev,p->next,p);
      p=p->next;
    }
    */

    /*
    //Calculate circumference**2/area for comparison below
    area=area_of_cell(boundary[i]);
    circ=circumference_of_cell(boundary[i]);
    if(area!=0.0){
      c_over_a1=circ*circ/area;
    }else{
      c_over_a1=1.0e30;
    }
    */

    //might change when we replace cells.
    update_overlap_value(map);
    fill_overlap_array_with_point_list(map,istart);
    for(j=i+1;j<cells->n_found;j++){
      isection=overlap(map,cells->interior[j],0,0);//Compare jth with ith point

      if(isection>0){
       	if(cells->n_points[i]<cells->n_points[j]){
	  remove_point=i;
	}else{
	  remove_point=j;
	}
	tmp=( (float) isection ) / ( (float) cells->n_points[remove_point] );

	if(tmp>overlap_cut){
	  //Remove cell with fewer interior points.
	  //Do this by putting last cell in this location and decrementing
	  //n_found.

	  /*
	  //Actually sometimes a real fucked up cell overlaps a lot of
	  //other ones.  So let's remove the more circular cell, as
	  //measured by the smaller value of circumference^2/area
	  area=area_of_cell(boundary[j]);
	  circ=circumference_of_cell(boundary[j]);
	  if(area!=0.0){
	    c_over_a2=circ*circ/area;
	  }else{
	    c_over_a2=-1.0;
	  }
	  if(c_over_a2>c_over_a1){
	    remove_point=j;
	  }else{
	    remove_point=i;
	  }
	  printf(
		 "O: (%i,%i)(N=%i,c2/a=%e) (%i,%i)(N=%i,c2/a=%e),I=%i,f=%e\n",
		 (int)(mean_x[i]+.5),(int)(mean_y[i]+.5),n_points[i],
		 c_over_a1,
		 (int)(mean_x[j]+.5),(int)(mean_y[j]+.5),n_points[j],
		 c_over_a2,
		 isection,tmp);
	  fflush(stdout);
	  */

	  a=cells->n_found-1;
	  cells->n_found--;
	  point_list_free(cells->interior[remove_point]);
	  point_list_free(cells->boundary[remove_point]);
	  cells->interior[remove_point]=cells->interior[a];
	  cells->boundary[remove_point]=cells->boundary[a];
	  cells->n_points[remove_point]=cells->n_points[a];

	  //mean_x[remove_point]=mean_x[a];
	  //mean_y[remove_point]=mean_y[a];
	  if(remove_point==i){
	    i--;
	    break; //Break out of j loop to start again with new i
	  }else{
	    j--; //Do this j again since we just replaced it
	  }
	} //end if past overlap_cut
      }//end if are any overlap points (isection>0)

    }//End loop over inner loop of bubble sort (j)

  }//End loop over outer loop over bubble sort (i)

  return;
}










/***********************************************************/
/**
 * @brief Computes the two segmentation thresholds from the bright-field image.
 *
 * Calculates the mean (mu) and the population standard deviation (sig) of all
 * pixels of the current image and sets the global thresholds
 * cut_low = mu - background_reject_factor * sig and
 * cut_high = mu + background_reject_factor * sig.
 * find_cells() labels pixels above cut_high as cell interior, pixels below
 * cut_low as cell border, and the rest as background.
 *
 * @note Since Cell-ID 1.5.0 mu and sig are accumulated in double. Cell-ID
 *       <= 1.4.6 used float, which shifts the thresholds slightly (relative
 *       error ~3e-4 in sig) and changes the contour of ~6% of the cells.
 *       the test test_threshold_in_double_precision (tests/test_reference.py) checks
 *       this precision; see also B08 and C17 in docs/behavior.md.
 *
 * @bug The pixels are squared in float (B08). On a very bright, nearly uniform
 *      image the variance then comes out negative and the thresholds are NaN,
 *      as they are on a black image (no pixel above 0.1). find_cells() finds no
 *      cells in such an image and, since 1.5.1, says so in the log (B18).
 *
 * @param parameters The parameters (read only, core/parameters.h).
 *
 * @ingroup segmentation
 */
void calculate_cut(const struct parameters *parameters,const struct images *images,const struct found_cells *cells){
//Calculates cut for the intensity level when finding cell borders.


  //float h[nbins_for_cut_calculation];
  float w;

  float min_pixel_value=1.0e30;
  float max_pixel_value=0.0;

  float tmp;
  int i;
  //int k;

  double mu,sig,scale;

  double mean_other,rms_other;
  int n_other;
  float cut_other;

  //int nbins;

  cut=0.0; //In case don't find anything
  cut_low=0.0;
  cut_high=0.0;

  if((cells->have_fret_image==1)&&(images->fret_labels==NULL)){
    printf("Haven't calculated upper and lower regions from");
    printf("fluorescence image.\n");
    fflush(stdout);
    exit(9);  // Exit code for an internal error (M18; was 0 until 1.5.0)
  }

  //Get max and min pixel value for histogramming
  mean_other=0.0;
  rms_other=0.0;
  n_other=0;
  cut_other=-1.0;
  if ((parameters->image_type==fret_bf_bottom_only)||
      (parameters->image_type==fret_bf_top_only)){
    //Calculate other region first for a cut value (do this since if
    //it's only the bottom part, for exapmle, the upper can be very low
    //compared to the bottom part and that can screw up the histogram
    //below, and vice versa.
    for(i=0;i<images->xmax_ymax;i++){
      tmp=images->c[i];
      if (images->fret_labels[i]!=fret_region_use){ //other region (upper if
	     //looking at lower, lower if looking at upper)
	     mean_other+=tmp;
	     rms_other+=(tmp*tmp);
	     n_other++;
      }
    }
    mean_other/=((double)n_other);
    rms_other=(rms_other/((double)n_other))-(mean_other*mean_other);
    if (rms_other<=0.0){
      printf("Negative rms of opposite region: %e\n",rms_other);
      cut_other=-1.0;
    }else{
      rms_other=sqrt(rms_other);
      //Will only consider pixels in lower region above 3*upper region
      //(Since the exact division of lower and upper might have some
      //stray pixels)
      cut_other=((float)(mean_other+3.0*rms_other));
      printf("Cut from opposite region in cut calculation: %e\n",cut_other);
    }
  }

  //Add cut_other as a requirement on the lower_fret_region
  //for
  mu=0.0;
  sig=0.0;
  scale=0.0;

  //Loop over all the pixels of the bright field image array
  for(i=0;i<images->xmax_ymax;i++){
    tmp=images->c[i];
    if(cells->have_fret_image==1){
      if (images->fret_labels[i]!=fret_region_use){
	      continue;
      }
      if (tmp<cut_other) continue; //for FRET case only
    }
    if (tmp<=0.1) continue;
    mu+=(double)(tmp);
    sig+=(double)(tmp*tmp);
    scale+=1.0;
    if(tmp<min_pixel_value) min_pixel_value=tmp;
    if(tmp>max_pixel_value) max_pixel_value=tmp;
  }

  printf("mean, sig and scale (before scaling): %e, %e, %e\n",mu,sig,scale);

  mu/=scale; // mu  = sum(pix)/nPix   = E²(X)
  sig/=scale;// sig = sum(pix^2)/nPix = E(X²)
  printf("mean, sig and scale (after scaling): %e, %e, %e\n",mu,sig,scale);

  printf("variance and stdev: %e, %e\n", (double)(sig-mu*mu), sig);
  sig=(float)sqrt((double)(sig-mu*mu));
  // sig = (E(X²) - E²(X))^(1/2)


  //Just use this mean and sig (skip gaussian fit.--4/23/04).
  mu-=min_pixel_value;
  w=1.0;

  printf("In Pixel units: mu=%e, sig=%e.\n",min_pixel_value+mu/w,sig/w);

  //Set cut to be 3*sigma above mean.  mu and sig are in units of
  //histogram bin numbers.  Change them to be pixel size units
  //cut=min_pixel_value+( (mu+2.*sig)/w );
  cut=min_pixel_value+( (mu+3.0*sig)/w );

  //cut-values;
  cut_low=min_pixel_value+( (mu-parameters->background_reject_factor*sig)/w );
  cut_high=min_pixel_value+( (mu+parameters->background_reject_factor*sig)/w );

  if (cut_low<min_pixel_value){
    cut_low=min_pixel_value;
    cut_high=min_pixel_value+( 3.0*sig/w );
  }
  mid=(cut_high+cut_low)/2.0;

  return;
}


/**********************************************************/
/*
void check_mem(void){

  int i;
  for(i=0;i<100;i++){
    if((pmem+i)->i!=7777){
      printf("EARLY OVERWRITE!!!!! %i %i.\n",i,(pmem+i)->i);
    }
  }
  for(i=mem_size;i<mem_size+100;i++){
    if((pmem+i)->i!=8888){
      printf("LATE OVERWRITE!!!!! %i %i.\n",i,(pmem+i)->i);
    }
  }

  i=max_cells-1;

  if(boundary[i]!=NULL) printf("Screwup in boundary[](%i,%i)!!!!!\n",
			       i,(int) boundary[i]);
  if(interior[i]!=NULL) printf("Screwup in interior[](%i,%i)!!!!!\n",
			       i,(int) interior[i]);
  if(mean_x[i]!=333.0) printf("Screwup in x[](%i,%e)!!!!!\n",i,mean_x[i]);
  if(mean_y[i]!=222.0) printf("Screwup in y[](%i,%e)!!!!!\n",i,mean_y[i]);
  if(n_points[i]!=111) printf("Screwup in n_points(%i,%i)!!!!!\n",
			      i,n_points[i]);

  return;
}
*/






/**********************************************************/
//V1.2a All output goes to a single file (no parts)





















/*****************************************************/
/**
 * @brief Measures how pinched a contour is.
 *
 * For each pair of contour points, divides the shortest path between them
 * along the contour by their straight-line distance, considering paths longer
 * than 5 pixels, and keeps the largest ratio. find_cells() splits the cell at
 * those two points if the ratio exceeds max_dist_over_waist and the cut passes
 * the max_split_over_minor check (P04).
 *
 * @param begin First point of the contour.
 * @param max0  Receives the first point of the pinch.
 * @param max1  Receives the second point of the pinch.
 * @return The largest path-to-distance ratio.
 *
 * @ingroup segmentation
 */
float max_d_over_s(struct point *begin,
		   struct point **max0,
		   struct point **max1){

  //For each point loop over all the other points and find the maximum
  //distanc over circumference travelled to get to that point

  struct point *p0;
  struct point *p1;
  struct point *ptmp;

  float ctot,cc,dd,tmp;
  float r,r_max;
  float r_global_max;
  int i,j,di,dj;
  int icur,jcur;
  int iprev,jprev;

  (*max0)=NULL;
  (*max1)=NULL;

  //Calculate total circumference
  ctot=0.0;
  p0=begin;
  while((p0->next)!=NULL)p0=p0->next; //p0 is now last in list
  iprev=p0->i;
  jprev=p0->j;
  for(p0=begin;p0!=NULL;p0=p0->next){
    di=(p0->i)-iprev;
    dj=(p0->j)-jprev;
    ctot+=((float)sqrt((double)(di*di+dj*dj)));
    iprev=p0->i;
    jprev=p0->j;
  }

  //printf("circ: %e out of %e.\n",ctot,smallest_circumference);
  if(ctot<smallest_circumference) return -1.0;



  r_global_max=-1.0;
  for(p0=begin;(p0->next)!=NULL;p0=p0->next){
    cc=0.0;
    r=0.0;
    r_max=-1.0;
    i=p0->i;
    j=p0->j;
    iprev=i;
    jprev=j;
    for(p1=p0->next;p1!=NULL;p1=p1->next){
      icur=(p1->i);
      jcur=(p1->j);

      di=(icur-i);
      dj=(jcur-j);
      dd=(float)(di*di+dj*dj);

      di=(icur-iprev);
      dj=(jcur-jprev);
      cc+=((float)sqrt((double)(di*di+dj*dj)));

      iprev=icur;
      jprev=jcur;

      //It might have been shorter to go the other way around
      if(cc>(ctot-cc)){
	      tmp=ctot-cc;
      }else{
	      tmp=cc;
      }
      if(tmp>5.0){
	      r=tmp*tmp/dd;  //Squared of (circumference/distance)

	      if(r>r_max){
	        r_max=r;
	        ptmp=p1; //Save location
	      }
      }
    }

    if(r_max>r_global_max){
      r_global_max=r_max;
      (*max0)=p0; //Save location to return to calling function.  max0
      (*max1)=ptmp; //is the earlier in the list and max1 the later.
    }
  } //End loop over p1

  if(r_global_max>0.0){
    r_global_max=(float)sqrt((double)r_global_max);
  }else{
    r_global_max=-1.0;
  }
  return r_global_max;
}























/**************************************************************/
// First argument, array to load
// type==0          c             //Global Arrays float *c=NULL;    //Bright field image array
// type==1          fl            //Global Arrays float *fl=NULL;   //Fluorescence image array
// type==2          third_image   //Global Arrays float *third_image=NULL;
// type==3          d             //Global Arrays int *d=NULL;
// type==4          fret_labels
