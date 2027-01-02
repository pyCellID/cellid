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
 * Functions of module geometry moved verbatim from segment.c
 * (docs/developer/reorganization.md).
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <inttypes.h>  // PRIiPTR, as in segment.c

#include "core/state.h"
#include "segmentation/segmentation.h"  // struct found_cells
#include "geometry.h"
#include "memory/memory.h"

/* Copies of constants of segment.c, with the same text: fft.c has its own
 * twopi, so they cannot go to a shared header. */
#define twopi 2.0*3.1415926535
#define isect_max 1000
#define overlap_value_max 254

/* Variables moved from segment.c, used only by this module (and legacy). */
float r_vs_theta[n_points_r_vs_theta];
double dtheta;
double *cos_theta=NULL;
double *sin_theta=NULL;
float centroid_x,centroid_y;
double *gaussian_integral=NULL;
int gaussian_integral_nbins=5000;
//Scratch array of calculate_volume(), one int per pixel, reserved on first
//use. Private: segmentation has its own (formerly one global work_array).
static int *work_array=NULL;
struct point_mem *mem_blocks[n_mem_blocks];
struct point_mem *pmem_cur=NULL;
struct point_mem *pmem_start=NULL;
int next_block=0;
float gaussian_integral_bin_width;
double max_gaussian_integral=5.0;

/*********************************************************/
/**
 * @brief Shape statistics of every cell found.
 *
 * For each cell: fft.stat (FFT_ratio()), the radii at 128 angles
 * (r_vs_theta_from_boundary()) and from them perim, the axes and the volumes
 * (statistics_from_r_vs_theta()); the contours one pixel outside (.p1) and one,
 * two and three pixels inside (.m1, .m2, .m3) used for the annuli; and the
 * contours at +5 pixels and at half the minor axis used for the local
 * background.
 *
 * @par Columns of out_all
 * xpos and ypos (mean of the interior pixels, mean_x[] and mean_y[]),
 * fft.stat (fft_stat[]), perim, maj.axis, min.axis and rot.vol
 * (statistics_from_r_vs_theta()), con.vol, sphere.vol and a.surf
 * (calculate_volume(), the second call on the contour one pixel outside). The
 * contours it builds are measured later by
 * calculate_fluorescence_with_r_info().
 *
 * @return CELLID_OK, or CELLID_ERR_INTERNAL if memory could not be
 *         reserved: for the transform or the radii of a cell (it stops there,
 *         before freeing any contour of that cell), or for its volumes (they
 *         are not calculated, and the loop goes on).
 *
 * @ingroup geometry
 */
cellid_status calculate_global_stats_from_interior_and_boundary(const struct images *images,struct cell_shape *shape,struct found_cells *cells){

  int i,j;
  cellid_status status=CELLID_OK;
  double fft_ratio;
  float r_save[n_points_r_vs_theta];

  struct point *p;
  float tmp,tmp1,tmp_x,tmp_y;
  int n_p;



  for(i=0;i<cells->n_found;i++){
    if (FFT_ratio(cells->boundary[i],&fft_ratio)!=CELLID_OK){
      return CELLID_ERR_INTERNAL; //Out of memory (B54); nothing freed yet for cell i
    }
    shape->fft_stat[i]=((float)fft_ratio);
    if (r_vs_theta_from_boundary(cells->boundary[i])!=CELLID_OK){
      return CELLID_ERR_INTERNAL; //Out of memory; nothing freed yet for cell i
    }

    for(j=0;j<n_points_r_vs_theta;j++){
      r_save[j]=r_vs_theta[j];
    }
    //Pause here to get some statistics using r_vs_theta
    shape->circumference[i]=0.0; //Flag so calculate everything
    statistics_from_r_vs_theta(1,
			       (shape->circumference+i), //Address in array
			       (shape->major_axis1+i),
			       (shape->minor_axis1+i),
			       (shape->major_axis2+i),
			       (shape->minor_axis2+i),
			       (shape->vol_rotation+i));


    //Plus 1
    for(j=0;j<n_points_r_vs_theta;j++){
      r_vs_theta[j]=(r_save[j]+1.0);
    }
    //Before making new boundary_p1,m1,m2,m3, etc, free the previous
    //points. Note these are static variables so they're still around
    //from the previous calls. Do NOT free boundary[] or interior[]
    //here since those are saved in the struct blob pointer lists for
    //each cell and if you free them here those pointers will end up
    //pointing to garbage.
    point_list_free(cells->boundary_p1[i]);
    point_list_free(cells->interior_p1[i]);
    point_list_free(cells->boundary_m1[i]);
    point_list_free(cells->interior_m1[i]);
    point_list_free(cells->boundary_m2[i]);
    point_list_free(cells->interior_m2[i]);
    point_list_free(cells->boundary_m3[i]);
    point_list_free(cells->interior_m3[i]);
    point_list_free(cells->boundary_p5[i]);
    point_list_free(cells->boundary_phalfminor[i]);

    cells->boundary_p1[i]=boundary_from_r_vs_theta();
    if (cells->boundary_p1[i]==NULL) status=CELLID_ERR_INTERNAL; //Out of memory
    cells->interior_p1[i]=find_interior_points(images,cells->boundary_p1[i]);

    //Minus 1
    for(j=0;j<n_points_r_vs_theta;j++){
      r_vs_theta[j]=(r_save[j]-1.0);
      if (r_vs_theta[j]<1.0)r_vs_theta[j]=1.0;
    }
    cells->boundary_m1[i]=boundary_from_r_vs_theta();
    if (cells->boundary_m1[i]==NULL) status=CELLID_ERR_INTERNAL; //Out of memory
    cells->interior_m1[i]=find_interior_points(images,cells->boundary_m1[i]);

    //Minus 2
    for(j=0;j<n_points_r_vs_theta;j++){
      r_vs_theta[j]=(r_save[j]-2.0);
      if (r_vs_theta[j]<1.0)r_vs_theta[j]=1.0;
    }
    cells->boundary_m2[i]=boundary_from_r_vs_theta();
    if (cells->boundary_m2[i]==NULL) status=CELLID_ERR_INTERNAL; //Out of memory
    cells->interior_m2[i]=find_interior_points(images,cells->boundary_m2[i]);

    //Minus 3
    for(j=0;j<n_points_r_vs_theta;j++){
      r_vs_theta[j]=(r_save[j]-3.0);
      if (r_vs_theta[j]<1.0)r_vs_theta[j]=1.0;
    }
    cells->boundary_m3[i]=boundary_from_r_vs_theta();
    if (cells->boundary_m3[i]==NULL) status=CELLID_ERR_INTERNAL; //Out of memory
    cells->interior_m3[i]=find_interior_points(images,cells->boundary_m3[i]);

    //Calculate volume and some other parameters. On failure (here or in a
    //contour above) the loop goes on, so every contour freed above is made
    //again, or left NULL.
    if (calculate_volume(images,cells->interior[i],cells->boundary[i],
		     (shape->vol_sphere+i),
		     (shape->vol_cone+i),
		     (shape->vol_eff_1+i),
		     (shape->vol_eff_2+i),
		     (shape->vol_eff_3+i),
		     (shape->vol_eff_4+i),
		     (shape->vol_eff_5+i),
		     (shape->vol_eff_6+i)
		     )!=CELLID_OK) status=CELLID_ERR_INTERNAL;
    //Re-calculate volume at r+1 to get surface area
    if (calculate_volume(images,cells->interior_p1[i],cells->boundary_p1[i],
		     (shape->surface_area+i),
		     &tmp,
		     &tmp,
		     &tmp,
		     &tmp,
		     &tmp,
		     &tmp,
		     &tmp)!=CELLID_OK) status=CELLID_ERR_INTERNAL;
    shape->surface_area[i]-=shape->vol_sphere[i];

    //And we do +5 and +minor/2 for local background stuff. Here
    //we only calculate boundary points though.
    //Plus 5
    for(j=0;j<n_points_r_vs_theta;j++){
      r_vs_theta[j]=(r_save[j]+5.0);
    }
    cells->boundary_p5[i]=boundary_from_r_vs_theta();
    if (cells->boundary_p5[i]==NULL) status=CELLID_ERR_INTERNAL; //Out of memory

    //Plus minor/2
    tmp1=(shape->minor_axis1[i])/2.0;
    for(j=0;j<n_points_r_vs_theta;j++){
      r_vs_theta[j]=(r_save[j]+tmp1);
    }
    cells->boundary_phalfminor[i]=boundary_from_r_vs_theta();
    if (cells->boundary_phalfminor[i]==NULL) status=CELLID_ERR_INTERNAL; //Out of memory
  }


  //Calculate mean_x and mean_y of interior points
  for(i=0;i<cells->n_found;i++){
    n_p=0;
    tmp_x=0.0;
    tmp_y=0.0;
    for(p=cells->interior[i];p!=NULL;p=p->next){
      tmp_x+=( (float)(p->i) );
      tmp_y+=( (float)(p->j) );
      n_p++;
    }
    tmp=(float)n_p;
    if(n_p>0){
      shape->mean_x[i]=tmp_x/tmp;
      shape->mean_y[i]=tmp_y/tmp;
    }else{
      shape->mean_x[i]=-1.0;
      shape->mean_y[i]=-1.0;
    }
  }

  //output_data_to_tif_file("test.tif",atest,xmax,ymax,NULL,0,16,0,"");

  printf("\nTotal this time=%i.\n",cells->n_found);

  //Test-test-test-test-asg-test-asg-test
  //for(i=0;i<xmax;i++){
  //  for(j=0;j<ymax;j++){
  //    n_p=(j*xmax+i);
  //    c[n_p]=(float)work_array[n_p];
  //  }
  //}
  //output_data_to_tif_file("test.tif",c,xmax,ymax,NULL,0,8,0,"");
  //exit(0);

  return status;
}

/*****************************************************/
/**
 * @brief Lists the pixels inside a closed contour.
 *
 * Scans the polygon row by row, at y + 0.1, finds where each row crosses it
 * (even-odd rule) and lists the pixels between crossings. The last contour
 * point is joined to the first. The number of points is a.tot; because the
 * contour runs through the centres of the background pixels around the cell,
 * the interior includes about half of that ring (C22) and most contour pixels
 * (C73).
 *
 * @param begin First point of the contour.
 * @return Linked list of interior pixels.
 *
 * @ingroup geometry
 */
struct point *find_interior_points(const struct images *images,struct point *begin){
  //begin points to a linked list of points.  Here we find all the
  //points interior to the polygon that's formed by connecting all the
  //points pointed to by begin.  Create a linked list of interior points.

  struct point *p0;
  struct point *p1;

  int jmin,jmax;
  int j;
  int i,k;

  struct point *interior_start;
  struct point *r;

  float tmp;

  int isect_found;
  int isect;
  float x[isect_max];
  float y[isect_max];

  float xmin_use;  //=-5000.0;
  float xmax_use; //=5000.0;
  //Make bigger than xmax and make negative smaller than any point.
  //(Note that points can go off the screen because of fret offsets)
  xmax_use=images->xmax+10;
  xmin_use=-10;

  if(begin==NULL){
    printf("A NULL call sent to look for interior points!\n");
    return NULL;
  }
  if((begin->next)==NULL){
    printf("A 1-point call sent to look for interior points!\n");
    return NULL;
  }

  interior_start=point_malloc();
  r=interior_start;//Will be list of points (r points to next free location)
  r->prev=NULL;
  r->next=NULL; //In case want to break out from error in middle

  //Find min and max value of j in the point list
  jmin=images->ymax;
  jmax=0;
  for(p0=begin;p0!=NULL;p0=p0->next){
    if((p0->j)<jmin) jmin=p0->j;
    if((p0->j)>jmax) jmax=p0->j;
  }

  //We're going to loop from jmin to jmax and consider segments going
  //horizontally across entire picture.  We then look for intersections
  //of our line segments with this big segment.  We list the locations
  //of all found intersections.  If we write these points sorted in x as
  //i1,i2,i3,i4,i5,..., then the interior points are i1 to i2 and then
  //i3 to i4, etc.

  for(j=jmin;j<=jmax;j++){

    isect_found=0;
    for(p0=begin;p0!=NULL;p0=p0->next){
      p1=p0->next;
      if(p1==NULL)p1=begin; //Keep loop going around begin point

      isect=do_segments_intersect(
				  (float)p0->i,(float)p0->j,
				  (float)p1->i,(float)p1->j,
				  xmin_use,((float) j) + 0.1,
				  xmax_use,((float) j) + 0.1,
				  (x+isect_found),
				  (y+isect_found) );
      //Add .1 to j so don't have any questions about tangential
      //intersections.

      if(isect==1){
	      isect_found++;
	      if(isect_found>isect_max){
	        printf("Too many intersections found.\n");
	        isect_found--;
	      }
      }
    }//End loop over segment list for this value of j
    /*
    for(i=0;i<isect_found;i++){
      printf("       i-point: (%e,%e)\n",x[i],y[i]);
      fflush(stdout);
    }
    */

    //Make sure number found is even
    if((isect_found%2)!=0){
      printf("Odd number of intersection points!!!!!\n");
      fflush(stdout);
      point_list_free(interior_start); //Note last point points to NULL
      return NULL;
    }

    //If we've found at least two points, then sort them in x[] so can
    //calculate interior points.
    for(i=0;i<(isect_found-1);i++){
      for(k=i+1;k<isect_found;k++){
	if(x[i]>x[k]){
	  tmp=x[i];
	  x[i]=x[k];
	  x[k]=tmp;
	  tmp=y[i];
	  y[i]=y[k];
	  y[k]=tmp;
	}
      }
    }

    //Now add all the points between points 0 and 1,  2 and 3, etc.
    for(i=0;i<(isect_found-1);i+=2){
      for(k=(int)(x[i]+0.5);k<=((int)(x[i+1]+0.5));k++){
	r->i=k;
	r->j=j;
	r->next=point_malloc();
	(r->next)->prev=r;
	(r->next)->next=NULL;
	r=r->next;

      }
    }

  } //End of loop over j from jmin to jmax of segment points

  //r is an empty point, close up list and free r.
  if((r->prev)!=NULL){ //Make sure we found at least 1
    (r->prev)->next=NULL;
  }else{
    //If r->prev==NULL then there were no points, return NULL
    interior_start=NULL;
  }
  point_free(r);

  return interior_start; //Start of list of points

}

/*********************************************/
/**
 * @brief Tells whether two segments cross, and where.
 *
 * Used to find where each of the 128 rays crosses the contour (C30).
 *
 * @ingroup geometry
 */
int do_segments_intersect(
			  float a1x, float a1y,
			  float b1x, float b1y,
			  float a2x, float a2y,
			  float b2x, float b2y,
			  float *x,  float *y){
  //Check if the segment connecting point a1 to b1 intersects the
  //segment connecting point a2 to b2.  Return 0 if don't intersect
  //and 1 if they do.
  //If they do intersect, then (*x,*y) will be the point of
  //intersection.  If the segments are parallel and also intersect (ie,
  //if they intersect in more than one point, then (x,y) will be
  //returned as a1.

  //We parameterize each segment as t*M+A where the capital letters are
  //2-vectors.  Using s for the a1-b1 line and t for the a2-b2 line, we want
  //to find s or t such that
  // s*M1+A1 = t*M2+A2 where M1=B1-A1 and M2=B2-A2
  //Multiplying by a vector perpendicular to M2 (call it M2') gives
  // s*(M2'*M1)=M2'*(A2-A1)
  //Which then gives s.  Similarly for t.
  //For our line parameterization, we set s=0 (t=0) to give one of the
  //endpoints, and s=1 (t=1) the other end point.  Then the segments
  //intersect iff 0<=s<1 and 0<=t<1.  (Note I only include the one
  //endpoint in the intersection.

  float m1x,m1y,m2x,m2y,a21x,a21y;
  float s,t;
  float m2_perp_m1;
  float m2_perp_a21;
  float m1_perp_a21;

  *x=-1.0;
  *y=-1.0;

  //Difference of intercept vectors (B2-B1) (We use a1 and a2 as start
  //points for parameterization)
  a21x=a2x-a1x;
  a21y=a2y-a1y;

  //Slope vectors
  m1x=b1x-a1x;
  m1y=b1y-a1y;
  m2x=b2x-a2x;
  m2y=b2y-a2y;
  //So t*M+B goves from point a1 to point b1 as t goes from 0 to 1
  //and similarly for points a2 and b2.

  m2_perp_m1=(m2y*m1x-m2x*m1y);
  m2_perp_a21=(m2y*a21x-m2x*a21y);
  m1_perp_a21=(m1y*a21x-m1x*a21y); //Note m1_perp_m2 = -m2_perp_m1

  //Calculate s and t
  if(m2_perp_m1==0.0){ //Lines are parallel
    if(m2_perp_a21==0.0){ //lines are the same
      //Check if A2 or B2 is located on the 1 segment somewhere for this
      //special case.
      if(m1x!=0.0){
	s=a21x/m1x; //Location of A2 on 1 line
      }else if(m1y!=0.0){
	s=a21y/m1y; //Location of A2 on 1 line
      }else{
	return 0;  //Slope vector is 0!
      }
      if(m1x!=0.0){
	t=(b2x-a1x)/m1x; //Location of b2 on 1 line
      }else if(m1y!=0.0){
	t=(b2y-a1y)/m1y; //Location of B2 on 1 line
      }else{
	return 0;  //Slope vector is 0!
      }
      //If segments are on same line then we have an intersection if
      //either A2 or B2 is in the A1-B1 segment--ie, if either s or t as
      //defined above is between 0 and 1.
      if(((0.0<=s)&&(s<1.0))||((0.0<=t)&&(t<1.0))){
	*x=a1x;
	*y=a1y;
	return 1;
      }else{
	return 0;
      }
    }else{
      return 0; //lines are parallel and are different lines so
      //no intersection
    }

  }else{ //Now do the most common, non-parallel case
    s=m2_perp_a21/m2_perp_m1;
    t=m1_perp_a21/m2_perp_m1;
  }

  if((0.0<=s)&&(s<1.0)&&(0.0<=t)&&(t<1.0)){
    *x=a1x+m1x*s;
    *y=a1y+m1y*s;
    return 1;
  }else{
    return 0;
  }

}

/***********************************************************/
/**
 * @brief Changes the value that marks pixels in the overlap array, so that it
 * is never 0.
 *
 * The array is reserved on the first call, which load_global_arrays() makes.
 *
 * @return CELLID_OK, or CELLID_ERR_INTERNAL if the array could not be
 *         reserved (then it is NULL, and the next call tries again). Only the
 *         first call reserves, so only load_global_arrays() reads it.
 *
 * @ingroup geometry
 */
cellid_status update_overlap_value(struct overlap_map *map){

  int u;

  //Make it so overlap_value is never 0 and initialize array to be 1.
  //This way 0 can be used to consistently elsewhere to mark bad points
  //or some such thing.
  if(map->over==NULL){
    map->over=(unsigned char *)cellid_malloc(map->over_array_max*sizeof(unsigned char));
    if(map->over==NULL) return CELLID_ERR_INTERNAL; //Out of memory; tried again next call
    map->overlap_value=1;
    for(u=0;u<map->over_array_max;u++) map->over[u]=map->overlap_value;
  }

  map->overlap_value++;
  if (map->overlap_value>overlap_value_max){
    map->overlap_value=2;
    for(u=0;u<map->over_array_max;u++) map->over[u]=1; //Reset array

  }
  return CELLID_OK;
}

/***********************************************************/
/**
 * @brief Marks the pixels of a list in the overlap array, to compare it later
 * with another list.
 *
 * @ingroup geometry
 */
void fill_overlap_array_with_point_list(struct overlap_map *map,struct point *begin){

  int u;
  struct point *r;
  int ix,iy;

  r=begin;
  while(r!=NULL){
    ix=(r->i);
    iy=(r->j);
    if ((ix>=0)&&(ix<map->xmax)&&(iy>=0)&&(iy<map->ymax)){
      u=(iy*map->xmax+ix);
      map->over[u]=map->overlap_value;
    }else{
      //printf("u too high!!!! (%i,%i).\n",r->i,r->j);
    }
    r=r->next;
  }

  return;
}

/***********************************************************/
/**
 * @brief Like fill_overlap_array_with_point_list(), with the list shifted by
 * an offset.
 *
 * @ingroup geometry
 */
void fill_overlap_array_with_point_list_offset(struct overlap_map *map,struct point *begin,
					       int offx,
  					       int offy){

  int u;
  struct point *r;
  int ix,iy;

  r=begin;
  while(r!=NULL){
    ix=(r->i)+offx;
    iy=(r->j)+offy;
    if ((ix>=0)&&(ix<map->xmax)&&(iy>=0)&&(iy<map->ymax)){
      u=(iy*map->xmax+ix);
      map->over[u]=map->overlap_value;
    }else{
      //printf("u too high!!!! (%i,%i).\n",r->i,r->j);
    }
    r=r->next;
  }

  return;
}

/***********************************************************/
/**
 * @brief Number of pixels a list shares with the list marked in the overlap
 * array, with an optional offset.
 *
 * @ingroup geometry
 */
int overlap(const struct overlap_map *map,struct point *begin, int offset_i, int offset_j){
  //Calculate the intersection of two linked lists of points.
  //The first point should already have been written into the over[] array
  //using fill_overlap_array_with_point_list().
  //this since this routine will usually be used in the middle of a
  //bubble sort, so don't want to waste time refilling and clearing memory.

  int u;

  int n;
  int ix,iy;
  struct point *r;

  r=begin;
  n=0;
  while(r!=NULL){
    ix=(r->i)+offset_i;
    iy=(r->j)+offset_j;
    if ((ix>=0)&&(ix<map->xmax)&&(iy>=0)&&(iy<map->ymax)){
      u=iy*map->xmax+ix;
      if(map->over[u]==map->overlap_value) n++;
    }else{
      //Can happen without an error if the offsets aren't 0
      //printf("u too high in comparison!!!! (%i,%i,%i).\n",r->i,r->j,u);
    }
    r=r->next;
  }

  return n;
}

/**********************************************************/
/**
 * @brief Allocates one point of a contour or interior list.
 *
 * @return The point, or NULL if it could not be reserved. Its callers use
 *         the point at once; each checks it in the step of its module
 *         (find_interior_points() in a step of its own, since its NULL already
 *         means no interior).
 *
 * @ingroup geometry
 */
struct point *point_malloc(void){
  struct point *p;

  //This system assumed that you would de-allocate points in reverse order
  //of their allocation, but I don't think that's really true anymore.
  //So just do malloc() and free().
  p=(struct point *)cellid_malloc(sizeof(struct point));
  return p; //NULL if it could not be reserved
}

/**********************************************************/
/**
 * @brief Frees a whole linked list of points.
 *
 * @ingroup geometry
 */
void point_list_free(struct point *p_in){

  struct point *p;

  if(p_in==NULL)return;
  for(p=p_in;(p->next)!=NULL;p=(p->next)){
    point_free(p->prev);
  }
  point_free(p->prev);
  point_free(p);
  return;
}

/**********************************************************/
/**
 * @brief Frees one point of a list.
 *
 * @ingroup geometry
 */
void point_free(struct point *p){

  struct point_mem *ptmp;


  //This system assumed that you would de-allocate points in reverse order
  //of their allocation, but I don't think that's really true anymore.
  //So just do malloc() and free().
  free(p);
  return;

  //Here's a hack--I'm going to assume that the address of p is also
  //the address (or at least a constant offset). (Maybe could add an
  //offset if this doesn't work.)
  if(p==NULL)return;

  //printf("f(%i)--",(int)p);
  ptmp=pmem_cur;
  pmem_cur=(struct point_mem *)p; //Make the new first location

  pmem_cur->next=ptmp;  //point to previous first location

  return;
}

/****************************************************/
/**
 * @brief Shifts every point of a list by an offset, in place.
 *
 * @ingroup geometry
 */
void point_list_adjust(struct point *p_in,int offx,int offy){

  struct point *ptmp;

  if (p_in==NULL) return;

  for (ptmp=p_in;ptmp!=NULL;ptmp=ptmp->next){
    ptmp->i=(ptmp->i)+offx;
    ptmp->j=(ptmp->j)+offy;
  }
  return;
}

/**********************************************************/
/**
 * @brief Length of a contour as a closed polygon.
 *
 * Adds the distances between consecutive points and from the last to the
 * first. Used internally (splitting); the perim column comes from
 * statistics_from_r_vs_theta() instead (C30).
 *
 * @param begin First point of the contour.
 * @return The length in pixels.
 *
 * @ingroup geometry
 */
float circumference_of_cell(struct point *begin){
  //Calculate circumference for linked list of points pointed at by
  //begin.

  int j,k,u;
  float circ;
  struct point *p0;
  struct point *p1;

  //the circumference
  circ=0.0;
  for(p0=begin;p0!=NULL;p0=p0->next){
    p1=p0->next;
    if(p1==NULL)p1=begin; //So make full circuit
    j=(p1->i)-(p0->i);
    k=(p1->j)-(p0->j);
    u=j*j+k*k;
    circ+=( (float) sqrt( (double) u ) );
  }

  return circ;
}

/************************************************************/
/**
 * @brief Tabulates the cosines and sines of the 128 angles used for the radii.
 *
 * @return CELLID_OK, or CELLID_ERR_INTERNAL if the tables could not be
 *         reserved; then both are NULL.
 *
 * @ingroup geometry
 */
cellid_status fill_cos_sin_arrays(void){

  int i;
  double theta;
  free(sin_theta);
  free(cos_theta);

  sin_theta=(double *)cellid_malloc(n_points_r_vs_theta*sizeof(double));
  cos_theta=(double *)cellid_malloc(n_points_r_vs_theta*sizeof(double));
  if ((sin_theta==NULL)||(cos_theta==NULL)){ //Out of memory: neither table
    free(cos_theta);
    free(sin_theta);
    cos_theta=NULL;
    sin_theta=NULL;
    return CELLID_ERR_INTERNAL;
  }

  dtheta=twopi/((double)n_points_r_vs_theta);
  for(i=0;i<n_points_r_vs_theta;i++){
    theta=dtheta*((double)i);
    cos_theta[i]=cos(theta);
    sin_theta[i]=sin(theta);
  }
  return CELLID_OK;
}

/***********************************************************/
/**
 * @brief Samples the radius of a contour at 128 angles.
 *
 * From the centroid of the contour (weighted by the length of each segment),
 * casts 128 rays and stores in the global array r_vs_theta the distance to the
 * contour. Each ray takes the first crossing found, continuing from the segment
 * of the previous ray; a ray that misses the contour gives 0. On concave cells
 * rays can cut the contour twice or miss it (C30).
 *
 * @param p First point of the contour.
 * @return CELLID_OK, or CELLID_ERR_INTERNAL if the tables of sines and
 *         cosines could not be reserved (then r_vs_theta is not filled).
 *         The first call reserves them; boundary_from_r_vs_theta() and
 *         statistics_from_r_vs_theta() run after it and find them ready.
 *
 * @ingroup geometry
 */
cellid_status r_vs_theta_from_boundary(struct point *p){
  //p is a linked list of boundary points. Use them to calculate
  //radius vs theta (starting at centroid).

  //Take a list of (x,y) points as a polygon.  Using the centroid, calculate
  //r vs theta and then calculate FFT.

  double length,total_length;
  double tmp1,tmp2,sumx,sumy;
  double x0,y0;
  double x1,y1;
  struct point *start;
  struct point *p0;
  struct point *p1;
  struct point *psave;

  int isect;

  float tmpx,tmpy;

  int i;

  if ((sin_theta==NULL)||(cos_theta==NULL)){
    if (fill_cos_sin_arrays()!=CELLID_OK) return CELLID_ERR_INTERNAL; //Out of memory
  }

  //Find start of list
  while((p->prev)!=NULL) p=p->prev;
  start=p;

  //Calculate centroid.  The x-component of the centroid is the sum of
  //the average x positions weighted by the length of each segment, and
  //similarly for the y-component.
  p0=start;
  p1=start->next;
  if(p1==NULL){  //Only two points, not a polygon
    for(i=0;i<n_points_r_vs_theta;i++){
      r_vs_theta[i]=0.0;
    }
    return CELLID_OK;
  }
  total_length=0.0;
  sumx=0.0;
  sumy=0.0;
  while(p0!=NULL){ //Loop all the way around
    x0=(double)( p0->i );
    x1=(double)( p1->i );
    y0=(double)( p0->j );
    y1=(double)( p1->j );
    tmp1=x1-x0;
    tmp2=y1-y0;
    length=sqrt( tmp1*tmp1 + tmp2*tmp2 );
    total_length += length;
    sumx += (length*((x0+x1)/2.0));
    sumy += (length*((y0+y1)/2.0));
    p0=p0->next;
    p1=p1->next;
    if(p1==NULL) p1=start;
  }

  x0=sumx/total_length;
  y0=sumy/total_length;
  //  printf("Centroid: (%e,%e)\n",x0,y0);
  centroid_x=((float)x0); //Save centroid position in case want to
  centroid_y=((float)y0);//alter r-vs-theta and reconstruct a boundary

  p0=start;
  p1=start->next;
  //Now transform the polygon into npoints of (r,theta) for theta from 0 to
  //twopi
  for(i=0;i<n_points_r_vs_theta;i++){
    x1=x0+cos_theta[i]*1024.0; //1024 to get out of image region
    y1=y0+sin_theta[i]*1024.0;

    //Find polygon segment that this intersects
    psave=p0; //To make sure don't go around more than once
    while((isect=do_segments_intersect(
				       (float)(p0->i), (float)(p0->j),
                                       (float)(p1->i), (float)(p1->j),
                                       (float)(x0), (float)(y0),
                                       (float)(x1), (float)(y1),
                                       &tmpx,&tmpy)
           )==0){ //0 means they don't intersect
      p0=p1;
      p1=p1->next;
      if(p1==NULL)p1=start;
      if(p0==psave){ //Didn't find any intersection for this theta.  Our
        //centroid is probably not inside the polygon.
        //printf("No intersection, returning NULL\n");
	tmpx=((float)x0);
	tmpy=((float)y0); //Return radius of zero
	break;

      }
    }
    //printf("%i %e, %e\n",i,tmpx,tmpy);
    x1=((double)tmpx)-x0;
    y1=((double)tmpy)-y0;
    r_vs_theta[i]=(float)(sqrt( x1*x1 + y1*y1));
  }

  return CELLID_OK;
}

/***********************************************************/
/**
 * @brief Builds a contour from the 128 radii in r_vs_theta.
 *
 * Used to draw the contours of the annuli (one pixel outside, one to three
 * inside) and of the local background.
 *
 * @return The contour, or NULL if a point or the tables of sines and cosines
 *         could not be reserved (the points made are freed). It never
 *         returned NULL before, so NULL means only that.
 *
 * @ingroup geometry
 */
struct point *boundary_from_r_vs_theta(void){

  struct point *p;
  struct point *pstart;

  int i;

  if ((sin_theta==NULL)||(cos_theta==NULL)){
    if (fill_cos_sin_arrays()!=CELLID_OK) return NULL; //Out of memory
  }

  p=point_malloc();
  if (p==NULL) return NULL; //Out of memory
  p->next=NULL;
  p->prev=NULL;
  pstart=p;

  for(i=0;i<n_points_r_vs_theta;i++){
    (p->i)=((int)(r_vs_theta[i]*((float)cos_theta[i])+centroid_x+0.5));
    (p->j)=((int)(r_vs_theta[i]*((float)sin_theta[i])+centroid_y+0.5));
    //Make next boundary point
    p->next=point_malloc();
    if (p->next==NULL){ //Out of memory: free the points made
      point_list_free(pstart);
      return NULL;
    }
    ((p->next)->prev)=p;
    p=p->next;
  }
  //Close up list (we've made one too many points)
  p=p->prev;
  point_free(p->next);
  p->next=NULL;

  //Return start of list
  return pstart;

}

/***********************************************************/
/**
 * @brief Fills the table of integrate_gaussian_from_0_to_x().
 *
 * Until 1.6.0 this was part of integrate_gaussian_from_0_to_x(), which
 * returns a number and so cannot say that the table failed:
 * calculate_volume() calls this first and returns the error.
 *
 * @return CELLID_OK, or CELLID_ERR_INTERNAL if the table could not be
 *         reserved (then it stays NULL).
 * @ingroup geometry
 */
static cellid_status fill_gaussian_integral(void){
  double dz,z,sum,invnorm;
  int i;

    gaussian_integral=(double *)cellid_malloc(sizeof(double)*
				       gaussian_integral_nbins);
    if (gaussian_integral==NULL) return CELLID_ERR_INTERNAL; //Out of memory
    dz=(max_gaussian_integral)/((double)gaussian_integral_nbins);
    gaussian_integral_bin_width=((float)dz);
    invnorm=1.0/sqrt(2.0*3.1415926535);
    z=dz/2.0; //start in middle of bin
    sum=0.0;
    for(i=0;i<gaussian_integral_nbins;i++){
      //      sum+=(dz*invnorm*exp(-z*z/2.0));
      sum+=(dz*invnorm/sqrt(1.0+z*z));
      gaussian_integral[i]=sum;
      z+=dz;
    }
  return CELLID_OK;
}

/***********************************************************/
/**
 * @brief Volume and surface of a cell from the distance of each interior pixel
 * to the contour (con.vol, sphere.vol, a.surf).
 *
 * @par Columns of out_all
 * con.vol and sphere.vol; called again on the contour one pixel outside,
 * its sphere volume minus sphere.vol gives a.surf
 * (calculate_global_stats_from_interior_and_boundary()).
 *
 * @return CELLID_OK, or CELLID_ERR_INTERNAL if the table of
 *         integrate_gaussian_from_0_to_x() or a scratch array could not be
 *         reserved; then the outputs are not written. Until 1.6.0 it
 *         returned 1, which no caller read.
 *
 * @ingroup geometry
 */
cellid_status calculate_volume(const struct images *images,struct point *p_interior,
		     struct point *p_boundary,
		     float *v_sphere_out,
		     float *v_cone_out,
		     float *v_eff_1_out,
		     float *v_eff_2_out,
		     float *v_eff_3_out,
		     float *v_eff_4_out,
		     float *v_eff_5_out,
		     float *v_eff_6_out
		     ){
  //For every pixel calculate its minimum distance to the boundary.
  //This method is actually the volume of a cone. The volume of a
  //cone is (1/3)*(Area_base*height). For the case of a sphere, the
  //volume of half the sphere is (2/3*Area_base*height). So I scale
  //my result by 2.0 at the end to match a sphere (and also an
  //ellipsoid I think).

  int ix,iy,u,uh;
  struct point *p1;
  struct point *p2;

  int ix_min,iy_min,ix_max,iy_max,xmax_cell,ymax_cell;
  float *height=NULL;
  float *height0=NULL;

  float wt;
  float ht,ht_max;

  int dx,dy;
  int dist_min2,dist_cur2;
  int dist_min2_start;

  float v_cone;
  float v_sphere;
  float v_eff1,v_eff2,v_eff3,v_eff4,v_eff5,v_eff6;

  //For calculating effective volume observed by cross section
  float del_z=0.227; //Pixel size in microns
  float sigma_a=0.2; //sigma in microns of beam width
  float sigma_b=0.6;
  float sigma_c=1.0;
  float sigma_d=1.4;
  float sigma_e=1.8;

  float gauss_weight;

  sigma_a/=del_z; //Width in pixel units
  sigma_b/=del_z;
  sigma_c/=del_z;
  sigma_d/=del_z;
  sigma_e/=del_z;
  gauss_weight=((float)(sqrt(2.0*3.1415926)));

  //Table of integrate_gaussian_from_0_to_x(), which can't return an error
  if (gaussian_integral==NULL){
    if (fill_gaussian_integral()!=CELLID_OK) return CELLID_ERR_INTERNAL; //Out of memory
  }

  //During loop over interior, keep track of min and max of {ix,iy} so
  //can make another array to keep track of heights.
  if (work_array==NULL){
    work_array=(int *)cellid_malloc(images->xmax_ymax*sizeof(int));
    if (work_array==NULL) return CELLID_ERR_INTERNAL; //Out of memory
  }
  ix_min=2*images->xmax;
  iy_min=2*images->ymax;
  ix_max=-images->xmax;
  iy_max=-images->ymax;

  v_cone=0.0;
  dist_min2_start=images->xmax_ymax;
  for(p1=p_interior;p1!=NULL;p1=p1->next){
    ix=(p1->i);
    iy=(p1->j);
    if ((ix<0)||(iy<0)||(ix>=images->xmax)||(iy>=images->ymax)) continue;
    if (ix<ix_min)ix_min=ix;
    if (iy<iy_min)iy_min=iy;
    if (ix>ix_max)ix_max=ix;
    if (iy>iy_max)iy_max=iy;

    u=(iy*images->xmax+ix);
    //Loop over boundary points to find minimum distance to this point
    dist_min2=dist_min2_start;
    for(p2=p_boundary;p2!=NULL;p2=p2->next){
      dx=(p2->i)-ix;
      dy=(p2->j)-iy;
      dist_cur2=dx*dx+dy*dy;
      if (dist_cur2<dist_min2)dist_min2=dist_cur2;
    }

    work_array[u]=dist_min2;

  }

  //Now combine a bunch of spheres where sphere_i is centered on point
  //i and has a radius sqrt(dist_min) for that point. The combination is
  //to set the height of each point to the maximum of all the radii.

  //Create an array to keep track of heights
  xmax_cell=(ix_max-ix_min)+1;
  ymax_cell=(iy_max-iy_min)+1;
  height=(float *)cellid_malloc(xmax_cell*ymax_cell*sizeof(float));
  height0=(float *)cellid_malloc(xmax_cell*ymax_cell*sizeof(float));
  if ((height==NULL)||(height0==NULL)){ //Out of memory
    free(height0);
    free(height);
    return CELLID_ERR_INTERNAL;
  }
  for(uh=0;uh<xmax_cell*ymax_cell;uh++){
    height[uh]=0.0;
  }
  //add 1.0 to heights and initialize height0[] and calculate v_cone
  for(p1=p_interior;p1!=NULL;p1=p1->next){
    ix=(p1->i);
    iy=(p1->j);
    if ((ix<0)||(iy<0)||(ix>=images->xmax)||(iy>=images->ymax)) continue;
    uh=(iy-iy_min)*xmax_cell+(ix-ix_min);
    u=iy*images->xmax+ix;
    ht=(float)sqrt((double)work_array[u])+1.0; //Add 1.0 so boundaries aren't 0
    height0[uh]=(ht*ht); //Squared again

    //Keep track of spherical volume as determined from a cone. (Ie,
    //that's the 4x correction factors (2 to go from cone to half-sphere,
    //and 2 to go from half sphere to sphere)
    //(subtracting .5 for cone seems to work better.)
    if (ht>1.1){ //don't weight middle slice
      v_cone+=(4.0*(ht-.5));
    }else{
      v_cone+=(ht-.5);
    }
  }

  //For every pixels calculate its height^2 as the maximum over all other
  //pixels of R^2-dist^2 where dist is distance from center of the other
  //pixels and R is their height
  for(p1=p_interior;p1!=NULL;p1=p1->next){
    ix=(p1->i);
    iy=(p1->j);
    if ((ix<0)||(iy<0)||(ix>=images->xmax)||(iy>=images->ymax)) continue;
    uh=(iy-iy_min)*xmax_cell+(ix-ix_min);
    ht_max=-1.0;
    for(p2=p_interior;p2!=NULL;p2=p2->next){
      dx=(p2->i)-ix;
      dy=(p2->j)-iy;
      dist_cur2=dx*dx+dy*dy;
      u=((p2->j)-iy_min)*xmax_cell+((p2->i)-ix_min);

      ht=(float)(height0[u]-dist_cur2);
      if(ht<=0.0)ht=0.0;
      if (ht>ht_max)ht_max=ht;
    }
    height[uh]=((float)sqrt((double)ht_max));
  }

  //Sum up the heights to get volume of sphere in voxels
  //Also calculate effective volume in different ways.
  v_sphere=0.0;
  v_eff1=0.0;
  v_eff2=0.0;
  v_eff3=0.0;
  v_eff4=0.0;
  v_eff5=0.0;
  v_eff6=0.0;
  for(p1=p_interior;p1!=NULL;p1=p1->next){
    ix=(p1->i);
    iy=(p1->j);
    if ((ix<0)||(iy<0)||(ix>=images->xmax)||(iy>=images->ymax)) continue;
    uh=(iy-iy_min)*xmax_cell+(ix-ix_min);
    ht=height[uh];
    v_sphere+=ht;

    if (ht<2.0){
      v_eff1+=ht;
    }else{
      v_eff1+=2.0;
    }
    //if (ht<4.0){
    //  v_eff2+=ht;
    //}else{
    //  v_eff2+=4.0;
    //}
    //if (ht<6.0){
    //  v_eff3+=ht;
    //}else{
    //  v_eff3+=6.0;
    //}
    wt=integrate_gaussian_from_0_to_x(ht,sigma_a);
    v_eff2+=wt;
    wt=integrate_gaussian_from_0_to_x(ht,sigma_b);
    v_eff3+=wt;
    wt=integrate_gaussian_from_0_to_x(ht,sigma_c);
    v_eff4+=wt;
    wt=integrate_gaussian_from_0_to_x(ht,sigma_d);
    v_eff5+=wt;
    wt=integrate_gaussian_from_0_to_x(ht,sigma_e);
    v_eff6+=wt;

    //test-test-test-test
    //u=iy*xmax+ix;
    //work_array[u]=(int)(1000.0*height[uh]);
  }
  //Scale by two for lower half
  v_sphere*=2.0;
  v_eff1*=2.0;
  v_eff2*=(2.0*gauss_weight*sigma_a);
  v_eff3*=(2.0*gauss_weight*sigma_b);
  v_eff4*=(2.0*gauss_weight*sigma_c); //Make so pixel at z=0 gets weight 1
  v_eff5*=(2.0*gauss_weight*sigma_d);//not weight 1/sqrt(2*pi)/sigma which
  v_eff6*=(2.0*gauss_weight*sigma_e);//is what integrate_gaussian...() does

  free(height);
  free(height0);

  (*v_sphere_out)=v_sphere;
  (*v_cone_out)=v_cone;
  (*v_eff_1_out)=v_eff1;
  (*v_eff_2_out)=v_eff2;
  (*v_eff_3_out)=v_eff3;
  (*v_eff_4_out)=v_eff4;
  (*v_eff_5_out)=v_eff5;
  (*v_eff_6_out)=v_eff6;

  return CELLID_OK;
}

/***********************************************************/
/**
 * @brief Integral of a Gaussian from 0 to x, from a table; used by
 * calculate_volume().
 *
 * @ingroup geometry
 */
float integrate_gaussian_from_0_to_x(float x,float sigma){
  //Return integral of gaussian from 0 to x. (It's
  //the integral of (1/sqrt(2*pi)/sigma*exp(-x**2/2.0/sigma**2) from 0 to x.)
  //(so for x very large it goes to .5 and x very negative it goes to -.5)
  //Do it by simply tabulating sum of
  //1/sqrt(2*pi)*exp(-z**2/2) and then doing
  //z=x/sigma, d(x/sigma)=dz....

  int i;

  float absx;
  float integral;

  //The table is filled by calculate_volume(), the only caller, before the
  //first call (fill_gaussian_integral()).

  if (sigma<=0.0){
    return 0.0;
  }
  if (x==0.0){
    return 0.0;
  }
  if (x<0.0){
    absx=-x;
  }else{
    absx=x;
  }
  absx/=sigma;

  i=(int)(absx/gaussian_integral_bin_width);
  if (i>=gaussian_integral_nbins){
    //    return 0.5; //Integral goes to .5 since is normalized so
    //integral from -inf to inf is 1.
    integral=((float)gaussian_integral[gaussian_integral_nbins-1]);
    return integral;
  }
  integral=((float)gaussian_integral[i]);
  if (x<0.0){
    integral=-integral;
  }
  return integral;
}

/***********************************************************/
/**
 * @brief Perimeter, axes and volume from the 128 radii of r_vs_theta.
 *
 * The perimeter is that of the 128-vertex polygon (perim, within 2% of a circle
 * of equal area on round cells, C30); the major and minor axes are sums of
 * opposite radii; the volume is that of the solid of rotation.
 *
 * @param flag       1 to compute everything.
 * @param circ_out   Receives the perimeter.
 * @param major_out1 Receives the major axis.
 * @param minor_out1 Receives the minor axis.
 * @param major_out2 Receives the second estimate of the major axis.
 * @param minor_out2 Receives the second estimate of the minor axis.
 * @param vrot_out   Receives the volume of rotation.
 *
 * @par Columns of out_all
 * perim (circ_out), maj.axis (major_out1), min.axis (minor_out1) and rot.vol
 * (vrot_out). The second estimates of the axes are not written.
 *
 * @ingroup geometry
 */
void statistics_from_r_vs_theta(int flag,
				float *circ_out,
				float *major_out1,
				float *minor_out1,
				float *major_out2,
				float *minor_out2,
				float *vrot_out){

  //Using r_vs_theta find the circumference as well as the
  //major and minor axis lengths. The major axis is the longest
  //segment that goes through the center and is attached at the
  //boundaries, and the minor is the length of the segment that's
  //perpendicular to the major (not necessarily the smallest segment).

  //The first (major,minor) pair are calculated by finding largest
  //segment and then minor is 90degrees away. The second pair is
  //done by calculating smallest and then major is 90 degrees away.

  //Assume that r_vs_theta[] is already calculated.

  int i,j;
  int i_max,i_min;
  float major,minor;
  float tmp;

  double circ;
  double cos_dtheta;
  double ds;
  double r1,r2;

  double vrot;
  double dtmp;

  int n_180;
  int n_90;

  if ((sin_theta==NULL)||(cos_theta==NULL)){
    fill_cos_sin_arrays();
  }

  n_180=(n_points_r_vs_theta/2);
  n_90=(n_points_r_vs_theta/4);

  //Find largest and smallest segments
  minor=1.0e30;
  major=-999.0;
  i_max=-1;
  i_min=-1;
  for(i=0;i<n_180;i++){
    j=i+n_180;
    //j marks point 180 degrees away from i.
    //(Note that j should always be less than n_points_r_vs_theta.)
    tmp=r_vs_theta[i]+r_vs_theta[j];
    if (tmp>major){
      major=tmp;
      i_max=i;
    }
    if (tmp<minor){
      minor=tmp;
      i_min=i;
    }
  }

  //We're going to return two (major,minor) pairs. The first uses
  //the major axis found and above and makes the minor 90 degrees away.
  //The second uses the minor above and makes the major axis 90 degres
  //away.
  (*major_out1)=major;
  j=(i_max+n_90);
  if (j>=n_180){
    j=(i_max-n_90);
    if (j<0)j=0; //Just in case some integer division stuff leads here.
  }
  i=j+n_180;
  (*minor_out1)=r_vs_theta[i]+r_vs_theta[j];

  if (flag==0) return; //Only want minor_out1 and major_out1


  //And now do the other way
  (*minor_out2)=minor;
  j=(i_min+n_90);
  if (j>=n_180){
    j=(i_min-n_90);
    if (j<0)j=0; //Just in case some integer division stuff leads here.
  }
  i=j+n_180;
  (*major_out2)=r_vs_theta[i]+r_vs_theta[j];

  //And now the circumference and volume of rotation about major axis
  cos_dtheta=cos(dtheta);
  circ=0.0;
  vrot=0.0;
  for(i=0;i<n_points_r_vs_theta;i++){

    //For circumference
    j=i+1;
    if (j==n_points_r_vs_theta)j=0;

    r1=(double)r_vs_theta[i];
    r2=(double)r_vs_theta[j];
    ds=sqrt(r1*r1+r2*r2-2.0*r1*r2*cos_dtheta);
    circ+=ds;

    //For volume of rotation about major axis
    j=i-i_max; //Rotating about major axis.
    if (j<0)j+=n_points_r_vs_theta;
    dtmp=fabs(sin_theta[j]);
    vrot+=(dtmp*r1*r1*r1);
  }
  //vrot should be (assuming azimuthal symmetry)
  // 2pi/3*integral_0_pi{sin(theta)r**3dtheta} but above we did
  // integral_0_(twopi){|sin(theta)|r**3dtheta}.
  //Assuming that the cell is symmetric, then we just did twice
  //the actual integral. So scale here by pi/3 intead of 2pi/3
  vrot*=((3.1415926535/3.0)*dtheta);

  (*circ_out)=((float)circ);
  (*vrot_out)=((float)vrot);

  return;
}
