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
 * Code that nothing calls (module legacy, docs/developer/reorganization.md).
 * The functions were moved here verbatim from segment.c, fl_dist.c and nums.c,
 * in their original order; they are removed in 2.0.0 (M16).
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <inttypes.h>  // PRIiPTR, as in segment.c

#include "core/state.h"
#include "segmentation/segmentation.h"  // struct found_cells
#include "geometry/geometry.h"
#include "measurements/measurements.h"
#include "output/output.h"
#include "regions/regions.h"
#include "fit.h"
#include "legacy.h"

//The map of marked pixels of the code here (struct overlap_map,
//geometry/geometry.h). It used the global variables over and overlap_value,
//which became an argument in 1.6.0; this code has its own, as nothing calls it.
static struct overlap_map legacy_map;

/* Copies of the constants of the files the code comes from, with the same
 * text: they are private to those files today. */
#define twopi 2.0*3.1415926535           /* segment.c */
#define isect_max 1000                   /* segment.c */
#define ccd_floor 128.0                  /* segment.c */
#define overlap_value_max 254            /* segment.c */
#define max_points_in_list 50000         /* fl_dist.c */
#define max_label 30000                  /* fl_dist.c */
#define xdim 4                           /* nums.c */
#define ydim 6                           /* nums.c */

/* From segment.c */

/*****************************************************************/
/**
 * @brief Not used: no function of Cell-ID calls fix_spirals() (M16).
 *
 * @ingroup legacy
 */
struct point *fix_spirals(struct point *p_begin){
  //Remove cells that kind of spiral inwards a few points but removing
  //points at the end of the list.  If the penultimate point is closer to
  //the first than the last, then we make that the last point.  Similarly
  //for the third to last, if the penultimate is closer than the last, etc.
  //Note we could just have easily have compared the last point to the first
  //instead of the first to the last, so there's some arbitrariness here.

  //I'm not sure this is such a good idea since it can remove an entire list
  //of cells.


  struct point *p;
  struct point *ptmp;
  float d1,d2;
  int a,b;

  a=(p_begin->i);
  b=(p_begin->j);

  p=p_begin;
  while((p->next)!=NULL){
    p=p->next;
  }
  d1=(float)( ((p->i)-a)*((p->i)-a) + ((p->j)-b)*((p->j)-b) );
  ptmp=p->prev;
  while(ptmp!=NULL){
    d2=(float)( ((ptmp->i)-a)*((ptmp->i)-a) + ((ptmp->j)-b)*((ptmp->j)-b) );
    if(d2<=d1){ //penultimate is closer than last point
      d1=d2;  //d1 is now distance of last point to start point
      ptmp->next=NULL; //Get rid of last point
      ptmp=ptmp->prev; //Try again
    }else{
      break;
    }
  }


  return p_begin; //Didn't adjust the start
}

/******************************************************/
/**
 * @brief Not used: no function of Cell-ID calls clean_up_tails() (M16).
 *
 * @ingroup legacy
 */
struct point *clean_up_tails(struct point *p_begin){

  struct point *start;
  struct point *ptmp;
  struct point *p;
  int isect;

  float x,y; //do_segments_intersect() wants to return intersection
  //location

  start=p_begin;
  p=start;
  while((p->next)!=NULL){
    ptmp=(p->next)->next;  //Don't want adjacent segment so skip a point
    while(ptmp!=NULL){
      if((ptmp->next)!=NULL){
	isect=do_segments_intersect(
				    (float)p->i, (float)p->j,
				    (float)p->next->i, (float)p->next->j,
				    (float)ptmp->i, (float)ptmp->j,
				    (float)ptmp->next->i, (float)ptmp->next->j,
				    &x,&y);

	if(isect==1){ //Have intersection, get rid of all points before and
	  //including p, and all points after ptmp, but keep ptmp.

	  ptmp->next=NULL; //Memory leak! (but our weird allocation
	  //scheme makes it hard to clean this up, probably won't matter....)
	  start=p->next;
	  start->prev=NULL;

	  return start;
	}
      }
      ptmp=ptmp->next;
    }
    p=p->next;
  }
  //Note if some full-cells finish with last point being equal to first,
  //then the above loop will have removed the last point, which is a nice
  //feature.

  return start;

}

/**********************************************************/
/**
 * @brief Not used. Never called: memory is freed when the program ends.
 *
 * @ingroup legacy
 */
void all_free(){
  //Free all the memory that we've allocated

  pmem_cur=pmem_start;
  pmem_cur->next=NULL;

  while((--next_block)>=0) free(mem_blocks[next_block]);

  next_block=0; //Just to be sure
  return;
}

/**********************************************************/
/**
 * @brief Not used. Never called.
 *
 * @ingroup legacy
 */
int get_data_from_text_file(char *file){
  //f is location to write the data

  FILE *fp_in;
  int i,j;
  int k;
  float tmp;

  if( (fp_in=fopen(file,"r"))==NULL ){
    printf("Couldnt open file %s.\n",file);
    return 0;
  }

  //Zero out the data to start since file might not contain every point.
  for(i=0;i<xmax_ymax;i++){
      c[i]=0.0;
  }

  //Read the data in form (i_index, j_index, data).
  //  printf("Reading data...\n");
  while(fscanf(fp_in, "%i %i %i", &i, &j, &k )==3){
    //The "l" means its a double rather than a float
    //3=number of items read
    if((i<0)||(i>=xmax)||(j<0)||(j>=ymax)){
      printf("Point out of bounds: %i %i %i.\n",i,j,k);
      return 0;
    }
    tmp=(float) k;
    c[(j*xmax+i)]=tmp;
    //    d[i][j]=tmp; //Use d[][] to find starting points.
  }

  fclose(fp_in);
  //  printf("done reading.\n");

return 1;
}

/**********************************************************/
/**
 * @brief Not used. Never called.
 *
 * @ingroup legacy
 */
void debug_test(const struct found_cells *cells,int flag){

  printf("Here_debug: %i\n",flag);fflush(stdout);
  printf("--->%" PRIiPTR "\n", (intptr_t)cells->interior_m1[0]);
  if (cells->interior_m1[0]!=NULL){
    printf("----------------: (%i,%i)\n",cells->interior_m1[0]->i,
	   cells->interior_m1[0]->j);
  }else{
    printf("\n");
  }
}

/**********************************************************/
/**
 * @brief Not used: no function of Cell-ID calls circularize_points() (M16).
 *
 * @ingroup legacy
 */
struct point *circularize_points(struct point *begin, float cut){
  //We start with the list pointed at by begin.  We calculate the value
  //of r=circumference^2/area for removing the first point and the last
  //point.  If r of either is below the value of cut, then we go ahead
  //and remove one of the points and repeat the process.  This should
  //remove weird cells that have big spikes at the end from connecting
  //the first and last points into a closed curve.
  //Note that (I believe) r is minimized for a circular shape (is 4*pi in
  //that case).  So r should always be above 4*pi, except for variations
  //from round-off errors and things being integerized, etc.


  struct point *pnew;
  struct point *p;
  struct point *psave;
  float r;
  float area;
  float circ;

  float rfirst,rlast;

  if(begin==NULL){
    return NULL;
  }

  //First try removing first point
  psave=begin;
  p=psave->next;
  if(p!=NULL){
    p->prev=NULL;
    area=area_of_cell(p);
    circ=circumference_of_cell(p);
    if(area!=0.0){
      r=circ*circ/area;
    }else{
      r=1.0e30;
    }
  }else{
    r=1.0e30;
  }
  rfirst=r;

  //Restore first point
  p->prev=psave;

  //Now try removing last point
  psave=begin;
  while(psave->next!=NULL)psave=psave->next;
  p=psave->prev; //p is now penultimate point, psave is last
  if(p!=NULL){
    p->next=NULL;
    area=area_of_cell(begin);
    circ=circumference_of_cell(begin);
    if(area!=0.0){
      r=circ*circ/area;
    }else{
      r=1.0e30;
    }
  }else{
    r=1.0e30;
  }
  rlast=r;
  //Restore point (Note p hasn't been changed from above)
  p->next=psave;

  //  printf("   Current=%e, first=%e, last=%e.\n",cut,rfirst,rlast);
  if((rfirst<cut)||(rlast<cut)){
    //Go ahead and remove first or last point
    if(rlast<rfirst){
      p->next=NULL; //Remove last (p is already pointing at penultimate point)
      pnew=begin; //pnew is now start of the new list
      r=rlast;
    }else{
      pnew=(begin->next);
      pnew->prev=NULL; //Remove first point
      r=rfirst;
    }
    return circularize_points(pnew,r); //Recursive iteration
  }else{ //Nothing to be gained by doing anything more
    return begin;
  }

}

/*****************************************************/
/**
 * @brief Not used. Only called by circularize_points(), which nothing calls.
 *
 * @ingroup legacy
 */
float area_of_cell(struct point *begin){
  //begin points to a linked list of points.  Here we find all the
  //points interior to the polygon that's formed by connecting all the
  //points pointed to by begin.  This routine is essentially identical
  //to find_interior_points() except that it only calculates the number
  //of points (also allowing fractional points).
  //(I could have somehow hacked this into find_interior_points(), but they'll
  //both probably go faster like this, and it's not as ugly.)

  struct point *p0;
  struct point *p1;

  int jmin,jmax;
  int i,k;

  float tmp;

  int isect_found;
  int isect;
  float x[isect_max];
  float y[isect_max];
  float yj,dely;
  double doub_yj;

  float area;

  if(begin==NULL){
    printf("A NULL call sent to find area!\n");
    return 0.0;
  }
  if((begin->next)==NULL){
    printf("A 1-point call sent to find area!\n");
    return 0.0;
  }

  //Find min and max value of j in the point list
  jmin=ymax;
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
  area=0.0;
  yj=((float)jmin)-0.1;
  while(yj<=(float)jmax){
    dely=0.1;
    yj+=dely;
    doub_yj=(double)yj;
    if(  (fabs(floor(doub_yj)-doub_yj))<0.001 ){
      //Don't want integer values of yj
      //since we'll have to deal with tangential overlaps at segments edges
      //(floor(x)=largest integer not greater than x (as a double))
      yj+=dely; //Step another dely
      dely=2.0*dely; //Will use for integral sum below
    }

    isect_found=0;
    for(p0=begin;p0!=NULL;p0=p0->next){
      p1=p0->next;
      if(p1==NULL)p1=begin; //Keep loop going around begin point

      isect=do_segments_intersect(
				  (float)p0->i,(float)p0->j,
				  (float)p1->i,(float)p1->j,
				  -1.0,yj,
				  (float) (xmax+1),yj,
				  (x+isect_found),
				  (y+isect_found) );

      if(isect==1){
	isect_found++;
	if(isect_found>isect_max){
	  printf("Too many intersections found.\n");
	  isect_found--;
	}
      }
    }//End loop over segment list for this value of yj

    //Make sure number found is even
    if((isect_found%2)!=0){
      printf("Odd number of intersection points in area search!!!!!\n");
      return 0.0;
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
      area+=(x[i+1]-x[i])*dely;
    }

  }//End of loop over j from jmin to jmax of segment points

  return area;

}

/***********************************************************/
/**
 * @brief Not used: no function of Cell-ID calls calculate_volume_cone_old() (M16).
 *
 * @ingroup legacy
 */
float calculate_volume_cone_old(struct point *p_interior){
  //Calculate volume by stripping off pixels one at a time at
  //the boundary. Assume that every new set of interior pixels that
  //gets shrunk down to a smaller boundary is included in every previous
  //set (at +-z distances).
  //I could do this with r_vs_theta, but I think it might be sensitive
  //to where I put the centroid.
  //We only need the boundary[] points because I want to include them
  //as part of the cell.
  //First fill over[] with all boundary and interior points.
  //next remove the boundary points. Next remove the interior
  //points that are on the edge. Continue doing that until there
  //are not points left. Add up 1 voxel for every point looked at
  //every time.
  //This method is actually the volume of a cone. The volume of a
  //cone is (1/3)*(Area_base*height). For the case of a sphere, the
  //volume of half the sphere is (2/3*Area_base*height). So I scale
  //my result by 2.0 at the end to match a sphere (and also an
  //ellipsoid I think).

  int ix,iy,u;
  int u1;
  struct point *p;

  int voxels_first;
  int voxels;
  int n_found;
  float f_voxels;
  unsigned char interior_value;
  unsigned char current_outer_value;

  int test_label;

  test_label=0;
  //The interior seems to include at least some of the boundary
  //points, so I'm only going to use the interior points here.
  //We look at neighboring points, so clear out the over[] array
  update_overlap_value(&legacy_map);
  memset(legacy_map.over,legacy_map.overlap_value,(xmax_ymax)*sizeof(unsigned char));

  update_overlap_value(&legacy_map);
  fill_overlap_array_with_point_list(&legacy_map,p_interior);
  interior_value=legacy_map.overlap_value;
  current_outer_value=interior_value; //will increment below

  voxels=0;
  voxels_first=-999;
  //Loop over interior and add good guys to voxels
  //and remove boundary points


  do {
    n_found=0;
    test_label++;
    if (test_label==5) test_label=1;
    //update_overlap_value();
    //current_outer_value=overlap_value;
    //can't use update_overlap_value since it resets over[] when it
    //overlap_value reaches its maximum.
    do{
      current_outer_value++;
      if(current_outer_value>=overlap_value_max){
	current_outer_value=2;
      }
    }while(current_outer_value==interior_value);

    for(p=p_interior;p!=NULL;p=p->next){
      ix=(p->i);
      iy=(p->j);
      //check if this guy already been removed
      if((ix>=0)&&(iy>=0)&&(ix<xmax)&&(iy<ymax)){
	u=(iy*xmax+ix);
	if (legacy_map.over[u]!=interior_value)continue;
      }else{
	continue; //Just ignore points outside boundary.
      }
      n_found++; //Sum up all the guys which are still around

      //if(test_label==1){
      //	d[u]=found_border;
      //}else{
      //	d[u]=0;
      //}

      //Check 4 neighboring squares and 4 diagonal squares
      if ((ix+1)<xmax){
	u1=u+1;             //(x+1,y+0)
	if ((legacy_map.over[u1]!=interior_value)
	    &&(legacy_map.over[u1]!=current_outer_value)){
	  legacy_map.over[u]=current_outer_value;
	  continue;
	}
	/* -->Ignore diagonal squares
	if ((iy+1)<ymax){  //(x+1,y+1)
	  u1=u+1+xmax;
	  if ((over[u1]!=interior_value)
	      &&(over[u1]!=current_outer_value)){
	    over[u]=current_outer_value;
	    continue;
	  }
	}
	if ((iy-1)>=0){    //(x+1,y-1)
	  u1=u+1-xmax;
	  if ((over[u1]!=interior_value)
	      &&(over[u1]!=current_outer_value)){
	    over[u]=current_outer_value;
	    continue;
	  }
	}
	*/

      }

      if ((ix-1)>=0){
	u1=u-1;        //(x-1,y+0)
	if ((legacy_map.over[u1]!=interior_value)
	    &&(legacy_map.over[u1]!=current_outer_value)){
	  legacy_map.over[u]=current_outer_value;
	  continue;
	}
	/* -->Ignore diagonal squares
	if ((iy+1)<ymax){  //(x-1,y+1)
	  u1=u-1+xmax;
	  if ((over[u1]!=interior_value)
	      &&(over[u1]!=current_outer_value)){
	    over[u]=current_outer_value;
	    continue;
	  }
	}
	if ((iy-1)>=0){    //(x-1,y-1)
	  u1=u-1-xmax;
	  if ((over[u1]!=interior_value)
	      &&(over[u1]!=current_outer_value)){
	    over[u]=current_outer_value;
	    continue;
	  }
	}
	*/

      }

      if ((iy+1)<ymax){  //(x+0,y+1)
	u1=u+xmax;
	if ((legacy_map.over[u1]!=interior_value)
	    &&(legacy_map.over[u1]!=current_outer_value)){
	  legacy_map.over[u]=current_outer_value;
	  continue;
	}
      }
      if ((iy-1)>=0){    //(x+0,y-1)
	u1=u-xmax;
	if ((legacy_map.over[u1]!=interior_value)
	    &&(legacy_map.over[u1]!=current_outer_value)){
	  legacy_map.over[u]=current_outer_value;
	  continue;
	}
      }

    }

    if (voxels_first<0){
      voxels_first=n_found;
    }
    voxels+=n_found;
  }while(n_found>0);

  //Scale by 2 to correct cone to a sphere and by 2 again since we want
  //the top and bottom direction. But first subtract out the first
  //voxels calculated since those are for the original image and I don't
  //want to double them.
  voxels=(voxels-voxels_first)*4+voxels_first;

  f_voxels=((float)voxels);
  return f_voxels;
}

/**********************************************/
/**
 * @brief Not used. Only calls itself; nothing else calls it.
 *
 * @ingroup legacy
 */
int mark_distance_from_boundary(struct point *p_int, int nmax){

  //Fill the over[] array so that all the points contained in
  //the list p_int[] are marked so that each successive anulus
  //away from the border towards the interior has an decreasing value
  //and increasing away from the interior.
  //How far outside the border region is given by nmax.
  //Return 0 for success.

  struct point *pnew;
  struct point *pold;
  struct point *p;

  int over_start,over_cur,over_prev;

  int u0,u;
  int ix0,iy0;
  int ix,iy;

  int bound_x[]={-1, -1, -1, 0,  0, 1, 1, 1};
  int bound_y[]={-1,  0,  1, 1, -1,-1, 0, 1};
  int nbounds=8;
  int ibounds;

  int i_in,i_tot;
  int tot_in;

  int total_tries=5;
  int i_total_tries;

  if (p_int==NULL) return 1;
  if (nmax>10){
    //Put max here since we want the over[] array values to be
    //monotonically increasing as a function of annular distance.
    //But the overlap_value gets reset if its gets too high. So
    //we just kind of chose 10 as a reasonable and low value.
    printf("In mark_distance_from_boundary() nmax (%i) is too large.\n",
	   nmax);
    return 1;
  }
  if (nmax<0) return 1;

  for(i_total_tries=0;i_total_tries<total_tries;i_total_tries++){

    //Increment overlap value to be above around 25 (to reduce chance
    //that it's not high enough to get all the way to the middle of the
    //cell)
    update_overlap_value(&legacy_map); //Bigger than every other point in over[]
    while (legacy_map.overlap_value<25) update_overlap_value(&legacy_map);

    //First mark the outer boundary
    fill_overlap_array_with_point_list(&legacy_map,p_int);
    over_start=legacy_map.overlap_value;
    pnew=p_int; //Next list to loop over
    pold=NULL;
    //Loop over pold and save all neighboring points with
    //over[]<current overlap_value to the new list and mark
    //the over[] array with over_cur. Keep going until reach nmax.
    while((legacy_map.overlap_value-over_start)<nmax){ //

      //pnew points to list of recently added points.
      //Set pold to pnew and then setup pnew for a new list
      //Make sure to free everything appropriately.
      if (pold!=p_int) point_list_free(pold);
      pold=pnew;
      pnew=(struct point *)malloc(sizeof(struct point));
      pnew->prev=NULL;

      //Update overlap value for the next exterior boundary points
      over_prev=legacy_map.overlap_value;
      update_overlap_value(&legacy_map);
      if (legacy_map.overlap_value<over_prev) break; //was reset, will start over

      for(p=pold;p!=NULL;p=p->next){
	ix0=(p->i);
	iy0=(p->j);
	if ((ix0<0)||(iy0<0)||(ix0>=xmax)||(iy0>=ymax)) continue;
	//Check all 8 boundary pixels
	u0=(iy0*xmax+ix0);
	for(ibounds=0;ibounds<nbounds;ibounds++){
	  ix=(ix0+bound_x[ibounds]);
	  iy=(iy0+bound_y[ibounds]);
	  if ((ix<0)||(iy<0)||(ix>=xmax)||(iy>=ymax)) continue;
	  u=(iy*xmax+ix);
	  if (legacy_map.over[u]<over_prev){
	    legacy_map.over[u]=legacy_map.overlap_value;
	    pnew->i=ix;
	    pnew->j=iy;
	    pnew->next=(struct point *)malloc(sizeof(struct point));
	    (pnew->next)->prev=pnew;
	    pnew=pnew->next;
	  }
	}
      }//Done with loop over pold points.
      //Terminate pnew
      if ((pnew->prev)!=NULL){
	pnew=pnew->prev;
	point_free(pnew->next);
	pnew->next=NULL;
      }else{ //Were no more points, so stop list
	pnew->next=NULL;
	break; //This last point gets free'd below
      }
    }
    if (pold!=p_int) point_list_free(pold);
    if (pnew!=p_int) point_list_free(pnew);

    if (legacy_map.overlap_value<over_start) continue;
    //The overlap_value<overstart is a hack. It avoids the case that
    //the overlap_value got reset doing the isearch++ loop. When that
    //happens the entire arrays gets re-initialized. It also ensures
    //that we can assume that the over[] array has interior-->exterior
    //points in increasing order.
    //The "continue" increments i_total_tries to try again


    //Now do a kind of similar type of thing going inward.
    over_prev=over_start;
    over_cur=over_prev-1;
    tot_in=0;
    do{
      for(p=p_int;p!=NULL;p=p->next){
	ix0=(p->i);
	iy0=(p->j);
	if ((ix0<0)||(iy0<0)||(ix0>=xmax)||(iy0>=ymax)) continue;
	//Check all 8 boundary pixels
	//Pixels with all 8 boundary pixels <= over_prev are _not_
	//on boundary, so reduce them to over_cur
	u0=(iy0*xmax+ix0);
	i_in=0;
	i_tot=0;
	for(ibounds=0;ibounds<nbounds;ibounds++){
	  ix=(ix0+bound_x[ibounds]);
	  iy=(iy0+bound_y[ibounds]);
	  if ((ix<0)||(iy<0)||(ix>=xmax)||(iy>=ymax)) continue;
	  u=(iy*xmax+ix);
	  i_tot++;
	  if (legacy_map.over[u]>over_prev) break;
	  i_in++;
	}
	if (i_in==i_tot){ //Was totally interior point
	  tot_in++;
	  legacy_map.over[u0]=over_cur;
	}
      }//Done with loop over p_int interior points.

      over_prev=over_cur;
      over_cur--;
      if (over_cur<=2) break; //Too small

    } while (tot_in>0) ;//Still have interior points to do

    if (over_cur>2){
      return 0; //done, success
    }

  } //End of the i_total_tries loop

  return 1; //Returning here means failure (i_total_tries too high)

}

/**********************************************/
/**
 * @brief Not used: no function of Cell-ID calls neighbor_interpolation() (M16).
 *
 * @ingroup legacy
 */
void neighbor_interpolation(int ix0,int iy0,
			    float centerx,float centery,
			    float *array,
			    float *prediction, float *rms){
  //Do a 2d interpolation for pixels +-2 pixels around the
  //point (ix,iy). Return predicted value and rms of residuals.

  //Fit to f(x,y)=f0+a*x+b*y+m*xy (so actually "quadratic interpolation")
  //Set coordinates so (ix,iy) is in center.
  //We're going to do fit numerically.

#define ninterp 25
  int u,u0;
  float vinterp[ninterp*ninterp];
  float dvinterp[ninterp*ninterp];
  float xinterp[ninterp*ninterp];
  float yinterp[ninterp*ninterp];
  float xyinterp[ninterp*ninterp];
  float xxinterp[ninterp*ninterp];
  float yyinterp[ninterp*ninterp];
  int nuse;
  int i,j;

  int npar=6;
  float pars[6];
  float step[]={4.0,2.0,5.0,4.0,2.0,2.0};
  float eps[]={.1,.01,.01,.01,.01,.01};

  float stepcur;
  int dir;
  float sum0,sum;
  float fpred;
  float tmp;
  float vcenter;

  int iloop,nloop;
  int idx,idy;

  float res0;
  int n0;
  int again=4; //Repeat "again" residuals, repeating each time

  double dx,dy,dr,dc,ds;
  float theta,theta0;
  float r0;

  int over0,dover;
  int iconverge;
  int nconverge=10000;

  u0=(iy0*xmax+ix0);
  vcenter=array[u0];

  //Radius and theta of initial point
  dx=((double)(ix0)-((double)centerx));
  dy=((double)(iy0)-((double)centery));
  dr=sqrt(dx*dx+dy*dy);
  dc=dx/dr;
  ds=dy/dr;
  theta0=(float)acos(dc);
  if (ds<0.0) theta0=-theta0;
  over0=legacy_map.over[u0];
  r0=((float)over0);

  nuse=0;
  for(i=(ix0-5);i<=(ix0+5);i++){
    idx=i-ix0;
    for(j=(iy0-5);j<=(iy0+5);j++){
      if ((i==0)&&(j==0)) continue; //Skip middle point
      idy=j-iy0;
      //if ((idx<=1)&&(idx>=-1)&&(idy<=1)&&(idy>=-1)) continue; //remove middle box

      u=(j*xmax+i);
      if ((u<0)||(u>=xmax_ymax)) continue; //out of bounds
      if (legacy_map.over[u]==0) continue;//0 is used to mark bad points

      //Calculate theta with respect to centroid
      dx=((double)(i)-((double)centerx));
      dy=((double)(j)-((double)centery));
      dr=sqrt(dx*dx+dy*dy);
      dc=dx/dr;
      ds=dy/dr;
      theta=(float)acos(dc);
      if (ds<0.0) theta=-theta;

      //Radial location
      dover=legacy_map.over[u]-over0;
      if ((dover>1)||(dover<-1))continue;
      xinterp[nuse]=((float)dover);

      //delta(theta)
      tmp=((float)theta)-theta0;
      if (tmp>6.0){
	tmp-=(twopi);
      }else if(tmp<-6.0){
	tmp+=(twopi);
      }
      yinterp[nuse]=tmp;

      xyinterp[nuse]=(xinterp[nuse]*yinterp[nuse]);
      xxinterp[nuse]=(xinterp[nuse]*xinterp[nuse]);
      yyinterp[nuse]=(yinterp[nuse]*yinterp[nuse]);
      vinterp[nuse]=array[u]-vcenter; //Subtract off central point
      if (array[u]>ccd_floor){
	dvinterp[nuse]=1.0/(array[u]-ccd_floor);
      }else{
	dvinterp[nuse]=0.0;
      }
      nuse++;
    }
  }
  //Only do x-fit
  //npar=3;

 start:

  if (nuse<(npar+3)){
    (*prediction)=-999.0;
    (*rms)=-999.0;
    return;
  }
  //Now loop over the parameters and step back and forth for each
  //separately, minimizing sum of squares
  pars[0]=step[0];
  pars[1]=0.0;
  pars[2]=0.0;
  pars[3]=0.0;
  pars[4]=0.0;
  pars[5]=0.0;
  //Initial calculation of chi^2
  sum0=0.0;
  for(j=0;j<nuse;j++){
    fpred=(pars[0]+
	   pars[1]*xinterp[j]+
    	   pars[2]*xxinterp[j]+
	   pars[3]*yinterp[j]+
	   pars[4]*xyinterp[j]+
  	   pars[5]*yyinterp[j]);
    tmp=(fpred-vinterp[j]);
    sum0+=(tmp*tmp*dvinterp[j]);
    //if (tmp<0.0) tmp=-tmp;
    //sum0+=tmp;
  }


  nloop=5;
  for(iloop=0;iloop<nloop;iloop++){

    for (i=0;i<npar;i++){
      dir=1; //0=right, 1=left
      stepcur=step[i];
      for(iconverge=0;iconverge<nconverge;iconverge++){

	//Do step
	if (dir==1){
	  pars[i]-=stepcur;
	}else{
	  pars[i]+=stepcur;
	}

	sum=0.0;
	for(j=0;j<nuse;j++){
	  fpred=(pars[0]+
		 pars[1]*xinterp[j]+
		 pars[2]*xxinterp[j]+
		 pars[3]*yinterp[j]+
		 pars[4]*xyinterp[j]+
		 pars[5]*yyinterp[j]);
	  tmp=(fpred-vinterp[j]);
	  sum+=(tmp*tmp*dvinterp[j]);
	  //if (tmp<0.0) tmp=-tmp;
	  //sum+=tmp;
	}
	//      printf("%i %e %e %e %e: %e %e\n",
	//     i,pars[0],pars[1],pars[2],pars[3],sum,sum0);

	//Did we improve?
	if (sum>sum0){ //no improvement, switch direction and cut step in half
	  if (dir==1){ //We've been going to the left
	    pars[i]+=stepcur; //Undo previous step
	  }else{
	    pars[i]-=stepcur;
	  }
	  dir=1-dir; //Switch direction
	  stepcur/=2.0; //Cut step inhalf
	  if (stepcur<eps[i]) break; //Check if done
	}else{
	  sum0=sum; //Save for next step
	}

      }
      if (iconverge>=nconverge){
	printf("No convergence: %i\n",i);fflush(stdout);
	return;
      }

    }
  }

  if (again>0){
    again--;
    //Remove highest residual and repeat
    res0=-1.0;
    n0=-1;
    for(j=0;j<nuse;j++){
      fpred=(pars[0]+
	     pars[1]*xinterp[j]+
	     pars[2]*xxinterp[j]+
	     pars[3]*yinterp[j]+
	     pars[4]*xyinterp[j]+
	     pars[5]*yyinterp[j]);
      tmp=(fpred-vinterp[j]);
      //if (tmp<0.0) tmp=-tmp;
      //sum=tmp;
      sum=(tmp*tmp*dvinterp[j]);
      if (sum>res0){ //res1<res0=max
	n0=j;
	res0=sum;
      }
    }
    //Remove (n0)
    xinterp[n0]=xinterp[nuse-1];
    yinterp[n0]=yinterp[nuse-1];
    vinterp[n0]=vinterp[nuse-1];
    dvinterp[n0]=dvinterp[nuse-1];
    nuse--;
    goto start;
  }


  (*prediction)=(pars[0]+vcenter);
  //(*prediction)=(float)sqrt((double)
  //			    (pars[1]*pars[1]+pars[2]*pars[2]));
  //Calculate sum of weights to get rms
  sum=0.0;
  for(j=0;j<nuse;j++){
    sum+=(dvinterp[j]);
  }
  (*rms)=((float)sqrt(((double)sum0)/((double)sum)));
  //(*rms)=(((float)sum0)/((float)nuse));

  //printf("pars: %e %e %e %e %e %e\n",
  //	 pars[0],pars[1],pars[2],pars[3],pars[4],pars[5]);


  return;
}

/**********************************************/
/**
 * @brief Not used. Only called by get_median_deviations(), which nothing
 * calls.
 *
 * @ingroup legacy
 */
int get_median(int ix, int iy,int n,float *array,float *smallest,
		 float *largest, float *median){
  //Get median of neighboring points to (ix,iy). Include the
  //8 neighboring points, but only if they're part of the same group
  //as the point (ix,iy).

  int u,u2;
  int i,j;
  int k,l;
  int iy2;

  float val;
  float sorted[50];
  int inext;
  int ind;
  int overlap_group;

  //we do +=n points
  if ((n!=1)&&(n!=2))return 1;

  inext=0;
  u=(iy*xmax+ix);

  overlap_group=legacy_map.over[u];

  for(j=-n;j<=n;j++){
    iy2=(iy+j);
    u2=iy2*xmax+(ix-(n+1)); //Will increment in i loop
    for(i=-n;i<=n;i++){
      u2++;
      if ((j==0)&&(i==0)) continue;
      if ((u2<0)||(u2>=xmax_ymax)) continue;
      if (legacy_map.over[u2]!=overlap_group) continue;
      val=array[u2];

      //Where to put it
      ind=inext;
      for(k=0;k<inext;k++){
	if (val<sorted[k]){
	  ind=k;
	  break;
	}
      }
      //Put val in the ind-th position, move everyone else up
      for(l=inext;l>ind;l--){
	sorted[l]=sorted[l-1];
      }
      sorted[ind]=val;
      inext++;
    }
  }

  //inext is how many points we found
  if (inext<=1) return 1; //flag an error

  (*smallest)=sorted[0];
  (*largest)=sorted[(inext-1)];

  //Get median
  i=(inext/2); //integer division
  j=(inext%2); //Remainder of integer division
  if (j==0){ //inext was even
    val=(sorted[i-1]+sorted[i])/2.0;
  }else{
    val=sorted[i];
  }

  (*median)=val;
  return 0;
}

/**********************************************/
/**
 * @brief Not used: no function of Cell-ID calls get_median_deviations() (M16).
 *
 * @ingroup legacy
 */
int get_median_deviations(int ix, int iy,float y0,float *array,float *dev){
  //Get median of neighboring points to (ix,iy) of
  //absolute value of deviations from the value y0.

  int u,u2;
  int i,j;
  int k,l;
  int iy2;

  float val;
  float sorted[50];
  int inext;
  int ind;
  int overlap_group;

  float median;

  inext=0;
  u=(iy*xmax+ix);

  i=get_median(ix,iy,2,array,&val,&val,&median);
  if (i>0) return 1; //error
  //median=y0;

  overlap_group=legacy_map.over[u];
  for(j=-2;j<=2;j++){
    iy2=(iy+j);
    u2=iy2*xmax+(ix-3); //Will increment in i loop
    for(i=-2;i<=2;i++){
      u2++;
      if ((j==0)&&(i==0)) continue;
      if ((u2<0)||(u2>=xmax_ymax))continue;
      if (legacy_map.over[u2]!=overlap_group) continue;
      val=fabsf(array[u2]-median);

      //Where to put it
      ind=inext;
      for(k=0;k<inext;k++){
	if (val<sorted[k]){
	  ind=k;
	  break;
	}
      }
      //Put val in the ind-th position, move everyone else up
      for(l=inext;l>ind;l--){
	sorted[l]=sorted[l-1];
      }
      sorted[ind]=val;
      inext++;
    }
  }

  //inext is how many points we found
  if (inext<=1) return 1; //Flag an error

  //Get median
  i=(inext/2); //integer division
  j=(inext%2); //Remainder of integer division
  if (j==0){ //inext was even
    val=(sorted[i-1]+sorted[i])/2.0;
  }else{
    val=sorted[i];
  }
  (*dev)=val;
  return 0;
}

/***********************************************************/
/**
 * @brief Not used. Never called.
 *
 * @ingroup legacy
 */
void sort_list_by_fl(struct point *pin){
  //Sort the list based on the value of fl[][]
  //(So assuming that fl[][] has valid data, etc.)

  struct point *pstart;
  struct point *p0;
  struct point *p1;
  float fl0,fl1;
  float tmp;
  int i,j;

  //Go to start of list
  pstart=pin;
  while ((pstart->prev)!=NULL)pstart=(pstart->prev);

  for(p0=pstart;(p0->next)!=NULL;p0=(p0->next)){
    fl0=fl[(p0->j)*xmax+(p0->i)];
    //fl0=cur_prev[p0->i][p0->j];
    for(p1=p0->next;p1!=NULL;p1=p1->next){
      fl1=fl[(p1->j)*xmax+(p1->i)];
      //fl1=cur_prev[p1->i][p1->j];
      if (fl1<fl0){
	i=p0->i;
	j=p0->j;
	(p0->i)=(p1->i);
	(p0->j)=(p1->j);
	(p1->i)=i;
	(p1->j)=j;
	tmp=fl1;
	fl1=fl0;
	fl0=tmp;
      }
    }
  }

  return;
}

/* From fl_dist.c */

/************************************************************/
/**
 * @brief Not used. Never called.
 *
 * @ingroup legacy
 */
void maximum_contiguous_pixels(float *array,
			       int xmax, 
			       int ymax,
			       struct point *p_in,
			       int **list_x_out,
			       int **list_y_out,
			       int *n_points_out){

  //Find regions of contiguous pixels above a cut within the
  //interior points pointed at by p_in. Return list in
  //list_x,list_y

  struct contiguous_search c_contiguous;
  struct contiguous_search *csearch;
  struct point *p;
  struct point *pstart;

  int i,j;
  int u;
  float array_max;
  float array_mean;
  int n_points;
  int n_regions;
  int n_contiguous,n_contiguous_max;
  float cut;
  float cut_step;
  int offset;
  int ix,iy;

  (*list_x_out)=list_x;
  (*list_y_out)=list_y;
  (*n_points_out)=0; //In case any errors, return 0 for this value

  label_cur++; //To label the current set of pixels.
  if (label_cur>max_label){
    if (work!=NULL){
      memset(work,0,(xmax*ymax)*sizeof(int));
      label_cur=1;
    }else{
      printf("Too many cell labels (%i), but no work array!!!\n",label_cur);
      exit(9);  // Exit code for an internal error (M18; was 0 until 1.5.0)
    }
  }

  *(n_points_out)=0; //In case return with no points

  csearch=&(c_contiguous);

  (csearch->data_array)=array;
  (csearch->xmax)=xmax;
  (csearch->ymax)=ymax;
  //Setup the work array to label where the interior points are
  if ((work_xmax!=xmax)||(work_ymax!=ymax)){
    free(work);
    work=(int *)malloc(xmax*ymax*sizeof(int));
    work_xmax=xmax;
    work_ymax=ymax;
    memset(work,0,(xmax*ymax)*sizeof(int));
    label_cur=1;
  }

  //Rewind point list
  for(pstart=p_in;(pstart->prev)!=NULL;pstart=(pstart->prev));

  //Label work array with the current points (also find minimum value
  //of array)
  array_max=-999.0;
  array_mean=0.0;
  n_points=0;
  for(p=pstart;(p!=NULL);p=p->next){
    ix=p->i;
    iy=p->j;
    if ((ix>=0)&&(ix<xmax)&&(iy>=0)&&(iy<ymax)){
      u=iy*xmax+ix;
      work[u]=label_cur;
      array_mean+=array[u];
      n_points++;
      if (array[u]>array_max){
	array_max=array[u];
      }
    }
  }
  if (n_points>0){
    array_mean/=((float)n_points);
  }else{
    return; //No points
  }


  (csearch->p)=pstart; //Will only check these points
  (csearch->label_array)=work;
  (csearch->label_value)=label_cur;
 
  //Vary cut and find how many contiguous regions we have above the
  //current cut value. (We're going to find the cut that maximizes the
  //_number_ of contiguous regions below the cut).

  //Set the step size to (mean-min)/npixels
  n_points=0;
  for(p=pstart;(p!=NULL);p=p->next){
    ix=(p->i);
    iy=(p->j);
    if ((ix>=0)&&(ix<xmax)&&(iy>=0)&&(iy<ymax)){
      u=iy*xmax+ix;
      if ((array[u]>=array_mean)&&(array[u]<=array_max)){
	n_points++;
      }
    }
  }
  if (n_points==0){ //Distribution must be uniform, probably don't
    //want to do anything
    return;
  }

  cut_step=(array_max-array_mean)/((float)n_points);

  (csearch->cut_behavior)=equal_to_labels_cut_below;
  cut=array_max;
  do{
    cut-=cut_step;
    (csearch->cut_low)=cut;
    do_contiguous_search(csearch);
    n_regions=(csearch->n_lists_found);
    //printf("%e-->%i\n",cut,n_regions);fflush(stdout);
    if (cut<0.0) break;
  }while(n_regions==1) ;

  cut+=(cut_step);
  (csearch->cut_behavior)=equal_to_labels_cut_above;
  (csearch->cut_high)=cut;
  do_contiguous_search(csearch);

  //Find largest region (since we've gone 1 beyond n_regions=1 cut)
  n_contiguous_max=-999;
  j=-999;
  for(i=0;i<(csearch->n_lists_found);i++){
    n_contiguous=(csearch->npoints_in_list)[i];
    if(n_contiguous>n_contiguous_max){
      n_contiguous_max=n_contiguous;
      j=i;
    }
  }
  if (n_contiguous_max>max_points_in_list){
    printf("Too many contiguous points: %i > %i (setting to %i).\n",
	   n_contiguous_max,max_points_in_list,n_contiguous_max);
    n_contiguous_max=max_points_in_list;
  }
  if (n_contiguous_max>0){
    offset=(csearch->list_start)[j];
    for(i=0;i<n_contiguous_max;i++){
      list_x[i]=*((csearch->list_found_x)+offset+i);
      list_y[i]=*((csearch->list_found_y)+offset+i);
    }
  }
  (*n_points_out)=n_contiguous_max;
  printf("%i\n",n_contiguous_max);
  
  return;
}

/************************************************************/
/**
 * @brief Not used. Never called.
 *
 * @ingroup legacy
 */
void get_gauss_2d_parameters(float *array,int xmax,int ymax,
			     float back,
                             struct point *p_in,
                             float *mean_x,float *mean_y,
			     float *sig,
			     int **list_x_out,
			     int **list_y_out,
			     int *n_points_out){
  //We're going to do a 2d-gaussian+background "fit" to the data.
  //array, xmax, ymax are the data array we're looking at.
  //p_in is a list of points in the array that we're going to use.
  //p_center is a first guess at mean_x and mean_y
  //back is the assumed level of the background. (We're just going to
  //go ahead and use whatever is passed in).

  //For the calculation we just do mean_x=average x, mean_y=average y
  //and sig=rms(r) for all points above the background

  double back_cut;
  double mu_x,mu_y;
  double f;
  int n;
  double wt;
  struct point *p;

  int ix,iy,u;

  double dr2,half_inv_sig2;
  double mu2_x,mu2_y;
  double dtmp1,dtmp2;
  double sig2;

  double sig_r,sig2_r;
  double sig_x,sig_y,sig2_x,sig2_y;

  *(mean_x)=0.0; //just in case return with error
  *(mean_y)=0.0;
  *(sig)=1.0e4; //Essentially flat

  (*list_x_out)=list_x;
  (*list_y_out)=list_y;
  (*n_points_out)=0; //In case any errors, return 0 for this value

  if (p_in==NULL){
    return;
  }

  if (back<=0.0){
    back_cut=0.0;
  }else{
    //back_cut=((double)back)+2.0*(sqrt((double)back)); //back+2 sigma
    back_cut=((double)back);
  }

  //Now do weighted average+rms for points above cut
  n=0; //number of points in averages
  wt=0.0; //sum of weights in averages
  mu_x=0.0;
  mu_y=0.0;
  sig_x=0.0;
  sig_y=0.0;
  for(p=p_in;p!=NULL;p=(p->next)){
    ix=(p->i);
    iy=(p->j);
    if ((ix>=0)&&(ix<xmax)&&(iy>=0)&&(iy<ymax)){
      u=(iy*xmax+ix);
      f=((double)array[u]);
      if (f>back_cut){
	f-=back_cut;
	n++;
	wt+=f;
	mu_x+=(((double)ix)*f);
	mu_y+=(((double)iy)*f);
	sig_x+=(((double)(ix*ix))*f);
	sig_y+=(((double)(iy*iy))*f);
      }
    }
  }
  if (n<3){ //Some minimum number of points
    return;
  }
  mu_x/=wt;
  mu_y/=wt;
  sig_x=(sig_x/wt-(mu_x*mu_x));
  sig_y=(sig_y/wt-(mu_y*mu_y));
  if ((sig_x<=0.0)||(sig_y<=0.0)){
    return;
  }else{
    sig_x=sqrt(sig_x);
    sig_y=sqrt(sig_y);
    //Assume it's circular so sig=sig_x=sig_y. But do an average
    //since it won't be perfect.
    sig_r=(sig_x+sig_y)/2.0;
  }
  //printf("First:  ---------------> (%e,%e,%e)\n",
  // mu_x,mu_y,sig_r);fflush(stdout);

  //Now as a second pass, do a weighted average based on first estimate
  //of gaussian.

  half_inv_sig2=0.5/(sig_r*sig_r);

  n=0; //number of points in averages
  wt=0.0; //sum of weights in averages
  mu2_x=0.0;
  mu2_y=0.0;
  sig2_x=0.0;
  sig2_y=0.0;
  for(p=p_in;p!=NULL;p=(p->next)){
    ix=(p->i);
    iy=(p->j);
    if ((ix>=0)&&(ix<xmax)&&(iy>=0)&&(iy<ymax)){
      u=(iy*xmax+ix);
      f=((double)array[u]);
      if (f>back_cut){
	dtmp1=((double)ix)-mu_x;
	dtmp2=((double)iy)-mu_y;
	dr2=(dtmp1*dtmp1+dtmp2*dtmp2);
	f*=exp(-dr2*half_inv_sig2);
	n++;
	wt+=f;
	mu2_x+=(((double)ix)*f);
	mu2_y+=(((double)iy)*f);
	sig2_x+=(((double)(ix*ix))*f);
	sig2_y+=(((double)(iy*iy))*f);
      }
    }
  }
  if (n<3){ //Some minimum number of points
    return;
  }
  mu2_x/=wt;
  mu2_y/=wt;
  sig2_x=(sig2_x/wt-(mu2_x*mu2_x));
  sig2_y=(sig2_y/wt-(mu2_y*mu2_y));
  if ((sig2_x<=0.0)||(sig2_y<=0.0)){
    return;
  }else{
    sig2_x=sqrt(sig2_x);
    sig2_y=sqrt(sig2_y);
    sig2_r=(sig2_x+sig2_y)/2.0;
  }
  

  //Finally, scale by 1.5 to get 67% probability roughly
  sig2_r*=1.5;

  //printf("second:    ------->(%e,%e,%e)\n",
  //mu2_x,mu2_y,sig2_r);fflush(stdout);


  *(mean_x)=((float)mu2_x);
  *(mean_y)=((float)mu2_y);
  *(sig)=((float)sig2_r);

  //Now make a list of points within one sigma of mean.
  sig2=sig2_r*sig2_r*2.0;
  n=0;
  for(p=p_in;p!=NULL;p=(p->next)){
    ix=(p->i);
    iy=(p->j);
    if ((ix>=0)&&(ix<xmax)&&(iy>=0)&&(iy<ymax)){
      u=(iy*xmax+ix);
      dtmp1=((double)ix)-mu2_x;
      dtmp2=((double)iy)-mu2_y;
      dr2=(dtmp1*dtmp1+dtmp2*dtmp2);
      if (dr2<=sig2){
	list_x[n]=ix;
	list_y[n]=iy;
	n++;
      }
    }
  }  
  (*n_points_out)=n;


  return;

}

/* From nums.c */

/************************************************************/
/**
 * @brief Not used: no function of Cell-ID calls search_data_for_number() (M16).
 *
 * @ingroup legacy
 */
int search_data_for_number(int n, int *x0, int *y0,
			    int a, int *bfi, int xmax, int ymax){
  //Search the data for the number n. Assume that the numbers are
  //marked with the number (int a). The location is returned as
  //(x0,y0).
  //bf=image of dimensions (xmax,ymax).
  //Return 0 if we found a location, 1 otherwise.
  //This search is pretty slow....

  char *p;

  int u;
  int i,j,k;
  int digit;
  int ix,iy;
  int x,y;
  int xstart,ystart;
  int check_lr;

  (*x0)=0;
  (*y0)=0;

  for(xstart=0;xstart<xmax;xstart++){
    for(ystart=0;ystart<ymax;ystart++){

      x=xstart;
      y=ystart;
      k=n; //Which number we want to use
      do{
	digit=(k%10);
	k=k/10;

	p=numbers[digit]; //Which number to look for

	for(i=xdim;i>=0;i--){
	  for(j=ydim-1;j>=0;j--){
	    u=j*xdim+i;
	    ix=x+i;
	    iy=y+j;
	    if((ix>=0)&&(ix<xmax)&&(iy>=0)&&(iy<ymax)){
	      if (*(p+u)=='#'){
		if (bfi[(iy*xmax)+ix]!=a){
		  goto next_start;
		}
	      }else{
		if (bfi[(iy*xmax)+ix]==a){
		  goto next_start;
		}
	      }
	    }else{
	      goto next_start; //Numbers don't go over bounds
	    }
	  }
	}

	x-=xdim; //Move location to left for next digit since we do first
	// digits of n first
      } while(k>0);

      //printf("Found %i at (%i,%i)\n",n,xstart,ystart);

      check_lr=0;
    check_left_right: ;
      //Before returning check that positions to the left and right
      //don't contain any numbers.
      //We're all primed to check to the left:
      for (digit=0;digit<10;digit++){
	p=numbers[digit]; //Which number to look for
 	for(i=xdim;i>=0;i--){
	  for(j=ydim-1;j>=0;j--){
	    u=j*xdim+i;
	    if (*(p+u)=='#'){
	      ix=x+i;
	      iy=y+j;
	      if((ix>=0)&&(ix<xmax)&&(iy>=0)&&(iy<ymax)){
		if (bfi[(iy*xmax)+ix]!=a)goto next_digit;
	      }
	    }
	  }
	}
	//If we're here then we found a number. Reject this position
	goto next_start;
      next_digit: ;
      }

      if (check_lr==0){
	check_lr=1;
	x=xstart+xdim;
	goto check_left_right;
      }

      //We're done if we're here
      (*x0)=xstart;
      (*y0)=ystart;
      return 0;


    next_start: ;
    }
  }

  //Didn't find number
  return 1;
}
