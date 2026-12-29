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
 * Functions of module tracking moved verbatim from segment.c
 * (docs/developer/reorganization.md).
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "core/state.h"
#include "segmentation/segmentation.h"  // struct found_cells
#include "geometry/geometry.h"
#include "core/parameters.h"
#include "core/images.h"
#include "measurements/measurements.h"
#include "tracking.h"

/* Variables moved from segment.c, used only by this module. */
float total_fluorescence[max_time];
float total_area[max_time];
float *flprev=NULL;
float *cur_prev=NULL;;
int first_cur_prev_comparison=0; //A flag for first time
float pos_sig_mean_x[max_cells];
float pos_sig_mean_y[max_cells];
float pos_sig_mean_r[max_cells];
float pos_sig_rms_r[max_cells];
float neg_sig_mean_x[max_cells];
float neg_sig_mean_y[max_cells];
float neg_sig_mean_r[max_cells];
float neg_sig_rms_r[max_cells];
int location_in_cs_array[max_cells];
int next_index=0;
int total_time=0;

/* Declarations moved from segment.c (used only inside this module). */
int combine_cells_in_cs_array(const struct images *,struct found_cells *,const struct cell_history *,int,int,int);
float diff_fl_prev(const struct images *,int,int); //For calculating offset
int total_overlap_of_all_cells(const struct overlap_map *,const struct found_cells *,int,int);

/*************************************************************/
/**
 * @brief Merges cells without a nucleus into a neighbouring cell with one
 *        (`do_recombination`).
 *
 * The criteria are the recombination_* parameters: a cell has a nucleus if
 * f.nucl / a.nucl - f.bg reaches a cut (C90); new cells after the first time
 * point can count as buds (C93); cells under 75 pixels always do (C94). The
 * merged bud stays in out_all with xpos = ypos = -999 - (mother's cellID)
 * (C91). Only cells new at the current time point are candidates (C96), and
 * a merge needs both contours within about 2 pixels (C97, in
 * combine_cells_in_cs_array()). The cut of recombination_all_new_cells
 * (type 2) sets has_nucleus = 1 for cells of the first time point, so it
 * overrides a nucleus cut checked before it (B26).
 *
 * @return Number of cells merged.
 *
 * @ingroup tracking
 */
int recombination_check(const struct images *images,struct overlap_map *map,struct found_cells *cells,const struct time_background *background,struct cell_history *tracked,int i_t0,
			                  int n_cuts,
			                  int *cut_type,
			                  int *cut_flag,
			                  float *cuts){
  //This routine runs over all the cells found in cs[] in the latest
  //position. It uses the cuts to look for good cells that have no
  //nucleus and tries to recombine them with good cells that have a
  //nucleus. It recombines what it finds and deletes the original cell.
  //It does this backwards in b->i_time all the way back to (and including)
  //i_t0.

  //The cut_types are hard-coded:
  //cut_type[]=0 is cut on f_nuc/a_nuc-back on whether it's a nucleus or not.
  //cut_type[]=1 is cut on flraw/area-back on whether it's a good cell or not.

  struct blob *b0;
  struct blob *b1;
  struct blob *btmp;
  struct point *ptmp;
  struct blob *bloop;

  int try_again=0;
  int ix,iy;
  int u,u0;

  int icut;
  int j,k;
  int has_nucleus;
  int good_cell;
  int recombine;
  int icombine;
  int flag;
  float tmp,tmp_n;
  float max_overlap;
  int isection;
  int k_remove;
  float overlap_cut=0.0;
  int overlap_value_save;

  int *cell_marker;
  int recombination_min_pixels=75;

  if (tracked->n_known<=0) return 0; //It would drop through anyway, but
  //what will malloc(0) do?!?!?!?

  cell_marker=(int *)malloc(tracked->n_known*sizeof(int));

  //Loop over every cell in the cs[] and decide where it's a good cell
  //and has a nucleus. Examine all the cuts, etc.
  //cell_marker[]=0-->bad cell
  //cell_marker[]=1-->good cell, no nucleus
  //cell_marker[]=2-->good cell, has nucleus
  for(j=0;j<tracked->n_known;j++){
    cell_marker[j]=2; //default to good cell with nucleus.
    b0=tracked->cs[j];
    //We're going to consider all previous times for this cell back to
    //and including i_t0.
    //We're looking for a good cell that has no nucleus. Keep going backwards
    //(the flags can change as you go backwards) until we have determined
    //that we have a bad cell (defaults to good) or that we have a nucleus.
    btmp=b0;
    good_cell=1;//Default to good cell with nucleus
    has_nucleus=1;

    do{
      if ((btmp->i_time)<i_t0) break; //Keep going back until get to i_t0

      //Look for all the cuts that are set for this flag type
      flag=btmp->flag;
      for(icut=0;icut<n_cuts;icut++){
	if (cut_flag[icut]==flag){ //We have a cut for this guy
	  if (cut_type[icut]==1){ //Hardcoded cut_types
	    //Is this a good cell (using flraw/area-back)
	    if ((btmp->a)<=0.0){
	      good_cell=0;
	      break;
	    }else{
	      tmp=(btmp->fluor)/(btmp->a)-background->back_pixels[btmp->i_time];
	      if (tmp<cuts[icut]){ //bad cell
		good_cell=0;
		break; //Not interested further in this cell so no more
		//cut checks necessary
	      }
	    }
	  }else if (cut_type[icut]==0){
	    //Does this cell have a nucleus
	    //(Note there can potentially be multiple cuts here. If it
	    //fails any of them we declare no nucleus)
	    tmp=(btmp->fl_nucleus3)/(btmp->area_nucleus3)-
	      background->back_pixels[btmp->i_time];
	    if (tmp<cuts[icut]){ //no nucleus
	      has_nucleus=0;
	    }
	  }else if (cut_type[icut]==2){
	    //Does this cell have a nucleus-->In this case consider
	    //all cells produced after time 0 to have NO nucleus and
	    //all produced at i_t=0 to have a nucleus.
	    for(bloop=btmp;bloop->prev!=NULL;bloop=bloop->prev);
	    if ((bloop->i_time)==0){
	      has_nucleus=1;
	    }else{
	      has_nucleus=0;
	    }
	  }

	} //End if-check if cut applies to current flag
      } //End loop over all the cuts

      if (good_cell==0){
	break; //Done with this cell
      }
      btmp=btmp->prev;
    }while(btmp!=NULL);

    //If cell is very small then always consider it a bud to be
    //recombined
    if ((b0->n)<recombination_min_pixels){
      has_nucleus=0; //Force it to look like no nucleus
    }
    //We don't want to recombine a cell that's
    //already been separated. It's already been separated if the cells exists
    //for times earlier than i_t0.
    //We got out of the above loop when
    //btmp->i_time==i_t0 (the while(btmp!=NULL) is really just a check and
    //it should never get there), so just check that there is another earlier
    //time point.
    if (btmp!=NULL){
      if(btmp->prev!=NULL){ //Is a previous time, so don't combine this guy
	has_nucleus=1; //Force to look like it has a nucleus
      }
    }

    //We've gone all the way back, check results of cuts
    if (good_cell==0){
      cell_marker[j]=0; //bad cell
    }else{
      if (has_nucleus==0){
	cell_marker[j]=1;//good cell, no nucleus
      }else{
	cell_marker[j]=2;//good cell, has nucleus
      }
    }
  } //end loop over all known cells

  printf("RECOMBINATION INFO: {ID,(0=bad,1=good, no nuc, 2=good, nuc)}\n");
  for(j=0;j<tracked->n_known;j++){
    printf("{%i,%i} ", tracked->cs[j]->index, cell_marker[j]);
  }
  printf("\n");

  //Now compare all {good cell, no nucleus} with {good cell, has nucleus}
  //to try to match who should be combined up.
  for(j=0;j<tracked->n_known;j++){
    if (cell_marker[j]!=1) continue; //1==>good_cell, no nucleus
    b0=tracked->cs[j];
    //See if b0 should be attached to b1 (assigned below)
    //Try seeing if boundary+1 overlaps any point of boundary+1 of b1.
    //This is probably faster to do by hand rather than doing the
    //r_vs_theta stuff.
    //-->Actually do it with the interior points+1. Then below, we
    //compare interior-to-interior if a cell has a previous time point,
    //and will end up (effectively)
    //doing boundary-to-boundary is cell doesn't have a previous time point.
    update_overlap_value(map);
    fill_overlap_array_with_point_list(map,b0->interior);
    //Now also include the boundary+1
    for(ptmp=(b0->boundary);ptmp!=NULL;ptmp=(ptmp->next)){
      ix=ptmp->i;
      iy=ptmp->j;
      if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	u0=iy*images->xmax+ix;
	u=u0;
	map->over[u]=map->overlap_value;
	if ((ix+1)<images->xmax){
	  u=u0+1;
	  map->over[u]=map->overlap_value;
	}
	if ((ix-1)>=0){
	  u=u0-1;
	  map->over[u]=map->overlap_value;
	}
	if ((iy+1)<images->ymax){
	  u=u0+images->xmax;
	  map->over[u]=map->overlap_value;
	}
	if ((iy-1)>=0){
	  u=u0-images->xmax;
	  map->over[u]=map->overlap_value;
	}
      }
    }

  try_again=0;
 try_again:
    recombine=0;
    tmp_n=((float)(b0->n));
    max_overlap=0.0;
    k_remove=0;
    for(k=0;k<tracked->n_known;k++){
      if (cell_marker[k]!=2) continue; //2=good_cell, has nucleus
      b1=tracked->cs[k];
      //Start with cells which are at the current time point
      if ((b0->i_time)!=(b1->i_time)) continue;

      //Go back to previous time if we can for this cell (if not
      //continue on) ("previous time" is actually i_t0-1 not the time
      //int the b1-> list because the time there might just be the
      //previous fluorescence image and we want the previous brightfield.)
      while(b1->prev!=NULL){
	b1=b1->prev;
	if (b1->i_time==(i_t0-1))break;
      }
      if (b1->i_time!=(i_t0-1)){ //We broke out of loop above because
	//we reached the end. Reset it to current time
	b1=tracked->cs[k];
      }
      isection=overlap(map,b1->interior,0,0);
      tmp=( (float) isection )/tmp_n;
      if (tmp>max_overlap){
	max_overlap=tmp;
	k_remove=k;
      }
    }

    if (max_overlap==0.0){ //Increase footprint of cell we're trying to
      //match and try again

      if (try_again>=10){
	printf("Tried 10x to match %i, giving up.\n",b0->index);
      }else{
	try_again++;
	//Add an extra ring to the boundary
	overlap_value_save=map->overlap_value;
	update_overlap_value(map);
	for(ix=0;ix<images->xmax;ix++){
	  for(iy=0;iy<images->ymax;iy++){
	    u0=iy*images->xmax+ix;
	    if (map->over[u0]==overlap_value_save){
	      //Add 4 sides
	      map->over[u0]=map->overlap_value;
	      if ((ix+1)<images->xmax){
		u=u0+1;
		map->over[u]=map->overlap_value;
	      }
	      if ((ix-1)>=0){
		u=u0-1;
		map->over[u]=map->overlap_value;
	      }
	      if ((iy+1)<images->ymax){
		u=u0+images->xmax;
		map->over[u]=map->overlap_value;
	      }
	      if ((iy-1)>=0){
		u=u0-images->xmax;
		map->over[u]=map->overlap_value;
	      }
	    }
	  }
	}

	goto try_again;
      }
    }

    if (max_overlap>overlap_cut){
      printf("Looking to combine %i with %i (%e)\n",
	           b0->index, tracked->cs[k_remove]->index, max_overlap);
      icombine=combine_cells_in_cs_array(images,cells,tracked,j,k_remove,i_t0);
      if (icombine==0){ //We totally deleted cell j
	tracked->cs[j]=tracked->cs[tracked->n_known-1];
	cell_marker[j]=cell_marker[tracked->n_known-1];
	j--;
	tracked->n_known--;
      }
    }

  } //end loop over b0

  free(cell_marker);
  return 0;
}

/*************************************************************/
/**
 * @brief Adds the measurements of one cell to another (recombination).
 *
 * Areas, sums of fluorescence, annuli and volumes are added; position and
 * shape keep the values of the receiving cell, and perim becomes the sum of
 * both perimeters (C92).
 *
 * @param i0   Index of the cell merged (the bud).
 * @param i1   Index of the cell that receives it (the mother).
 * @param i_t0 Time index.
 * @return Status code.
 *
 * @bug vacuole_area of the receiving cell is added to itself instead of
 *      adding the bud's (B17).
 *
 * @par Columns of out_all
 * Sets xpos and ypos of the merged bud to -1000 - (index of the mother),
 * written as -999 - (mother's cellID) (C91).
 *
 * @ingroup tracking
 */
int combine_cells_in_cs_array(const struct images *images,struct found_cells *cells,const struct cell_history *tracked,int i0, int i1, int i_t0){
  //Take cell cs[i0] and attach it to cs[i1]. Do it all the way back
  //to i_t0. After attaching for each time, delete that cell. If the
  //cell is totally deleted return 0 otherwise return 1;

  //This will screw-up the n_found arrays found in find_cells. That is, 
  //after calling this, you can't rely on the information from find_cell()
  //and have to run it again.

  struct blob *b0;
  struct blob *b1;


  struct point *p0;
  struct point *p1;
  struct point *p0tmp;
  struct point *p1tmp;
  struct point *p0max;
  struct point *p1max;
  struct point *p0min;
  struct point *p1min;
  struct point *p0_a;
  struct point *p0_b;
  struct point *p1_a;
  struct point *p1_b;
  struct point *ptmp;

  int i;

  unsigned int ix1,iy1,dx,dy,d,dmin,dmax;

  b0=tracked->cs[i0];
  b1=tracked->cs[i1];

  if ((b0==NULL)||(b1==NULL)){
    printf("**************************************\n");
    printf("*** Tried attaching NULL cells together!\n");
    printf("*** This shouldn't ever happen!\n");
    printf("**************************************\n");
    return 1;
  }
  printf("Attaching cell %i to cell %i and flagging cell %i.\n",
	 b0->index,b1->index,b0->index);

  if ((b0->i_time)!=(b1->i_time)){
    printf("Tried to combine two cells from different i_t!\n");
    return 1; //Do nothing
  }

  //First try to attach boundaries. If this fails then do nothing.
  //Remove all points within distance 2 of the other side.
  p0=b0->boundary; //May change
  p1=b1->boundary;
  //Start by circularizing both boundaries
  for (p0tmp=p0;p0tmp->next!=NULL;p0tmp=p0tmp->next);
  p0tmp->next=p0;
  p0->prev=p0tmp;
  for (p1tmp=p1;p1tmp->next!=NULL;p1tmp=p1tmp->next);
  p1tmp->next=p1;
  p1->prev=p1tmp;
  //Now find two points farthest apart to start
  dmax=0;
  for(p1tmp=p1;p1tmp->next!=p1;p1tmp=p1tmp->next){
    ix1=p1tmp->i;
    iy1=p1tmp->j;
    for(p0tmp=p0;p0tmp->next!=p0;p0tmp=p0tmp->next){
      dx=(p0tmp->i)-ix1;
      dy=(p0tmp->j)-iy1;
      d=(dx*dx+dy*dy);
      if (d>dmax){
	dmax=d;
	p0max=p0tmp;
	p1max=p1tmp;
      }
    }
  }
  //Now start at the maxima and find first points in either direction
  //whose distance is < 2 away from p0.
  p0_a=NULL;
  p1_a=NULL;
  for(p1tmp=p1max;p1tmp->next!=p1max;p1tmp=p1tmp->next){
    ix1=p1tmp->i;
    iy1=p1tmp->j;
    dmin=images->xmax*images->ymax+1; //default to something high
    for(p0tmp=p0;p0tmp->next!=p0;p0tmp=p0tmp->next){
      dx=(p0tmp->i)-ix1;
      dy=(p0tmp->j)-iy1;
      d=(dx*dx+dy*dy);
      if (d<dmin){
	dmin=d;
	p0min=p0tmp;
	p1min=p1tmp;
      }
    }
    //Find first point with distance<2 going in this direction.
    if (dmin<=5){
      p0_a=p0min; //First combine point
      p1_a=p1min;
      break; //Go other direction now
    }
  }
  if ((p0_a==NULL)||(p1_a==NULL)){
    printf("Cells too far apart to combine\n");
    //de-circularize before returning
    (p0->prev)->next=NULL;
    p0->prev=NULL;
    (p1->prev)->next=NULL;
    p1->prev=NULL;
    return 1;
  }

  //Now do the same going the other direction around p1
  p0_b=NULL;
  p1_b=NULL;
  dmin=images->xmax*images->ymax+1;
  for(p1tmp=p1max;p1tmp->prev!=p1max;p1tmp=p1tmp->prev){
    ix1=p1tmp->i;
    iy1=p1tmp->j;
    dmin=images->xmax*images->ymax+1;
    for(p0tmp=p0;p0tmp->next!=p0;p0tmp=p0tmp->next){
      dx=(p0tmp->i)-ix1;
      dy=(p0tmp->j)-iy1;
      d=(dx*dx+dy*dy);
      if (d<dmin){
	dmin=d;
	p0min=p0tmp;
	p1min=p1tmp;
      }
    }
    //Find first point with distance<2 going in this direction around p1
    if (dmin<=5){
      p0_b=p0min; //First combine point
      p1_b=p1min;
      break;
    }
  }
  if ((p0_b==NULL)||(p1_b==NULL)){
    printf("Cells too far apart to combine\n");
    //de-circularize before returning
    (p0->prev)->next=NULL;
    p0->prev=NULL;
    (p1->prev)->next=NULL;
    p1->prev=NULL;
    return 1;
  }

  //Check if the same point was found
  if (p0_a==p0_b)p0_b=p0_a->prev; //Put p0_b is upstream of p0_a,
  //so far p0_a,p0_b directionality has been irrelevant. Below however
  //we're assuming than when we go from a->b on p0 we cross p0max, which
  //implies that p0_b is after p0_a. The opposite is true for the p1 loop
  //where above we've made it so that p1_b should be downstream of p1_a.
  if (p1_a==p1_b)p1_b=p1_a->next; //but p1_b is downstream of p1_a

  //Delete all points between p1_a and p1_b (exclusive)
  p0tmp=p1_a->next;
  while(p0tmp!=p1_b) {
    p1tmp=p0tmp;
    p0tmp=p0tmp->next;
    point_free(p1tmp);
  }
  //We're going to connect p1_a to p0_a and p1_b to p0_b
  //Make sure the p0 loop is in the right direction. The right
  //direction is when we go from p0_a to p0_b we cross p0max.
  ix1=0;
  for(p0tmp=p0_a;p0tmp!=p0_b;p0tmp=p0tmp->next){
    if (p0tmp==p0max){
      ix1=1;
      break;
    }
  }
  if (ix1==0){ //Need to reverse direction of p0 loop.
    p0tmp=p0_a;
    do{
      ptmp=p0tmp->next;
      p0tmp->next=p0tmp->prev;
      p0tmp->prev=ptmp;
      p0tmp=ptmp;
    }while(p0tmp!=p0_a);
  }
  //Delete all points between p0_b and p0_a (exclusive)
  p0tmp=p0_b->next;
  while(p0tmp!=p0_a){
    p1tmp=p0tmp;
    p0tmp=p0tmp->next;
    point_free(p1tmp);
  }
  //connect up the lists
  p1_a->next=p0_a;
  p0_a->prev=p1_a;
  p0_b->next=p1_b;
  p1_b->prev=p0_b;

  //De-dircularize at arbitrary place
  (p1_a->prev)->next=NULL;
  (p1_a->prev)=NULL;
  p1=p1_a;
  p1tmp=find_interior_points(images,p1);

  //Change the n_found list partially (so is screwed up after this also)
  //because we might be outputting the cells later.
  ix1=-1;
  iy1=-1;
  for(i=0;i<cells->n_found;i++){
    if (location_in_cs_array[i]==i0)ix1=i;
    if (location_in_cs_array[i]==i1)iy1=i;
  }
  if ((iy1<0)||(ix1<0)){
    printf("************** Didn't find cells in n_found arrays.\n");
  }

  //point_list_free(interior[ix1]);
  //point_list_free(boundary[ix1]);
  //point_list_free(interior[iy1]);
  //point_list_free(boundary[iy1]);
  cells->boundary[iy1]=p1;
  cells->interior[iy1]=p1tmp;
  cells->boundary[ix1]=NULL;
  cells->interior[iy1]=NULL;

  //Now loop over all the previous blobs in linked list
  do{
    b1->boundary=p1;
    b1->interior=p1tmp;
    b1->fluor+=b0->fluor;
    b1->a+=b0->a; //Won't be exactly the area because of combination
    //but is exactly the pixels used to calculate fluorescence (which I
    //added.
    b1->n+=b0->n;
    //A bunch of guys that approximately add
    b1->fluor_p1+=b0->fluor_p1;
    b1->fluor_m1+=b0->fluor_m1;
    b1->fluor_m2+=b0->fluor_m2;
    b1->fluor_m3+=b0->fluor_m3;
    b1->area_p1+=b0->area_p1;
    b1->area_m1+=b0->area_m1;
    b1->area_m2+=b0->area_m2;
    b1->area_m3+=b0->area_m3;
    b1->vacuole_fl+=b0->vacuole_fl;
    b1->vacuole_area+=b1->vacuole_area;
    b1->vol_rotation+=b0->vol_rotation;
    b1->vol_cone+=b0->vol_cone;
    b1->vol_sphere+=b0->vol_sphere;
    b1->surface_area+=b0->surface_area;
    b1->vol_eff_1+=b0->vol_eff_1;
    b1->vol_eff_2+=b0->vol_eff_2;
    b1->vol_eff_3+=b0->vol_eff_3;
    b1->vol_eff_4+=b0->vol_eff_4;
    b1->vol_eff_5+=b0->vol_eff_5;
    b1->vol_eff_6+=b0->vol_eff_6;
    b1->circumference+=b0->circumference;

    //Now delete b0. Effectively delete by making its (x0,y0) the negative
    //if the id we attached it to. We'll check for this as a flag below
    //in update_list_of_found_cells().
    b0->x=-1000.0-((float)(b1->index));
    b0->y=-1000.0-((float)(b1->index));
    //Its contour was freed or joined to b1's above, and its interior is in
    //b1's: nothing may follow them from b0 any more (B49).
    b0->boundary=NULL;
    b0->interior=NULL;
    b0=b0->prev;
    b1=b1->prev;
    if (b0==NULL) return 1;
    if (b1==NULL) return 1;
    if ((b1->i_time)<i_t0) break;

  } while(1);

  return 1;
}

/*************************************************************/
/**
 * @brief Compares, pixel by pixel, the cells found with the same pixels of the
 * previous fluorescence image.
 *
 * @ingroup tracking
 */
void next_prev_fl_comparison(const struct images *images,const struct cell_shape *shape,const struct found_cells *cells){
  //Collect information by comparing
  //pixel-by-pixel the found cells and the same
  //pixel locations in the previous image.
  int i,j;
  int k,l;
  int n;
  int u1;
  int u2;
  int offx,offy;
  float sum0,sum1;

  double mu_x,mu_y;
  double pos_mean_x;
  double pos_mean_y;
  double pos_mean_r;
  double pos_rms_r;
  double neg_mean_x;
  double neg_mean_y;
  double neg_mean_r;
  double neg_rms_r;
  double tot_pos,tot_neg;
  double curprev2;
  double dtmp1,dtmp2;

  struct point *p;

  if (flprev==NULL){
    flprev=(float *)malloc(images->xmax_ymax*sizeof(float));
    cur_prev=(float *)malloc(images->xmax_ymax*sizeof(float));
  }
  first_cur_prev_comparison++;
  if(first_cur_prev_comparison==1){
    for(i=0;i<cells->n_found;i++){
      //Set all statistics we would have calculated here to -1.0
      pos_sig_mean_x[i]=0.0;
      pos_sig_mean_y[i]=0.0;
      pos_sig_mean_r[i]=0.0;
      pos_sig_rms_r[i]=0.0;
      neg_sig_mean_x[i]=0.0;
      neg_sig_mean_y[i]=0.0;
      neg_sig_mean_r[i]=0.0;
      neg_sig_rms_r[i]=0.0;
    }
    goto save_current_as_previous;
  }

  //Calculate an offset from this image to the previous
  i=0;
  j=0;

  do{
    offx=i;
    offy=j;
    sum0=diff_fl_prev(images,i,j);
    while((sum1=diff_fl_prev(images,++i,j))<sum0){ //++i increments before call
      sum0=sum1;
    }
    i--; //Went one too far.
    if (i==offx){ //Didn't move, try other direction
      while((sum1=diff_fl_prev(images,--i,j))<sum0){ //++i increments before call
	sum0=sum1;
      }
      i++; //Went one too far.
    }

    while((sum1=diff_fl_prev(images,i,++j))<sum0){
      sum0=sum1;
    }
    j--; //Went one too far.
    if (j==offy){ //Didn't move, try other direction
      while((sum1=diff_fl_prev(images,i,--j))<sum0){
	sum0=sum1;
      }
      j++; //Went one too far.
    }

  }while((i!=offx)||(j!=offy));

  printf("offset=(%i,%i)\n",offx,offy);

  //Now calculate a "significance" of the difference. Ie, calculate
  //delta/sigma pixel by pixel. Assume sigma=sqrt(N1+N2).
  for(i=0;i<images->xmax;i++){
    for(j=0;j<images->ymax;j++){
      k=i+offx;
      l=j+offy;
      if((k<0)||(k>=images->xmax))k=i;
      if((l<0)||(l>=images->ymax))l=j;
      if(j<=2){  //For j==1 (and ~ 2) the images seem to be set to zero
        k=i;
        l=j;
      }
      //4/22/03--Changed this so doesn't divide by sum, but is
      //just difference.
      u1=(j*images->xmax+i);
      u2=(l*images->xmax+k);
      cur_prev[u1]=(images->fl[u2]-flprev[u1]);
      //	/((float)sqrt((double)((fl[k][l]+flprev[i][j]))));
    }
  }

  /*
  //asg--test
  for(i=0;i<xmax;i++){
    for(j=0;j<ymax;j++){
      c[i][j]=cur_prev[i][j]+1000.0;
    }
  }
  if(first_cur_prev_comparison==2){
    output_data_to_tif_file("tmp1.tif",0,16,"");
  }else
  if(first_cur_prev_comparison==3){
    output_data_to_tif_file("tmp2.tif",0,16,"");
  }else
  if(first_cur_prev_comparison==4){
    output_data_to_tif_file("tmp3.tif",0,16,"");
  }else
  if(first_cur_prev_comparison==5){
    output_data_to_tif_file("tmp4.tif",0,16,"");
  }
  */


  //Use the new "significance" plot to calculate some statistics for
  //each cell we found.
  for(n=0;n<cells->n_found;n++){ //Loop over all the cells

    mu_x=((double)shape->mean_x[n]);
    mu_y=((double)shape->mean_y[n]);

    pos_mean_x=0.0;
    pos_mean_y=0.0;
    pos_mean_r=0.0;
    pos_rms_r=0.0;
    neg_mean_x=0.0;
    neg_mean_y=0.0;
    neg_mean_r=0.0;
    neg_rms_r=0.0;
    tot_pos=0.0;
    tot_neg=0.0;
    for(p=cells->interior[n];p!=NULL;p=p->next){
      i=(p->i);
      j=(p->j);
      if((i>=0)&&(j>=0)&&(i<images->xmax)&&(j<images->ymax)){
	u1=(j*images->xmax+i);
	curprev2=((double)cur_prev[u1]);
	//curprev2*=curprev2;
	dtmp1=(((double)i)-mu_x);
	dtmp2=(((double)j)-mu_y);

	//if (cur_prev[i][j]>((float)sqrt((double)(fl[i][j])))){
	if (cur_prev[u1]>0.0){
	  pos_mean_x+=(dtmp1*curprev2);
	  pos_mean_y+=(dtmp2*curprev2);
	  pos_mean_r+=(sqrt(dtmp1*dtmp1+dtmp2*dtmp2)*curprev2);
	  pos_rms_r+=((dtmp1*dtmp1+dtmp2*dtmp2)*curprev2);
	  tot_pos+=curprev2;
	}else{// if (cur_prev[i][j]<=0.0){
	  neg_mean_x+=(dtmp1*curprev2);
	  neg_mean_y+=(dtmp2*curprev2);
	  neg_mean_r+=(sqrt(dtmp1*dtmp1+dtmp2*dtmp2)*curprev2);
	  neg_rms_r+=((dtmp1*dtmp1+dtmp2*dtmp2)*curprev2);
	  tot_neg+=curprev2;
	}
      }
    }

    if (tot_pos>0.0){
      pos_mean_x/=tot_pos;
      pos_mean_y/=tot_pos;
      pos_mean_r/=tot_pos;
      pos_rms_r=(pos_rms_r/tot_pos-(pos_mean_r*pos_mean_r));
      if (pos_rms_r>=0.0){
	pos_rms_r=sqrt(pos_rms_r);
      }else{
	printf("Negative positive RMS! (%e)\n",pos_rms_r);
      }
    }else{
      pos_mean_x=-10.0;
      pos_mean_y=-10.0;
      pos_mean_r=-10.0;
      pos_rms_r=-10.0;
    }
    if (tot_neg>0.0){
      neg_mean_x/=tot_neg;
      neg_mean_y/=tot_neg;
      neg_mean_r/=tot_neg;
      neg_rms_r=(neg_rms_r/tot_neg-(neg_mean_r*neg_mean_r));
      if (neg_rms_r>=0.0){
	neg_rms_r=sqrt(neg_rms_r);
      }else{
	printf("Negative negative RMS! (%e)\n",neg_rms_r);
      }
    }else{
      neg_mean_x=-10.0;
      neg_mean_y=-10.0;
      neg_mean_r=-10.0;
      neg_rms_r=-10.0;
    }

    pos_sig_mean_x[n]=((float)pos_mean_x);
    pos_sig_mean_y[n]=((float)pos_mean_y);
    pos_sig_mean_r[n]=((float)pos_mean_r);
    pos_sig_rms_r[n]=((float)pos_rms_r);
    neg_sig_mean_x[n]=((float)neg_mean_x);
    neg_sig_mean_y[n]=((float)neg_mean_y);
    neg_sig_mean_r[n]=((float)neg_mean_r);
    neg_sig_rms_r[n]=((float)neg_rms_r);

  }

 save_current_as_previous:
  for(i=0;i<images->xmax_ymax;i++){
    flprev[i]=images->fl[i];
  }

  return;
}

/*************************************************************/
/**
 * @brief Statistic comparing the current and the previous fluorescence image
 * for a given offset.
 *
 * @ingroup tracking
 */
float diff_fl_prev(const struct images *images,int offx, int offy){
  //Calculate a statistic to look to see if should move images
  //by overall offset. (Comparing two fluorescent images for this
  //purpose....)
  int i,j,k,l;
  int u1,u2;
  float sum;
  float tmp;
  float total;

  sum=0.0;
  total=0.0;
  for(i=2;i<images->xmax-2;i++){
    for(j=2;j<images->ymax-2;j++){
      k=i+offx;
      l=j+offy;
      if((k>=0)&&(k<images->xmax)&&(l>=0)&&(l<images->ymax)){
	u1=(j*images->xmax+i);
	u2=(l*images->xmax+k);
        tmp=(images->fl[u2]-flprev[u1]);
        sum+=(tmp*tmp);
        total+=1.0;
      }
    }
  }

  sum/=total;
  return sum;
}

/**********************************************************/
/**
 * @brief Tracking: the offset of the whole field between the previous time
 *        point and the new cells (P01), the one with the largest overlap of
 *        all the cells. A grid of steps of 10 pixels up to 250 (not for
 *        hexagonal_grid, whose regularity could give false large offsets),
 *        then steps of one pixel while the overlap grows.
 *
 * Until 1.6.0 this was part of update_list_of_found_cells(). The offset stays
 * as it was given when there was no previous image or it had no cells.
 *
 * @param parameters   The parameters (image_type).
 * @param map          The overlap map; the cells of the previous time point are
 *                     marked in it.
 * @param cells        The new cells.
 * @param tracked      The known cells.
 * @param i_t          Index of the new image.
 * @param loop_total   How many cells were known before this image.
 * @param offset_i_out The x offset, given and returned (to apply to the new cells).
 * @param offset_j_out The y offset, given and returned.
 * @ingroup tracking
 */
static void find_drift_offset(const struct parameters *parameters,struct overlap_map *map,const struct found_cells *cells,const struct cell_history *tracked,int i_t,int loop_total,int *offset_i_out,int *offset_j_out){
  struct blob *b;
  int i,j;
  int isection;
  int current_total;
  int offset_i,offset_j;
  int tmp_i,tmp_j;

  offset_i=*offset_i_out;
  offset_j=*offset_j_out;

    //Compare each current cell too all the known cells

    printf("Comparing new cells to known cells.\n");

    //Calculate an offset for the current image with the previous one

    //Prepare for calculation over intersection with all known points by
    //filling the over[] array with all the interior points from the
    //previous image
    i=0;
    if (total_time>1){ //Was a previous image at all
      //Note that we just incremented total_time above
      update_overlap_value(map);
      for(j=0;j<loop_total;j++){
	      b=tracked->cs[j];  //cs[j] is the previous time point found for cell j
	      if (b->x<=0) continue; //As a flag
	      if((b->i_time)==(i_t-1)){ //We only want the previous image
	        i++;
	        fill_overlap_array_with_point_list(map,b->interior);
	      }
      }
      //The overlap array now contains all the points found from the
      //previous image.  We now vary an offset to maximize the total overlap
      //with the current image.
    }

    if(i>0){ //If we had a previous image and there were cells
      current_total=0;

      if(parameters->image_type!=hexagonal_grid){
	      //Loop over all possible overlaps, start with big steps and focus in.
	      //Don't do this for hexagonal grid since it's regularity could lead
	      //to false, large offsets.
	      for(tmp_i=-250;tmp_i<250;tmp_i+=10){
	        //printf("%i: (%i,%i)=%i.\n",tmp_i,offset_i,offset_j,current_total);
	        for(tmp_j=-250;tmp_j<250;tmp_j+=10){
	          if((j=total_overlap_of_all_cells(map,cells,tmp_i,tmp_j))>current_total){
	            current_total=j;
	            offset_i=tmp_i;
	            offset_j=tmp_j;
	          }
	        }
	      }
      }

      tmp_i=offset_i;
      tmp_j=offset_j;

      do{
	    offset_i=tmp_i;
	    offset_j=tmp_j;
	    while(
	          (isection=total_overlap_of_all_cells(map,cells,tmp_i+1,tmp_j))>
	          current_total ){
	      current_total=isection;
	      tmp_i++;
	    }
	    if(tmp_i==offset_i){ //Didn't gain anything going right, check left
	      while(
	    	(isection=total_overlap_of_all_cells(map,cells,tmp_i-1,tmp_j))>
	    	current_total ){
	        current_total=isection;
	        tmp_i--;
	      }
	    }
	    while(
	          (isection=total_overlap_of_all_cells(map,cells,tmp_i,tmp_j+1))>
	          current_total ){
	      current_total=isection;
	      tmp_j++;
	    }
	    if(tmp_j==offset_j){ //Didn't gain anything going right, check left
	      while(
	    	(isection=total_overlap_of_all_cells(map,cells,tmp_i,tmp_j-1))>
	    	current_total ){
	        current_total=isection;
	        tmp_j--;
	      }
	    }
      } while((tmp_i!=offset_i)||(tmp_j!=offset_j)) ;

    } //If there was a previous image to calculate offset against

    //Below we put the current image in the over[] array,
    //so meaning of offsets gets reversed.
    offset_i=-offset_i;
    offset_j=-offset_j;

    printf("Offset from previous image: (%i,%i).\n",offset_i,offset_j);
    //We'll only use the offsets to calculate overlaps to match to cells
    //from previous image.

  *offset_i_out=offset_i;
  *offset_j_out=offset_j;
}

/**********************************************************/
/**
 * @brief Tracking: a new struct blob with the measurements of cell i of the
 *        current image (shape, fluorescence, nucleus, vacuole, local
 *        background), its contour and interior, and its time and channel.
 *        With a FRET image, the area and pixel count of a copy are negative.
 *
 * Until 1.6.0 this was part of update_list_of_found_cells(). A cell of a FRET
 * image not marked as an original or a copy stops Cell-ID with exit code 9.
 *
 * @param cell_fl The fluorescence measurements.
 * @param shape   The shape measurements.
 * @param cells   The found cells.
 * @param i       The cell.
 * @param i_t     Index of the image.
 * @param secs    Time in seconds since the first image.
 * @param flag    Channel (flag).
 * @param area    The area of the cell (cell_area).
 * @return The new blob; not yet in the list of known cells.
 * @ingroup tracking
 */
static struct blob *new_blob(const struct cell_fluorescence *cell_fl,const struct cell_shape *shape,const struct found_cells *cells,int i,int i_t,int secs,int flag,float area){
  struct blob *bnew;


    //Create a new "blob" pointer to put this cell data in.  Below we'll
    //decide where in the cs[] array of linked lists to put it.
    bnew=(struct blob *)malloc(sizeof(struct blob));
    bnew->next=NULL; //Will be last in the linked list one way or other
    bnew->x=shape->mean_x[i];
    bnew->y=shape->mean_y[i];
    bnew->circumference=shape->circumference[i];
    bnew->vol_rotation=shape->vol_rotation[i];
    bnew->vol_cone=shape->vol_cone[i];
    bnew->vol_sphere=shape->vol_sphere[i];
    bnew->surface_area=shape->surface_area[i];
    bnew->vol_eff_1=shape->vol_eff_1[i];
    bnew->vol_eff_2=shape->vol_eff_2[i];
    bnew->vol_eff_3=shape->vol_eff_3[i];
    bnew->vol_eff_4=shape->vol_eff_4[i];
    bnew->vol_eff_5=shape->vol_eff_5[i];
    bnew->vol_eff_6=shape->vol_eff_6[i];
    bnew->major_axis_length1=shape->major_axis1[i];
    bnew->minor_axis_length1=shape->minor_axis1[i];
    bnew->major_axis_length2=shape->major_axis2[i];
    bnew->minor_axis_length2=shape->minor_axis2[i];
    bnew->fluor=cell_fl->fluorescence[i];
    bnew->i_time=i_t;
    bnew->flag=flag;
    bnew->secs=secs;
    //Make area negative if we have a fret image and the cell we found
    //is a copy of another.
    bnew->a=area;
    bnew->n=cells->n_points[i]; //is area in pixle units (without any requirements
    //that data be in the image or anything else). bnew->a is the actual
    //number of pixels used in the fluorescence sum calculation.
    if (cells->have_fret_image==1){
      if(cells->fret_copy_type[i]==1){
	      bnew->a=(-(bnew->a));
	      bnew->n=(-(bnew->n));
      }else if(cells->fret_copy_type[i]<-1){
	      printf("The %ith cell in the current image isn't marked",i);
	      printf("whether it's an original or a copy.\n");
	      fflush(stdout);
	      exit(9);  // Exit code for an internal error (M18; was 0 until 1.5.0)
      }
    }
    bnew->interior=cells->interior[i];
    bnew->boundary=cells->boundary[i];

		bnew->x_nucleus=cell_fl->x_nucl[i]; //V1.4.5
		bnew->y_nucleus=cell_fl->y_nucl[i];

    bnew->fft_stat=shape->fft_stat[i];
    bnew->vacuole_area=cell_fl->vacuole_area[i];
    bnew->vacuole_fl=cell_fl->vacuole_fl[i];
    bnew->area_nucleus1=cell_fl->area_nucleus[i][0];
    bnew->area_nucleus2=cell_fl->area_nucleus[i][1];
    bnew->area_nucleus3=cell_fl->area_nucleus[i][2];
    bnew->area_nucleus4=cell_fl->area_nucleus[i][3];
    bnew->area_nucleus5=cell_fl->area_nucleus[i][4];
    bnew->area_nucleus6=cell_fl->area_nucleus[i][5];
    //    bnew->area_nucleus7=area_nucleus[i][6];
    //    bnew->area_nucleus8=area_nucleus[i][7];

		//V1.4 TODO
    bnew->fl_nucleus1=cell_fl->fl_nucleus[i][0];
    bnew->fl_nucleus2=cell_fl->fl_nucleus[i][1];
    bnew->fl_nucleus3=cell_fl->fl_nucleus[i][2];
    bnew->fl_nucleus4=cell_fl->fl_nucleus[i][3];
    bnew->fl_nucleus5=cell_fl->fl_nucleus[i][4];
    bnew->fl_nucleus6=cell_fl->fl_nucleus[i][5];
    //    bnew->fl_nucleus7=fl_nucleus[i][6];
    //    bnew->fl_nucleus8=fl_nucleus[i][7];
    bnew->fl_nucleus_from_search1=cell_fl->fl_nucleus_from_search[i][0];
    bnew->fl_nucleus_from_search2=cell_fl->fl_nucleus_from_search[i][1];
    bnew->fl_nucleus_from_search3=cell_fl->fl_nucleus_from_search[i][2];
    bnew->fl_nucleus_from_search4=cell_fl->fl_nucleus_from_search[i][3];
    bnew->fl_nucleus_from_search5=cell_fl->fl_nucleus_from_search[i][4];
    bnew->fl_nucleus_from_search6=cell_fl->fl_nucleus_from_search[i][5];
    //    bnew->fl_nucleus_from_search7=fl_nucleus_from_search[i][6];
    //    bnew->fl_nucleus_from_search8=fl_nucleus_from_search[i][7];

    bnew->pos_sig_mean_x=pos_sig_mean_x[i];
    bnew->pos_sig_mean_y=pos_sig_mean_y[i];
    bnew->pos_sig_mean_r=pos_sig_mean_r[i];
    bnew->pos_sig_rms_r=pos_sig_rms_r[i];
    bnew->neg_sig_mean_x=neg_sig_mean_x[i];
    bnew->neg_sig_mean_y=neg_sig_mean_y[i];
    bnew->neg_sig_mean_r=neg_sig_mean_r[i];
    bnew->neg_sig_rms_r=neg_sig_rms_r[i];
    //Stuff related to changing radius by different pixels
    bnew->area_p1=cell_fl->cell_area_p1[i];
    bnew->area_m1=cell_fl->cell_area_m1[i];
    bnew->area_m2=cell_fl->cell_area_m2[i];
    bnew->area_m3=cell_fl->cell_area_m3[i];
    bnew->fluor_p1=cell_fl->fluorescence_p1[i];
    bnew->fluor_m1=cell_fl->fluorescence_m1[i];
    bnew->fluor_m2=cell_fl->fluorescence_m2[i];
    bnew->fluor_m3=cell_fl->fluorescence_m3[i];

    //Some local background stuff
    bnew->back_p5=cell_fl->back_p5[i];
    bnew->pixels_back_p5=cell_fl->pixels_back_p5[i];
    bnew->pixels_total_p5=cell_fl->pixels_total_p5[i];
    bnew->back_phalfminor=cell_fl->back_phalfminor[i];
    bnew->pixels_back_phalfminor=cell_fl->pixels_back_phalfminor[i];
    bnew->pixels_total_phalfminor=cell_fl->pixels_total_phalfminor[i];

  return bnew;
}

/**********************************************************/
/**
 * @brief Tracking: the known cell that a new cell i overlaps most, by
 *        intersection over union, with the cells of the previous time point
 *        moved by the offset of the field (P02). With a FRET image, the
 *        copies (numbers from fret_offset on) are not compared.
 *
 * Until 1.6.0 this was part of update_list_of_found_cells().
 *
 * @param parameters       The parameters (overall_id_offset).
 * @param map              The overlap map; cell i is marked in it.
 * @param cells            The new cells.
 * @param tracked          The known cells.
 * @param i                The new cell.
 * @param i_t              Index of the image.
 * @param loop_total       How many cells were known before this image.
 * @param offset_i         The x offset of the field (find_drift_offset()).
 * @param offset_j         The y offset of the field.
 * @param I_over_U_max_out Where the largest intersection over union is left
 *                         (-1 if no known cell was compared).
 * @return The index in tracked->cs of that known cell, or -1.
 * @ingroup tracking
 */
static int best_overlap_with_known_cells(const struct parameters *parameters,struct overlap_map *map,const struct found_cells *cells,const struct cell_history *tracked,int i,int i_t,int loop_total,int offset_i,int offset_j,float *I_over_U_max_out){
  struct blob *b;
  int j;
  float I_over_U; //Intersection over union
  float I_over_U_max;
  int j_max;
  int n_p;
  int isection;
  int uon;
  int tmp_j;


	      I_over_U_max=-1.0;
	      //Prepare for calculation over intersection with all known points below
	      update_overlap_value(map); //Do each cell separately
	      fill_overlap_array_with_point_list(map,cells->interior[i]);
	      n_p=cells->n_points[i];
	      /*
	        area=area_of_cell(boundary[i]);
	        circ=circumference_of_cell(boundary[i]);
	        if(area!=0.0){
	        c_over_a1=circ*circ/area;
	        }else{
	        c_over_a1=1.0e30;
	        }
	      */
	      j_max=-1;
	      tmp_j=(fret_offset+parameters->overall_id_offset);
	      for(j=0;j<loop_total;j++){
	        //Look at previous time point.  Last time point is cs[j], however
	        //it's possible that we just added a point, so go to previous
	        //time.

					// mask_mod: the following if statement was commented out as it
					// causes cellIDs >999 to escape tracking over time frames.
	        if ((tracked->cs[j]->index)>=tmp_j){
	         //With FRET images, numbers from fret_offset on belong to the
	         //copies of the cells in the other half: a real cell never gets
	         //one (beyond it, new cells are skipped with "Too many known
	         //cells" below). Copies are matched through id_fret above, not by
	         //overlap, so skip them here. Until 1.5.1 this stopped Cell-ID
	         //with exit code 1 at the second time point (B31).
	         if(cells->have_fret_image==1) continue; //No need to compare to id's above fret_offset if using FRET image type
	        }

	        if (tracked->cs[j]->x<0) continue; //A flag for removing cells
	        for(b=tracked->cs[j];(b!=NULL)&&(b->i_time==i_t);b=b->prev);
	        if(b==NULL){ //Should never happen
	          printf("Chose a list that had no previous elements!!!\n");
	          printf("!!!!!!!!!! (%i, %i) !!!!!!!!!\n",i_t,j);
	          break;
	        }
	        isection=overlap(map,b->interior,offset_i,offset_j);
	        uon=((b->n)+n_p) - isection; //union of points
	        I_over_U=((float)isection)/((float)uon);
	        if(I_over_U>I_over_U_max){
	          I_over_U_max=I_over_U;
	          j_max=j;
	        }
	      }
	      if ((j_max<0)&&(loop_total>0)){
	        printf("Failed to find any points to compare to!\n");
	        I_over_U_max=-1.0;
	      }

  *I_over_U_max_out=I_over_U_max;
  return j_max;
}

/**********************************************************/
/**
 * @brief Tracking: matches the cells of a new time point with the known ones.
 *
 * First finds the offset that best overlaps the new cells with the previous
 * ones, which compensates any drift of the whole field (P01). Then each new
 * cell takes the number of the known cell it overlaps most, if the overlap
 * (intersection over union) is at least tracking_comparison; otherwise it
 * becomes a new cell (P02).
 *
 * @param parameters The parameters (read only, core/parameters.h).
 * @param i_t  Time index of the new cells.
 * @param secs Time in seconds since the first image.
 * @param flag Channel (flag) being added.
 * @param new_phase 1 when the bright field is new (search the offset and
 *        match the cells); 0 for another channel of the same bright field
 *        (reuse the matches). Until 1.6.0 a global of cell.c.
 *
 * @par Columns of out_all
 * cellID (the number taken or the new one). Every other value is copied from
 * the global arrays of the measuring functions into one struct blob per cell
 * and image; with a FRET image the area and pixel count of the copy in the
 * other half are negative.
 *
 * @ingroup tracking
 */
void update_list_of_found_cells(const struct parameters *parameters,const struct cell_fluorescence *cell_fl,const struct cell_shape *shape,struct overlap_map *map,const struct found_cells *cells,struct cell_history *tracked,int i_t, int secs, int flag, int new_phase){
  //Go through all the known cells and compare to the currently found
  //cells.  If a current cell isn't near any of them, then start a
  //new one in the list of known cells, otherwise add the current one to
  //the known list using time index i_t.
  //secs is the time in seconds since the first image.

  struct blob *b;
  struct blob *bnew;
  struct blob *bsave;
  int i,j;
  int iloc;

  int loop_total;

  float I_over_U_max;
  //float c_over_a1;
  //float c_over_a2;
  //float area,circ;
  int j_max;
  int id_fret;

  int offset_i,offset_j;

  int add_new_cell;
  float area;

  printf("Number found: %i\n",cells->n_found);

  total_time++; //Keep track of how many pictures we've checked
  loop_total=tracked->n_known;
  //Use loop_total because n_known will change as we add cells, and we
  //only want to compare the cells we just found with cells we found in
  //previous times.  We don't want to compare cells from the same times.

  offset_i=0;
  offset_j=0;

  if(new_phase==1){ //Have a new image, do overlap search
    find_drift_offset(parameters,map,cells,tracked,i_t,loop_total,&offset_i,&offset_j);
  }else{
    I_over_U_max=999.0; //Always will pass cut below for finding a match
  }

  total_area[i_t]=0.0;
  total_fluorescence[i_t]=0.0;
  for(i=0;i<cells->n_found;i++){
    total_fluorescence[i_t]+=cell_fl->fluorescence[i];
    area=cell_fl->cell_area[i];
    total_area[i_t]+=area;

    bnew=new_blob(cell_fl,shape,cells,i,i_t,secs,flag,area);

    //Find cell in known list that is closest.
    id_fret=9999;
    if(new_phase==1){ //This is a new list of cells
      iloc=i;
      if ((cells->have_fret_image==1)&&(i>=cells->n_before_fret_copy)){
	      //For the FRET image type, only do the comparison for the
	      //id<fret_offset cells. Since the n_found cells that i is looping
	      //over all have the id+fret_offset cells in the upper half of the
	      //list, we can assume that if i>=n_before_fret_copy, then we can use
	      //the overlap from the cell=i-n_before_fret_copy cell. This cell is
	      //labelled by i-n_before_fret_copy, and we can assume it's already
	      //been calculated.
	      //We have the id number that the cell (i-n_before_fret_copy) was
	      //identified with through location_in_cs_array[]. We'll just use
	      //that below, so do nothing here. (Note that this assumes that
	      //we run over the non-fret_offset cells _first_ in the loop
	      //i=1,n_found above.)
	      j=location_in_cs_array[i-cells->n_before_fret_copy];
	      if (j<0){
	        free(bnew);
	        continue; //This cell was skipped
	      }
	      id_fret=tracked->cs[j]->index;
	      id_fret+=fret_offset; //For the >fret_offset cells
	      //Now find the cs[] element that has this id number.
	      j_max=-1;
	      I_over_U_max=-1.0; //To signal below for new cell
	      for(j=(tracked->n_known-1);j>=0;j--){
	        if((tracked->cs[j]->index)==id_fret){
	          j_max=j; //Where we should put this cell
	          I_over_U_max=999.0; //Will always pass cut below for match
	          break;
	        }
	      }
      }else{
	      j_max=best_overlap_with_known_cells(parameters,map,cells,tracked,i,i_t,loop_total,offset_i,offset_j,&I_over_U_max);
      } //if we have a fret-image and we're in the id+fret_offset range

    }else{ //if we don't have a new list of cells
      j_max=location_in_cs_array[i];
      if (j_max<0){
	      free(bnew);
	      continue; //Continue with next cell since we
	      //decided to skip this cell when we looked at it before.
      }
    }

    bnew->i_over_u=I_over_U_max;
    //Check if we're close enough to the one we think matches
    if(I_over_U_max>parameters->I_over_U_for_match){
      add_new_cell=0;
    }else{
      add_new_cell=1;
    }
    if (add_new_cell==0){ //Not a new cell since matched to previous time
      b=tracked->cs[j_max]; //Add new cell just after this one in linked list
      //Check if we've already added a cell at this time point
      if(b->i_time==i_t){ //Already matched a cell here
	      add_new_cell=1; //For check below
	      //Should we use the current cell or the one we added before?
	      if(I_over_U_max>(b->i_over_u)){ //Match current, make previous
	        //cell a new one (otherwise make current a new cell, which will
	        //happen automatically since add_new_cell is now set to 1)
	        bsave=b; //Cell we're replacing
	        (b->prev)->next=bnew;
	        bnew->prev=(b->prev); //b now removed from list
	        bnew->index=(b->prev)->index;
	        tracked->cs[j_max]=bnew; //cs[] always points to latest time point
	        //Find index that we're replacing
	        for(iloc=0;iloc<i;iloc++){
	          if (location_in_cs_array[iloc]==j_max) break;
	        }
	        //iloc is location_in_cs_array[] for cell we're moving.
	        location_in_cs_array[i]=j_max; //Save this location for cell i
	        bnew=bsave; //add_new_cell=1 so will add this one to the list
	      }
      }
    }
    if (add_new_cell==0){ //Might have been changed above
      (b->next)=bnew;
      bnew->prev=b;
      bnew->index=b->index;
      tracked->cs[j_max]=bnew; //cs[] always points to latest time point
      location_in_cs_array[i]=j_max; //Save this location
    }else{
      if (tracked->n_known<max_cells){
	      //Add a new cell to the list
	      location_in_cs_array[iloc]=tracked->n_known; //Save this location
	      tracked->cs[tracked->n_known]=bnew;
	      bnew->prev=NULL;
	      //bnew->index=n_known+overall_id_offset;
	      if ((cells->have_fret_image==1)&&(i>=cells->n_before_fret_copy)){
	        bnew->index=id_fret;
	      }else{
	        if ((next_index<fret_offset)||(cells->have_fret_image!=1)||
	            (i>=cells->n_before_fret_copy)){
	          bnew->index=next_index+parameters->overall_id_offset;
	          next_index++; //Will be different from n_known for fret guys
	        }else{ //Skip this cell
	          printf("************** Too many known cells*****: %i.\n",tracked->n_known);
	          location_in_cs_array[iloc]=-999;
	          free(bnew);
	          continue;
	        }
	      }
	      tracked->n_known++;
      }else{ //Skip this cell
	      printf("************** Too many known cells*****: %i.\n",tracked->n_known);
	      location_in_cs_array[iloc]=-999;
	      free(bnew);
	      continue;
      }
    }
  } //End loop over found cells

  printf("Currently found total of %i separate cells.\n",tracked->n_known);

  return;
}

/**********************************************************/
/**
 * @brief Frees the contours and interiors of known cells from earlier time
 * points, keeping the latest.
 *
 * @ingroup tracking
 */
void free_pixels_from_earlier_time_points(const struct cell_history *tracked){
  //Go through all the known cells and free interior[] and boundary[]
  //points from the cs[]... array. Keep the latest points but free
  //all the previous. (Note that they might point to the same list if
  //there were multiple FL images per bright field.)
  int j;
  struct point *p;
  struct blob *b;

  for(j=0;j<tracked->n_known;j++){
    p=tracked->cs[j]->interior;
    for(b=tracked->cs[j];(b!=NULL)&&((b->interior)==p);b=b->prev);
    if (b!=NULL){
      point_list_free(b->interior);
      point_list_free(b->boundary);
      b->interior=NULL;
      b->boundary=NULL;
    }
  }
  return;
}

/**********************************************************/
/**
 * @brief Total overlap between the new cells and the known ones for a given
 * offset (to find the drift of the field, P01).
 *
 * @ingroup tracking
 */
int total_overlap_of_all_cells(const struct overlap_map *map,const struct found_cells *cells,int offset_i, int offset_j){

  int total;
  int i;

  total=0;
  for(i=0;i<cells->n_found;i++){
    total += overlap(map,cells->interior[i],offset_i,offset_j);
  }

  //printf("Current overlap: (%i,%i) gives %i.\n",offset_i,offset_j,total);

  return total;
}
