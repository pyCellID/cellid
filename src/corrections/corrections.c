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
 * Functions of module corrections moved verbatim from segment.c
 * (docs/developer/reorganization.md).
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "core/state.h"
#include "segmentation/segmentation.h"  // struct found_cells
#include "geometry/geometry.h"
#include "corrections.h"

/* Shift applied to each cell by align_found_cells_to_fl(), undone by the call
 * with flag 1 (moved from segment.c). */
int save_realign_offset_x[max_cells];
int save_realign_offset_y[max_cells];

void re_align_cell(const struct images *,const struct overlap_map *,struct point *,int *,int *);

/**********************************************************/
/**
 * @brief Moves each cell's contour to follow the cell in the fluorescence
 *        image (align_individual_cells).
 *
 * Each cell is shifted on its own, up to 10 pixels in x and y, to where it
 * gathers the most fluorescence, without changing its shape (C44, C45). It
 * also moves cells that did not move: dim cells are pulled towards bright
 * neighbours (C48). The boundary variant lowers the signal of uniformly
 * filled cells (C46, Q03). The shifts stay applied until the call with
 * flag 1, after tracking, so tracking sees the moved contours (B25).
 *
 * @param flag Which alignment criterion to use (interior or boundary).
 *
 * @ingroup corrections
 */
void align_found_cells_to_fl(const struct images *images,struct overlap_map *map,struct found_cells *cells,int flag){

  int i;
  int itmpx,itmpy;
  int offx[max_cells];
  int offy[max_cells];
  int overlap_value_save;
  int change;
  int max_trials=10;
  int i_trials;

  printf("In align\n");fflush(stdout);
  if (flag==1){ //Just re-set the originals and return
    for(i=0;i<cells->n_found;i++){
      itmpx=(-save_realign_offset_x[i]); //Re-set
      itmpy=(-save_realign_offset_y[i]);
      point_list_adjust(cells->interior[i],itmpx,itmpy);
      point_list_adjust(cells->interior_m1[i],itmpx,itmpy);
      point_list_adjust(cells->interior_m2[i],itmpx,itmpy);
      point_list_adjust(cells->interior_m3[i],itmpx,itmpy);
      point_list_adjust(cells->interior_p1[i],itmpx,itmpy);
      point_list_adjust(cells->boundary[i],itmpx,itmpy);
      point_list_adjust(cells->boundary_m1[i],itmpx,itmpy);
      point_list_adjust(cells->boundary_m2[i],itmpx,itmpy);
      point_list_adjust(cells->boundary_m3[i],itmpx,itmpy);
      point_list_adjust(cells->boundary_p1[i],itmpx,itmpy);
    }

    return;
  }

  //For each cell, calculate new set of interior points

  //Initialize offsets to 0
  for(i=0;i<cells->n_found;i++){
    offx[i]=0;
    offy[i]=0;
    save_realign_offset_x[i]=0;
    save_realign_offset_y[i]=0;
  }

  i_trials=0;
  do{
    i_trials++;
    if (i_trials>max_trials){
      printf("Too many trials for individual-cell re-alignment:%i>%i\n",
	     i_trials,max_trials);
      break;
    }

    change=0;//Change will be set if any offset has changed

    //Set overlap array with current positions
    update_overlap_value(map);
    overlap_value_save=map->overlap_value;
    for(i=0;i<cells->n_found;i++){
      fill_overlap_array_with_point_list_offset(map,cells->interior[i],
						offx[i],
						offy[i]);
    }
    for(i=0;i<cells->n_found;i++){
      //Remove this one from the overlap list
      map->overlap_value=0;
      fill_overlap_array_with_point_list_offset(map,cells->interior[i],
						offx[i],
						offy[i]);
      map->overlap_value=overlap_value_save;
      itmpx=offx[i];
      itmpy=offy[i];
      if (flag==0) {
	       re_align_cell(images,map,cells->interior[i],(offx+i),(offy+i));
      }else{
	       re_align_cell(images,map,cells->boundary[i],(offx+i),(offy+i));
      }
      if ((offx[i]!=itmpx)||(offy[i]!=itmpy)) change=1;
      //Add it back
      fill_overlap_array_with_point_list_offset(map,cells->interior[i],
						offx[i],
						offy[i]);
    }
  } while(change>0);

  //Done with re-alignment
  //Save the offsets for returning to original, and
  //adjust all lists with the offset
  for(i=0;i<cells->n_found;i++){
    save_realign_offset_x[i]=offx[i];
    save_realign_offset_y[i]=offy[i];
    itmpx=offx[i];
    itmpy=offy[i];
    point_list_adjust(cells->interior[i],itmpx,itmpy);
    point_list_adjust(cells->interior_m1[i],itmpx,itmpy);
    point_list_adjust(cells->interior_m2[i],itmpx,itmpy);
    point_list_adjust(cells->interior_m3[i],itmpx,itmpy);
    point_list_adjust(cells->interior_p1[i],itmpx,itmpy);
    point_list_adjust(cells->boundary[i],itmpx,itmpy);
    point_list_adjust(cells->boundary_m1[i],itmpx,itmpy);
    point_list_adjust(cells->boundary_m2[i],itmpx,itmpy);
    point_list_adjust(cells->boundary_m3[i],itmpx,itmpy);
    point_list_adjust(cells->boundary_p1[i],itmpx,itmpy);


  }

  return;
}

/****************************************************/
/**
 * @brief Best offset for one cell's contour in the fluorescence image,
 * searched in one-pixel steps (align_individual_cells).
 *
 * @ingroup corrections
 */
void re_align_cell(const struct images *images,const struct overlap_map *map,struct point *p_in,int *offx_out, int *offy_out){

  //Just look left and right, minimum one pixels steps
  int offx,offy;

  struct point *p;

  int u,ix,iy;
  int offxmax,offymax;
  int offxstart,offystart;
  double totmax;
  double tot;

  //(*offx_out)=0;
  //(*offy_out)=0;

  if (p_in==NULL){
    return;
  }

  totmax=-1.0e30;
  offxmax=10;
  offymax=10;

  offxstart=(*offx_out);
  offystart=(*offy_out);

  offy=offystart;
  offx=offxstart-1;

 top:

  //First to the right
  for(offx=(offxstart+1);offx<=offxmax;offx++){
    tot=0.0;
    for(p=p_in;p!=NULL;p=p->next){
      ix=(p->i)+offx;
      iy=(p->j)+offy;
      if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	       u=(iy*images->xmax+ix);
	       if (map->over[u]!=map->overlap_value){
	         tot+=(images->fl[u]);
	       }
      }
    }
    if (tot>totmax){
      totmax=tot;
    }else{
      break;
    }
  }
  offx--;
  if (offx==offxstart){ //Check to the left
    for(offx=(offxstart-1);offx>=(-offxmax);offx--){
      tot=0.0;
      for(p=p_in;p!=NULL;p=p->next){
	     ix=(p->i)+offx;
	     iy=(p->j)+offy;
	       if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	         u=(iy*images->xmax+ix);
	         if (map->over[u]!=map->overlap_value){
	           tot+=(images->fl[u]);
	         }
	       }
      }
      if (tot>totmax){
	     totmax=tot;
      }else{
	     break;
      }
    }
    offx++;
  }

  //Now check up
  for(offy=(offystart+1);offy<=offymax;offy++){
    tot=0.0;
    for(p=p_in;p!=NULL;p=p->next){
      ix=(p->i)+offx;
      iy=(p->j)+offy;
      if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	u=(iy*images->xmax+ix);
	if (map->over[u]!=map->overlap_value){
	  tot+=(images->fl[u]);
	}
      }
    }
    if (tot>totmax){
      totmax=tot;
    }else{
      break;
    }
  }
  offy--;
  if (offy==offystart){ //Check to the left
    for(offy=(offystart-1);offy>=(-offymax);offy--){
      tot=0.0;
      for(p=p_in;p!=NULL;p=p->next){
	ix=(p->i)+offx;
	iy=(p->j)+offy;
	if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	  u=(iy*images->xmax+ix);
	  if (map->over[u]!=map->overlap_value){
	    tot+=(images->fl[u]);
	  }
	}
      }
      if (tot>totmax){
	totmax=tot;
      }else{
	break;
      }
    }
    offy++;
  }

  //printf("(%i,%i)-->(%i,%i)\n",offxstart,offystart,offx,offy);fflush(stdout);


  if ((offx!=offxstart)||(offy!=offystart)){
    offxstart=offx;
    offystart=offy;
    goto top;
  }

  (*offx_out)=offxstart;
  (*offy_out)=offystart;

  return;
}
