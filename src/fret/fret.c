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
 * Functions of module fret moved verbatim from segment.c
 * (docs/developer/reorganization.md).
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "core/state.h"
#include "geometry/geometry.h"
#include "fret.h"

/* Line that carries one half of a split image onto the other, found by
 * calculate_split_offset() (moved from segment.c). */
float fret_mx,fret_my,fret_bx,fret_by;

/**************************************************************/
/**
 * @brief Copies a contour from one half of a split image to the other, using
 * the offset of calculate_split_offset().
 *
 * @ingroup fret
 */
struct point *copy_cell_for_split_regions(
					  struct point *p_in,
					  int flag){

  struct point *ptmp;
  struct point *p;
  int fret_offx;
  int fret_offy;
  float tmpx;
  struct point *p_return;

  //Assume fret_bx, etc, already calculated. Use them to move pixel
  //list by linear offset function.

  if (p_in==NULL) return NULL;

  p_return=point_malloc();
  p_return->prev=NULL;

  ptmp=p_return; //start of new list

  if (flag==0){ //Go from bottom to top
    for(p=p_in;p!=NULL;p=p->next){
      tmpx=((float)(p->i));
      fret_offx=((int)(fret_bx+fret_mx*tmpx+0.5));
      fret_offy=((int)(fret_by+fret_my*tmpx+0.5));
      (ptmp->i)=(p->i)+fret_offx; //Note it may not be in image!
      (ptmp->j)=(p->j)+fret_offy;
      ptmp->next=point_malloc();
      (ptmp->next)->prev=ptmp;
      ptmp=ptmp->next;
    }
  }else if (flag==1){ //Go from top to bottom
    //Inverting the fret_offx,y function for going from top to bottom
    for(p=p_in;p!=NULL;p=p->next){
      tmpx=(((float)(p->i))-fret_bx)/(1.0+fret_mx);
      fret_offy=((int)(fret_by+fret_my*tmpx+0.5));
      (ptmp->i)=((int)(tmpx+0.5));
      (ptmp->j)=(p->j)-fret_offy;
      ptmp->next=point_malloc();
      (ptmp->next)->prev=ptmp;
      ptmp=ptmp->next;
    }

  }else{
    //Unknown flag type
    return NULL;
  }

  //One too many points, free last
  if ((ptmp->prev)!=NULL){
    (ptmp->prev)->next=NULL;
  }else{
    printf("Pointer screw-up in copy_cell_for_split_regions().\n");
    exit(9);  // Exit code for an internal error (M18; was 0 until 1.5.0)
  }
  point_free(ptmp); //One too many points

  return p_return;
}
