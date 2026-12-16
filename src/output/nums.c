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
#include <string.h>
#include "output.h"
#include "io/io.h"

#define xdim 4
#define ydim 6

// mask_mod: if we ever want to label cells' xpos/ypos with a single pixel
// encoding CellID in it's intensity, this would be the place to hack it

char zero[]={
  "    "
  " ###"
  " # #"
  " # #"
  " # #"
  " ###"
};
char one[]={
  "    "
  " ## "
  "  # "
  "  # "
  "  # "
  " ###"
};
char two[]={
  "    "
  " ###"
  "   #"
  " ###"
  " #  "
  " ###"
};
char three[]={
  "    "
  " ###"
  "   #"
  " ###"
  "   #"
  " ###"
};
char four[]={
  "    "
  " # #"
  " # #"
  " ###"
  "   #"
  "   #"
};
char five[]={
  "    "
  " ###"
  " #  "
  " ###"
  "   #"
  " ###"
};
char six[]={
  "    "
  " ###"
  " #  "
  " ###"
  " # #"
  " ###"
};
char seven[]={
  "    "
  " ###"
  "   #"
  "  # "
  " #  "
  " #  "
};
char eight[]={
  "    "
  " ###"
  " # #"
  " ###"
  " # #"
  " ###"
};
char nine[]={
  "    "
  " ###"
  " # #"
  " ###"
  "   #"
  " ###"
};

char *numbers[10]={zero,one,two,three,four,five,six,seven,eight,nine};

/**
 * @brief Draws the digits of a number into an image at a given position.
 *
 * @ingroup output
 */
void add_numbers_to_data(int n, int x, int y, int *d, int xmax, int ymax){

  char *p;

  int u;
  int i,j,k;
  int digit;
  int ix,iy;

  //  y-=3; //So center of number is in middle
  //  x-=2;

  k=n; //Which number we want to use
  do{
    digit=(k%10);
    k=k/10;

    p=numbers[digit]; //Which number to add

    for(i=xdim;i>=0;i--){
      for(j=ydim-1;j>=0;j--){
	       u=j*xdim+i;
	       //u=i*ydim+j;
	       if(*(p+u)=='#'){
	         ix=x+i;
	         iy=y+j;
	         if((ix>=0)&&(ix<xmax)&&(iy>=0)&&(iy<ymax)){
	           // if(d[ix][iy]!=found_border){ //Don't overwrite border
             d[(iy*xmax)+ix]=cell_label;  // mask_mod would be: d[(iy*xmax)+ix]=i+1+19;
	           //}
	         }
	       }
      }
    }

    x-=xdim; //Move location to left for next digit since we do first
    //digits of n first
  } while(k>0);


return;
}
