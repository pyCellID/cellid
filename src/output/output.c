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
 * Functions of module output moved verbatim from segment.c
 * (docs/developer/reorganization.md).
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <zlib.h>

#include "core/state.h"
#include "segmentation/segmentation.h"  // struct found_cells
#include "measurements/measurements.h"  // struct time_background
#include "tracking/tracking.h"  // struct cell_history
#include "geometry/geometry.h"
#include "io/io.h"
#include "core/parameters.h"
#include "core/images.h"
#include "output.h"

// mask_mod: declare point linked lists for boundary output
struct point *mask_mod_boundary;
struct point *mask_mod_interior;

/***********************************************************/
/**
 * @brief Writes a cropped image of every cell (output_individual_cells, C75).
 *
 * @ingroup output
 */
int output_individual_cells_to_file(const struct cell_history *tracked,int i_t,
				    char *basefile,
				    float *input_data,
				    int xmax_data,
				    int ymax_data,
				    int type,
				    int bit_size,
				    int invert,
            int mask_output){


  int xmax_out=50;
  int ymax_out=50;
  float *output_data=NULL;
  int *output_labels=NULL;

  char *file=NULL;
  int filelen=1000;

  int i;
  struct blob *b;
  int i0,j0;
  char cellnum[100];

  int ix,iy,u;
  int iuse,juse,uuse;
  struct point *p;

  file=(char *)malloc(filelen*sizeof(char));
  output_data=(float *)malloc(xmax_out*ymax_out*sizeof(float));
  output_labels=(int *)malloc(xmax_out*ymax_out*sizeof(int));

  for(i=0;i<tracked->n_known;i++){
    b=tracked->cs[i]; //cs[] points to most recently added cell
    if(b->i_time==i_t){
      //Write number i at position (b->x,b->y)
      //      printf("Adding number %i at (%e,%e).\n",b->index,b->x,b->y);
      //fflush(stdout);

      if (((b->x)>=0.0)&&((b->y)>=0.0)){
	      i0=((int)(b->x))-xmax_out/2;
	      j0=((int)(b->y))-ymax_out/2;
	      //Zero out this box first (ie, mark all pixels as "deleted")
	      for(ix=0;ix<xmax_out;ix++){
	        for(iy=0;iy<ymax_out;iy++){
	          u=(iy*xmax_out+ix);
	          output_labels[u]=delete_pixel;
	          output_data[u]=0.0;
	        }
	      }
	      //Add in our cell and its boundary
	      for(p=b->interior;p!=NULL;p=p->next){
	        ix=(p->i)-i0;
	        iy=(p->j)-j0;
	        if ((ix>=0)&&(ix<xmax_out)&&(iy>=0)&&(iy<ymax_out)){
	          u=(iy*xmax_out+ix);
	          output_labels[u]=0; //transparent
	        }
	      }
	      for(p=b->boundary;p!=NULL;p=p->next){
	        ix=(p->i)-i0;
	        iy=(p->j)-j0;
	        if ((ix>=0)&&(ix<xmax_out)&&(iy>=0)&&(iy<ymax_out)){
	          u=(iy*xmax_out+ix);
	          output_labels[u]=found_border;
	        }
	      }
	      //Now copy over to our box
	      //Zero out this box first (ie, mark all pixels as "deleted")
	      for(ix=0;ix<xmax_out;ix++){
	        for(iy=0;iy<ymax_out;iy++){
	          //Now zero out d[] array in this region (see we can
	          //use add_boundary_pixels()....
	          u=(iy*xmax_out+ix);
	          iuse=ix+i0;
	          juse=iy+j0;
	          output_data[u]=0.0;
	          if ((iuse>=0)&&(iuse<xmax_data)&&(juse>=0)&&(juse<ymax_data)){
	            uuse=(juse*xmax_data+iuse);
	            output_data[u]=input_data[uuse];
	          }
	        }
	      }
	      //Put number in middle of bottom
	      add_numbers_to_data(b->index,
	      		    (xmax_out/2),(ymax_out-10),
	      		    output_labels,
	      		    xmax_out,ymax_out);

	      strcpy(file,basefile);
	      strcat(file,"_");
	      digits_to_string(cellnum,bit_size,16);
	      strcat(file,cellnum);
	      strcat(file,"b_id_");
	      digits_to_string(cellnum,b->index,9999);
	      strcat(file,cellnum);
	      strcat(file,".tif");
	      if(output_data_to_tif_file(file,
	      			                     output_data,
	      			                     xmax_out,ymax_out,
	      			                     output_labels,
	      			                     type,
	      			                     bit_size,
	      			                     invert,
                                   mask_output)==0){
	        printf("Couldn't output cell %i to %s.\n",b->index,file);
	      }
      }
    }
  }

  free(file);
  free(output_data);
  free(output_labels);

  return 1;
}

/**********************************************************/
/**
 * @brief Sorts cs[] so that the cells followed over more time points come
 * first, as both output formats write them.
 *
 * Sorts in place, so writing the output changes the order of the history:
 * harmless while output runs last (docs/developer/reorganization.md).
 *
 * @param tracked History of the cells; its cs[] is reordered.
 *
 * @ingroup output
 */
static void sort_by_time_points(struct cell_history *tracked){
  int i,j;
  struct blob *b;
  int time1,time2;

  //First sort the cs[] list based on how many timepoints are in each
  //of the linked lists (ie, how many nodes in each linked list).
  for(i=0;i<(tracked->n_known-1);i++){
    b=tracked->cs[i];
    time1=0;
    while((b->prev)!=NULL){
      b=b->prev;
      time1++;
    }
    for(j=i+1;j<tracked->n_known;j++){
      b=tracked->cs[j];
      time2=0;
      while((b->prev)!=NULL){
	b=b->prev;
	time2++;
      }
      if(time2>time1){
	b=tracked->cs[i];
	tracked->cs[i]=tracked->cs[j];
	tracked->cs[j]=b;
	time1=time2;
      }
    }
  }
}

/**********************************************************/
/**
 * @brief Background of a cell at its time point, as both output formats write
 * it (f.bg): with a FRET split image, the background of the half the cell is in.
 *
 * @param cells Found cells (whether there is a FRET image).
 * @param background Backgrounds of each time point.
 * @param b The cell at one time point.
 * @return The background.
 *
 * @ingroup output
 */
static float background_of_cell(const struct found_cells *cells,const struct time_background *background,const struct blob *b){
  float back;

  if(cells->have_fret_image!=1){ //Don't have fret image
    back=background->back_pixels[b->i_time];
  }else{
    if((b->index)<fret_offset){ //high y-cells (lower in image)
      back=background->back_pixels_1[b->i_time];
    }else{
      back=background->back_pixels_2[b->i_time];
    }
  }
  return back;
}

/**********************************************************/
/**
 * @brief Draws the number of every cell found at a time point on the annotated
 * image.
 *
 * @param parameters The parameters (read only, core/parameters.h).
 *
 * @ingroup output
 */
void add_cell_number_to_the_data(const struct parameters *parameters,const struct images *images,const struct cell_history *tracked,int i_t){
  //Loop over the list of known cells and add to the data a number label
  //based on the cells location in the known list.  Only do those cells
  //that were found during iteration i_t.

  int i;
  struct blob *b;

  int alternate;
  int count;

  if(parameters->image_type==hexagonal_grid){
    alternate=10;
  }else{
    alternate=1;
  }

  count=0;
  for(i=0;i<tracked->n_known;i++){
    b=tracked->cs[i]; // the last element in the cs[] cell list points to most recently added cell
    if(b->i_time==i_t){
      //Write number i at position (b->x,b->y)
      //     printf("Adding number %i at (%e,%e).\n",b->index,b->x,b->y);
      //fflush(stdout);

      if((count%alternate)==0){
	       if (((b->x)>=0.0)&&((b->y)>=0.0)){
	         add_numbers_to_data(b->index,
			                         ((int)((b->x))),
			                         ((int)((b->y))),
			                         images->d,images->xmax,images->ymax);
	       }
      }
      count++;

    }
  }

  return;
}

/*************************************************************/
/**
 * @brief Writes the header of out_all in R format: the names of its columns,
 *        in the order write_out_all_row() writes them.
 *
 * Until 1.6.0 this was part of output_cells_single_file().
 *
 * @param fp The out_all file, open.
 * @ingroup output
 */
static void write_out_all_header(FILE *fp){

  //Printing header to file
  fprintf(fp,"cellID \tt.frame\t time \t xpos \t ypos \t f.tot  \t a.tot  \t");
  fprintf(fp,"num.pix\tfft.stat \t perim  \t maj.axis \t min.axis \t f.nucl \t ");
  fprintf(fp,"a.nucl \t flag \t rot.vol \t con.vol \t a.vacuole \t f.vacuole \t f.bg   \t ");

  fprintf(fp,"f.tot.p1 \t a.tot.p1 \t f.tot.m1 \t a.tot.m1 \t f.tot.m2 \t");
  fprintf(fp,"a.tot.m2 \t f.tot.m3 \t a.tot.m3 \t");

  fprintf(fp,"xpos.nucl\typos.nucl\t ");
  fprintf(fp,"f.nucl1 \t f.nucl.tag1 \t a.nucl1 \t f.nucl2 \t f.nucl.tag2 \t ");
  fprintf(fp,"a.nucl2 \t f.nucl3 \t f.nucl.tag3 \t a.nucl3 \t f.nucl4 \t ");
  fprintf(fp,"f.nucl.tag4 \t a.nucl4 \t f.nucl5 \t f.nucl.tag5 \t a.nucl5 \t ");
  fprintf(fp,"f.nucl6 \t f.nucl.tag6 \t a.nucl6 \t ");

  fprintf(fp,"f.local.bg \t a.local.bg \t a.local \t f.local2.bg \t");
  fprintf(fp,"a.local2.bg \t a.local2 \t ");
  fprintf(fp,"a.surf \t sphere.vol ");

  fprintf(fp,"\n");
}

/*************************************************************/
/**
 * @brief Writes the row of out_all in R format for one cell at one time
 *        point, in the order of the columns of write_out_all_header().
 *
 * Until 1.6.0 this was part of output_cells_single_file().
 *
 * @param fp         The out_all file, open.
 * @param cells      The cells found (background_of_cell()).
 * @param background The background of each time point.
 * @param b          The cell at one time point.
 * @param time_index The t.frame of each image.
 * @ingroup output
 */
static void write_out_all_row(FILE *fp,const struct found_cells *cells,const struct time_background *background,const struct blob *b,int *time_index){
  float back;


  fprintf(fp,"%4i\t%4i\t%4i\t%4i\t%4i\t%10.6e\t%10.6e\t%4i\t",
    b->index,                                    // cellID
    time_index[b->i_time],                       // t.frame
	      b->secs,
	      ((int)((b->x)+0.5)),
	      ((int)((b->y)+0.5)),
	      b->fluor,
	      b->a,
	      b->n);
  fprintf(fp,"%10.6e\t",
	      b->fft_stat);
  fprintf(fp,"%10.6e\t",b->circumference);
  fprintf(fp,"%10.6e\t",b->major_axis_length1);
  fprintf(fp,"%10.6e\t",b->minor_axis_length1);

  fprintf(fp,"%10.6e\t",b->fl_nucleus3);
  fprintf(fp,"%10.6e\t",b->area_nucleus3);

  fprintf(fp,"%4i\t",b->flag);                   // flag
  fprintf(fp,"%10.6e\t",b->vol_rotation);
  fprintf(fp,"%10.6e\t",b->vol_cone);

  fprintf(fp,"%10.6e\t",b->vacuole_area);
  fprintf(fp,"%10.6e\t",b->vacuole_fl);

  back=background_of_cell(cells,background,b);
  fprintf(fp,"%10.6e\t",back);
  //fprintf(fp,"\n");

  //And stuff related to changing the radius of the cells
  //(Put in new file so paw can read it all in)
  fprintf(fp,"%10.6e\t",b->fluor_p1);
  fprintf(fp,"%10.6e\t",b->area_p1);
  fprintf(fp,"%10.6e\t",b->fluor_m1);
  fprintf(fp,"%10.6e\t",b->area_m1);
  fprintf(fp,"%10.6e\t",b->fluor_m2);
  fprintf(fp,"%10.6e\t",b->area_m2);
  fprintf(fp,"%10.6e\t",b->fluor_m3);
  fprintf(fp,"%10.6e\t",b->area_m3);
  //fprintf(fp,"\n");


			//V1.4.5
			fprintf(fp,"%9i\t%9i\t",
	      b->x_nucleus,b->y_nucleus);
  //no se si tiene sentido usar estos valores
			fprintf(fp,"%10.6e\t%10.6e\t%10.6e\t",
	      b->fl_nucleus1,b->fl_nucleus_from_search1,b->area_nucleus1);
  fprintf(fp,"%10.6e\t%10.6e\t%10.6e\t",
	      b->fl_nucleus2,b->fl_nucleus_from_search2,b->area_nucleus2);
  fprintf(fp,"%10.6e\t%10.6e\t%10.6e\t",
	      b->fl_nucleus3,b->fl_nucleus_from_search3,b->area_nucleus3);
  fprintf(fp,"%10.6e\t%10.6e\t%10.6e\t",
	      b->fl_nucleus4,b->fl_nucleus_from_search4,b->area_nucleus4);
  fprintf(fp,"%10.6e\t%10.6e\t%10.6e\t",
	      b->fl_nucleus5,b->fl_nucleus_from_search5,b->area_nucleus5);
  fprintf(fp,"%10.6e\t%10.6e\t%10.6e\t",
	      b->fl_nucleus6,b->fl_nucleus_from_search6,b->area_nucleus6);
  //fprintf(fp,"\n");

  //Local background stuff
  //Repeat id, time, and flag in file
  //fprintf(fp5,"% 4i % 4i % 4i",
	    //  b->index,
	    //  time_index[b->i_time],
	    //  b->flag);
  fprintf(fp,"%10.6e\t%10.6e\t%10.6e\t",
	      b->back_p5,
	      b->pixels_back_p5,
	      b->pixels_total_p5);
  fprintf(fp,"%10.6e\t%10.6e\t%10.6e\t",
	      b->back_phalfminor,
	      b->pixels_back_phalfminor,
	      b->pixels_total_phalfminor);
  //fprintf(fp5,"\n");

  //Volume calculations and v_effective calculations
  //Repeat id, time, and flag in file
  //fprintf(fp6,"% 4i % 4i % 4i ",
	    //  b->index,
	    //  time_index[b->i_time],
	    //  b->flag);
  fprintf(fp,"%10.6e\t%10.6e",
	      b->surface_area,
	      b->vol_sphere);
  //fprintf(fp,"%10.6e\t%10.6e\t%10.6e\t%10.6e\t%10.6e\t%10.6e\t",
	    //  b->vol_eff_1,
	    //  b->vol_eff_2,
	    //  b->vol_eff_3,
	    //  b->vol_eff_4,
	    //  b->vol_eff_5,
	    //  b->vol_eff_6);

  fprintf(fp,"\n");
}

/*************************************************************/
/**
 * @brief Writes the pixels of one cell at one time point to the masks file of
 *        -t: its contour, drawn between consecutive points in steps of 0.01
 *        (as add_cell_mask_data() does), with pixtype "b", and its interior,
 *        with pixtype "i".
 *
 * Until 1.6.0 this was part of output_cells_single_file(). It is called only
 * with -t; its own tests of out_mask are left for the cleanup.
 *
 * @param images     The arrays of the images (their size).
 * @param fpz        The masks file, open.
 * @param b          The cell at one time point.
 * @param time_index The t.frame of each image.
 * @param out_mask   1 with -t.
 * @ingroup output
 */
static void write_cell_mask(const struct images *images,gzFile fpz,const struct blob *b,int *time_index,int out_mask){
  struct point *mask_mod_p1;                             // mask_mod
  struct point *mask_mod_p2;                             // mask_mod
  float mask_mod_step=.01;                               // mask_mod
  float mask_mod_mx,mask_mod_my,mask_mod_s;              // mask_mod
  float mask_mod_x0,mask_mod_y0,mask_mod_x,mask_mod_y;   // mask_mod
  int mask_mod_a,mask_mod_b,mask_mod_a2,mask_mod_b2;     // mask_mod

  //A bud merged into its mother has no pixels of its own: they are in the
  //mother's rows (B49).
  if((b->boundary==NULL)||(b->interior==NULL)) return;

  // mask_mod: Get the bounday and mask for this cell
  //if(out_mask==1) printf("mask_mod: getting b->boundary and b->interior\n");
  fflush(stdout);
  if(out_mask==1) mask_mod_boundary=b->boundary;
  if(out_mask==1) mask_mod_interior=b->interior;

  // // mask_mod: Go to first boundary/interior pixels
  // while(mask_mod_boundary->prev!=NULL) mask_mod_boundary=mask_mod_boundary->prev;
  // // mask_mod: Write pixels to file
  // // mask_mod: for reference: fprintf(fp2,"cellID \tt.frame\t xpos \t ypos\t flag\t pixtype\n");
  // while(mask_mod_boundary->next!=NULL && out_mask==1){
  //   fprintf(fp2, "%4i\t%4i\t", b->index,                   // cellID
  //                              time_index[b->i_time]);     // t.frame
  //   fprintf(fp2, "%4i\t",      b->flag);                   // flag
  //   fprintf(fp2, "%4i\t",      mask_mod_boundary->i);      // xpos
  //   fprintf(fp2, "%4i\t",      mask_mod_boundary->j);      // ypos
  //   fprintf(fp2, "b\n");                                   // pixtype is "b" for "boundary"
  //   mask_mod_boundary=mask_mod_boundary->next;
  // }

  //Loop over all boundary points until reaching the end (full circuit)
  //if(out_mask==1) printf("mask_mod: iterating over mask_mod_boundary\n");
  fflush(stdout);
  if(out_mask==1){
    for(mask_mod_p1=mask_mod_boundary; mask_mod_p1!=NULL; mask_mod_p1=mask_mod_p1->next){
      mask_mod_p2=mask_mod_p1->next;
      if(mask_mod_p2==NULL) mask_mod_p2=mask_mod_boundary; //So make full circuit
      // Calculate x-shift and y-shift between current and next point
      mask_mod_mx=(float)( (mask_mod_p2->i)-(mask_mod_p1->i) );
      mask_mod_my=(float)( (mask_mod_p2->j)-(mask_mod_p1->j) );
      // Get xpos and ypos of current point (integers)
      mask_mod_a=mask_mod_p1->i;
      mask_mod_b=mask_mod_p1->j;
      // Convert xpos and ypos to float
      mask_mod_x0=(float) mask_mod_a;
      mask_mod_y0=(float) mask_mod_b;
      //Loop from 0.01 to 1.0 in steps of 0.01 (not clear why)
      for(mask_mod_s=mask_mod_step; mask_mod_s<=1.0; mask_mod_s+=mask_mod_step){
        // Calculate xval and yval by summing:
        // 1) xpos of current point
        // 2) x-shift multiplied by current step
        // 3) 0.5
        mask_mod_x=mask_mod_x0 + mask_mod_mx * mask_mod_s + 0.5; //0.5 to round off (place integers in middle of bins)
        mask_mod_y=mask_mod_y0 + mask_mod_my * mask_mod_s + 0.5;
        //Convert to integers
        mask_mod_a2=(int) mask_mod_x;
        mask_mod_b2=(int) mask_mod_y;
        // if
        // a!=a2 or b!=b2 (xpos!=xval or ypos!=yval)
        // AND
        // a2 and b2 are within image boundaries
        if(((mask_mod_a!=mask_mod_a2)||(mask_mod_b!=mask_mod_b2))
                 && (mask_mod_a2>=0)
                 && (mask_mod_a2<images->xmax)&&(mask_mod_b2>=0)
                 && (mask_mod_b2<images->ymax)){
          //New point
          mask_mod_a=mask_mod_a2;  // x value
          mask_mod_b=mask_mod_b2;  // y value
          // The following used to be "d[(b*xmax+a)]=border" in "add_boundary_points_to_data"
          if(out_mask==1){
            // fprintf(fp2, "%4i\t%4i\t", b->index,                   // cellID
            //                            time_index[b->i_time]);     // t.frame
            // fprintf(fp2, "%4i\t",      b->flag);                   // flag
            // fprintf(fp2, "%4i\t",      mask_mod_a);                // xpos
            // fprintf(fp2, "%4i\t",      mask_mod_b);                // ypos
            // fprintf(fp2, "b\n");                                   // pixtype is "b" for "boundary"

            // Compressed output
            gzprintf(fpz, "%4i\t%4i\t", b->index,                   // cellID
                                        time_index[b->i_time]);     // t.frame
            gzprintf(fpz, "%4i\t",      b->flag);                   // flag
            gzprintf(fpz, "%4i\t",      mask_mod_a);                // xpos
            gzprintf(fpz, "%4i\t",      mask_mod_b);                // ypos
            gzprintf(fpz, "b\n");                                   // pixtype is "b" for "boundary"
          }
        }
      }
    }
  }
  // mask_mod: Go to first boundary/interior pixels
  //if(out_mask==1) printf("mask_mod: iterating over mask_mod_interior->prev untill NULL\n");
  fflush(stdout);
  if(out_mask==1) while(mask_mod_interior->prev!=NULL) mask_mod_interior=mask_mod_interior->prev;
  //if(out_mask==1) printf("mask_mod: iterating over mask_mod_interior\n");
  fflush(stdout);
  if(out_mask==1){
    while(mask_mod_interior->next!=NULL){
     // fprintf(fp2, "%4i\t%4i\t", b->index,                   // cellID
     //                            time_index[b->i_time]);     // t.frame
     // fprintf(fp2, "%4i\t",      b->flag);                   // flag
     // fprintf(fp2, "%4i\t",      mask_mod_interior->i);      // xpos
     // fprintf(fp2, "%4i\t",      mask_mod_interior->j);      // ypos
     // fprintf(fp2, "i\n");                                   // pixtype is "b" for "interior"

     // Compressed output
     gzprintf(fpz, "%4i\t%4i\t", b->index,                   // cellID
                                 time_index[b->i_time]);     // t.frame
     gzprintf(fpz, "%4i\t",      b->flag);                   // flag
     gzprintf(fpz, "%4i\t",      mask_mod_interior->i);      // xpos
     gzprintf(fpz, "%4i\t",      mask_mod_interior->j);      // ypos
     gzprintf(fpz, "i\n");                                   // pixtype is "b" for "interior"

     mask_mod_interior=mask_mod_interior->next;
    }
  }
}

/**
 * @brief Writes out_all (one table with a header, for R or Python) and, with
 *        -t, the mask file out_all_masks.tsv.gz.
 *
 * @param basename   Output path and prefix (-o).
 * @param append     "" to overwrite or "a" to append (append_output, C76).
 * @param time_index Time index of each image.
 * @param out_mask   Write the mask file.
 * @return Status code.
 *
 * @bug The interior loop of the mask file stops before the last pixel, so each
 *      cell lists a.tot - 1 interior pixels (B12).
 * @bug When appending, the header is written again (B14).
 *
 * @par Columns of out_all
 * Writes every column, in the order of the header, from the struct blob of
 * each cell; xpos and ypos are rounded here. docs/developer/lineage.md lists
 * the function that computes each one.
 *
 * @ingroup output
 */
int output_cells_single_file(const struct images *images,const struct found_cells *cells,const struct time_background *background,struct cell_history *tracked,char *basename, char *append, int *time_index, int out_mask){
  //basename is where file goes+beginning of output name
  //append is "" for overwrite or "a" for append
  printf("\noutput_cells_single_file: initializing...\n");
  fflush(stdout);

  int i,j;
  struct blob *b;

  FILE *fp=NULL;
  char file[520]; //The -o name (up to 499 characters) and a suffix

  // if(out_mask==1) printf("mask_mod: defining FILE for output\n");
  // FILE *fp2=NULL;       // mask_mod
  // if(out_mask==1) printf("mask_mod: defining char mask_file for output\n");
  // char mask_file[500];  // mask_mod

  if(out_mask==1) printf("mask_mod: defining char gzFile for compressed output\n");
  gzFile fpz;             // mask_mod
  if(out_mask==1) printf("mask_mod: defining char mask_file_z for compressed output\n");
  char mask_file_z[520];  // mask_mod; the -o name and "_all_masks.tsv.gz"

  if(out_mask==1) printf("mask_mod: defining variables for TSV output\n");
  //int mask_mod_i;                                        // mask_mod

  printf("output_cells_single_file: initialization done!\n");
  fflush(stdout);

  //char sys_cmd[500];
  int time1;

  char wa[3];

  if ((append[0]=='a')||(append[0]=='A')){
    strcpy(wa,"a"); //write and append
  }else{
    strcpy(wa,"w"); //write and overwrite
  }


  sort_by_time_points(tracked);

  //Put all cells into one file --4/24/03, so no more writing out a
  //separate file for each and every cell.
  strcpy(file,basename);
  strcat(file,"_all");

  if((fp=fopen(file,wa))==NULL){
    printf("Couldn't open file %s\n",file);
    fflush(stdout);
    return 0;
  }

  write_out_all_header(fp);

  // mask_mod: Put all cell boundaries into a mask file
  // if(out_mask==1){
  //   printf("mask_mod: setting up TSV file name\n");
  //   fflush(stdout);
  //   strcpy(mask_file,basename);
  //   strcat(mask_file,"_all_masks.tsv");
  // }
  // // mask_mod: open the mask file (closed at the end)
  // if(out_mask==1){
  //   printf("mask_mod: opening up TSV file\n");
  //   fflush(stdout);
  //   if((fp2=fopen(mask_file,wa))==NULL){
  //     printf("Couldn't open masks file %s\n",file);
  //     fflush(stdout);
  //     return 0;
  //   }
  // }
  // // mask_mod: write mask file header
  // if(out_mask==1){
  //   printf("mask_mod: writting TSV header\n");
  //   fflush(stdout);
  //   if(out_mask==1) fprintf(fp2,"cellID\tt.frame\tflag\tx\ty\tpixtype\n");
  // }

  // mask_mod: Put all cell boundaries into a compressed TSV mask file
  // https://stackoverflow.com/a/9156471/11524079
  if(out_mask==1){
    printf("mask_mod: setting up compressed TSV file name\n");
    fflush(stdout);
    strcpy(mask_file_z,basename);
    strcat(mask_file_z,"_all_masks.tsv.gz");

    printf("mask_mod: opening compressed TSV file and writing header\n");
    fflush(stdout);
    fpz = gzopen(mask_file_z, "wb");
    if(fpz==NULL){  //It was not checked: the masks were lost without a message (B41)
      printf("Couldn't open file %s\n",mask_file_z);
      fflush(stdout);
      fclose(fp);
      return 0;
    }
    gzprintf(fpz,"cellID\tt.frame\tflag\tx\ty\tpixtype\n");  // mask_mod: write mask file header
    // gzprintf(fpz, "Hello, %s!\n", "world");
    // gzclose(fpz);
  }

  // the "blob" struct is declared at the top of this file (segment.c) as:
    // struct blob {
    //   int index;      //A unique number to label this cell list
    //   int flag;       //for whatever use
    //   ...
    //   struct point *boundary;
    //   struct point *interior;
    //   struct blob *next;
    //   struct blob *prev;
    // };
  // Note that the interior/boundary point structs are "single" (not as arrays, as global "boundary" is).

  // The "blob" struct is defined at "update_list_of_found_cells" as:
    // bnew=(struct blob *)malloc(sizeof(struct blob));
    // bnew->next=NULL; //Will be last in the linked list one way or other
    // ...
    // bnew->interior=interior[i];
    // bnew->boundary=boundary[i];

  // Global interior/boudnary structs are declared at the top of this file (segment.c)
  // as *arrays* of point structs:
    // struct point *boundary[max_cells];
    // struct point *interior[max_cells];

  // Useful info from "update_list_of_found_cells" function, where interior and boundary are assigned to a new cell "blob":
    //  bnew->interior=interior[i];
    //  bnew->boundary=boundary[i];


  for(i=0;i<tracked->n_known;i++){
    b=tracked->cs[i];
    time1=1;

    while(b->prev!=NULL){
      b=b->prev; // Go to first time point and count how many time points this cell appears in
      time1++;   // This does not appear to be used for something
    }

    while(b!=NULL){
      write_out_all_row(fp,cells,background,b,time_index);

      if(out_mask==1) write_cell_mask(images,fpz,b,time_index,out_mask);
      //if(out_mask==1) printf("mask_mod: done with blob\n");
      fflush(stdout);
      b=b->next;
    }
  }
  printf("output_cells_single_file: done writing! closing file...\n");
  fflush(stdout);
  if (fp!=NULL) fclose(fp);

  // // Close mask files
  // if (fp2!=NULL && out_mask==1){
  //   printf("mask_mod: done writing, closing fp2\n");
  //   fflush(stdout);
  //   fclose(fp2);  // mask_mod: cose the mask file if it was open by option before
  // }
  // Close mask files
  if (out_mask==1){
    printf("mask_mod: done writing compressed TSV, closing fpz\n");
    fflush(stdout);
    gzclose(fpz);  // mask_mod: cose the compressed mask file if it was open by option before
  }

  return 1;
}

/**********************************************************/
/**
 * @brief Writes the six lines of one cell at one time point, one in each file
 * of the PAW format (`_all`, `_all_part2` to `_all_part6`).
 *
 * @param files The six files, in the order of their names.
 * @param cells Found cells (whether there is a FRET image).
 * @param background Backgrounds of each time point.
 * @param b The cell at one time point.
 * @param time_index Time index of each fluorescence image.
 *
 * @ingroup output
 */
static void write_paw_rows(FILE *files[6],const struct found_cells *cells,const struct time_background *background,const struct blob *b,const int *time_index){
  FILE *fp=files[0];
  FILE *fp2=files[1];
  FILE *fp3=files[2];
  FILE *fp4=files[3];
  FILE *fp5=files[4];
  FILE *fp6=files[5];
  float back;

  fprintf(fp,"% 4i % 4i % 4i % 4i  % 4i  % 10.6e  % 10.6e  % 4i ",
	      b->index,
	      time_index[b->i_time],
	      b->secs,
	      ((int)((b->x)+0.5)),
	      ((int)((b->y)+0.5)),
	      b->fluor,
	      b->a,
	      b->n);
  fprintf(fp,"% 10.6e ",
	      b->fft_stat);
  //asg--7/31/03--Don't really use these statistics any more.
  //Start replacing them with circumference, etc.
  //fprintf(fp,"% 10.6e ",b->pos_sig_mean_x);
  //fprintf(fp,"% 10.6e ",b->pos_sig_mean_y);
  //fprintf(fp,"% 10.6e ",b->pos_sig_mean_r);
  //fprintf(fp,"% 10.6e ",b->pos_sig_rms_r);
  //fprintf(fp,"% 10.6e ",b->neg_sig_mean_x);
  fprintf(fp,"% 10.6e ",b->circumference);
  fprintf(fp,"% 10.6e ",b->major_axis_length1);
  fprintf(fp,"% 10.6e ",b->minor_axis_length1);

  //fprintf(fp,"% 10.6e ",b->major_axis_length2);
  //fprintf(fp,"% 10.6e ",b->minor_axis_length2);
  //asg--9/14/04-->Fill this position with the nuclear stuff.
  //Changed in output_...9.kumac's also.
  fprintf(fp,"% 10.6e ",b->fl_nucleus3);
  fprintf(fp,"% 10.6e ",b->area_nucleus3);

  //      fprintf(fp,"% 10.6e ",b->neg_sig_mean_y);
  fprintf(fp,"% 4i ",b->flag);
  fprintf(fp,"% 10.6e ",b->vol_rotation);
  //fprintf(fp,"% 10.6e ",b->neg_sig_mean_r);
  //fprintf(fp,"% 10.6e ",b->neg_sig_rms_r);
  fprintf(fp,"% 10.6e ",b->vol_cone);

  //fprintf(fp,"% 10.6e ",total_area[b->i_time]);
  //fprintf(fp,"% 10.6e ",total_fluorescence[b->i_time]);
  fprintf(fp,"% 10.6e ",b->vacuole_area);
  fprintf(fp,"% 10.6e ",b->vacuole_fl);
  back=background_of_cell(cells,background,b);
  fprintf(fp,"% 10.6e ",back);
  fprintf(fp,"\n");
  //And stuff related to changing the radius of the cells
  //(Put in new file so paw can read it all in)
  fprintf(fp2,"% 10.6e ",b->fluor_p1);
  fprintf(fp2,"% 10.6e ",b->area_p1);
  fprintf(fp2,"% 10.6e ",b->fluor_m1);
  fprintf(fp2,"% 10.6e ",b->area_m1);
  fprintf(fp2,"% 10.6e ",b->fluor_m2);
  fprintf(fp2,"% 10.6e ",b->area_m2);
  fprintf(fp2,"% 10.6e ",b->fluor_m3);
  fprintf(fp2,"% 10.6e ",b->area_m3);
  fprintf(fp2,"\n");

  fprintf(fp3,"% 10.6e % 10.6e % 10.6e ",
	      b->fl_nucleus1,b->fl_nucleus_from_search1,b->area_nucleus1);
  fprintf(fp3,"% 10.6e % 10.6e % 10.6e ",
	      b->fl_nucleus2,b->fl_nucleus_from_search2,b->area_nucleus2);
  fprintf(fp3,"% 10.6e % 10.6e % 10.6e ",
	      b->fl_nucleus3,b->fl_nucleus_from_search3,b->area_nucleus3);
  fprintf(fp3,"% 10.6e % 10.6e % 10.6e ",
	      b->fl_nucleus4,b->fl_nucleus_from_search4,b->area_nucleus4);
  fprintf(fp3,"% 10.6e % 10.6e % 10.6e ",
	      b->fl_nucleus5,b->fl_nucleus_from_search5,b->area_nucleus5);
  fprintf(fp3,"% 10.6e % 10.6e % 10.6e ",
	      b->fl_nucleus6,b->fl_nucleus_from_search6,b->area_nucleus6);
  fprintf(fp3,"% 10.6e % 10.6e % 10.6e ",
	      0.0,0.0,0.0);
  fprintf(fp3,"% 10.6e % 10.6e % 10.6e ",
	      0.0,0.0,0.0);
  fprintf(fp3,"\n");

			//V1.4.5
  fprintf(fp4,"% 4i % 4i ",
	      b->x_nucleus,b->y_nucleus);
  fprintf(fp4,"\n");


  //Local background stuff
  //Repeat id, time, and flag in file
  fprintf(fp5,"% 4i % 4i % 4i",
	      b->index,
	      time_index[b->i_time],
	      b->flag);
  fprintf(fp5,"% 10.6e % 10.6e % 10.6e ",
	      b->back_p5,
	      b->pixels_back_p5,
	      b->pixels_total_p5);
  fprintf(fp5,"% 10.6e % 10.6e % 10.6e ",
	      b->back_phalfminor,
	      b->pixels_back_phalfminor,
	      b->pixels_total_phalfminor);
  fprintf(fp5,"\n");

  //Volume calculations and v_effective calculations
  //Repeat id, time, and flag in file
  fprintf(fp6,"% 4i % 4i % 4i ",
	      b->index,
	      time_index[b->i_time],
	      b->flag);
  fprintf(fp6,"% 10.6e % 10.6e % 10.6e ",
	      b->surface_area,
	      b->vol_cone,
	      b->vol_sphere);
  fprintf(fp6,"% 10.6e % 10.6e % 10.6e % 10.6e % 10.6e % 10.6e ",
	      b->vol_eff_1,
	      b->vol_eff_2,
	      b->vol_eff_3,
	      b->vol_eff_4,
	      b->vol_eff_5,
	      b->vol_eff_6);
  fprintf(fp6,"\n");
}

/**********************************************************/
/**
 * @brief Writes the measurements in the format of PAW (paw_output): the same
 *        numbers as out_all, without header, split into six files (C74).
 *
 * @param basename   Output path and prefix (-o).
 * @param append     "" to overwrite or "a" to append.
 * @param time_index Time index of each image.
 * @return Status code.
 *
 * @ingroup output
 */
int output_cells(const struct found_cells *cells,const struct time_background *background,struct cell_history *tracked,char *basename, char *append, int *time_index){

  //basename is where file goes+beginning of output name
  //append is "" for overwrite or "a" for append

  int i,k;
  struct blob *b;
  //One file for each group of columns, so paw can read them all in
  const char *suffix[6]={"_all","_all_part2","_all_part3","_all_part4","_all_part5","_all_part6"};
  FILE *files[6]={NULL,NULL,NULL,NULL,NULL,NULL};
  char file[520]; //The -o name (up to 499 characters) and a suffix
  //char sys_cmd[500];
  int time1;

  char wa[3];
  int status=1; //1 if every file was written, 0 if one could not be opened

  if ((append[0]=='a')||(append[0]=='A')){
    strcpy(wa,"a"); //write and append
  }else{
    strcpy(wa,"w"); //write and overwrite
  }


  sort_by_time_points(tracked);

  //Put all cells into one file --4/24/03, so no more writing out a
  //separate file for each and every cell.
  for(k=0;k<6;k++){
    strcpy(file,basename);
    strcat(file,suffix[k]);
    if((files[k]=fopen(file,wa))==NULL){
      printf("Couldn't open file %s\n",file);
      fflush(stdout);
      status=0;
      goto close_files;  //Close the files already open (B40)
    }
  }

  for(i=0;i<tracked->n_known;i++){
    b=tracked->cs[i];
    time1=1;

    while(b->prev!=NULL){
      b=b->prev; //Go to first time point and count how many points
      time1++;
    }

    /*
    //The names have two numbers.  First is number of nodes in the list
    //and the second is the number we've labelled this cell list with
    strcpy(file,basename);
    strcat(file,"_");
    digits_to_string(file,time1,total_time);
    strcat(file,"_");
    digits_to_string(file,b->index,n_known-1);

    strcpy(file2,file);
    strcat(file2,"_part2");

    if((fp=fopen(file,"w"))==NULL){
      printf("Couldn't open file %s\n",file);
      fflush(stdout);
      return 0;
    }
    if((fp2=fopen(file2,"w"))==NULL){
      printf("Couldn't open file %s\n",file2);
      fflush(stdout);
      return 0;
    }
    */

    while(b!=NULL){
      write_paw_rows(files,cells,background,b,time_index);
      b=b->next;
    }
  }
 close_files:
  for(k=0;k<6;k++){
    if (files[k]!=NULL)fclose(files[k]);
  }

  return status;
}

/****************************************************/
/**
 * @brief Draws contours into the annotated image (one cell, or all of them).
 *
 * @ingroup output
 */
void add_boundary_points_to_data(const struct images *images,const struct found_cells *cells,struct point *p_in){

  struct point *p1;
  struct point *p2;
  int i;
  float step=.01;
  float mx,my,s;
  float x0,y0,x,y;
  int a,b,a2,b2;
	//int count; //mask_mod: uncomment for dashed boundaries

  int border;
  struct point *p_start;
  //Add boundary points for border list p_in.
  //if p_in==NULL then do all n_found borders.
  //add found_border to d[] array in appropriate place.

  border=found_border;
  p_start=p_in;
  //for(i=0;i<xmax_ymax;i++)d[i]=0;
  for(i=0;i<cells->n_found;i++){
		//count = 0; //mask_mod: uncomment for dashed boundaries
    //calculate_volume_cone_old(interior[i]);
    if (p_in==NULL)p_start=cells->boundary[i];           // "boundary" definido arriba (l:196) como: struct point *boundary[max_cells];
                                                  // ese struct point contiene la lista de coordenadas x-y de la boundary
                                                  // ¿Donde se "llena" boundary?
    for(p1=p_start;p1!=NULL;p1=p1->next){
      p2=p1->next;
      if(p2==NULL) p2=p_start; //So make full circuit
      mx=(float)( (p2->i)-(p1->i) );
      my=(float)( (p2->j)-(p1->j) );
      a=p1->i;
      b=p1->j;
      x0=(float) a;
      y0=(float) b;
      for(s=step;s<=1.0;s+=step){
        x=x0+mx*s+0.5; //0.5 to round off (place integers in middle of bins)
        y=y0+my*s+0.5;
	      a2=(int) x;
        b2=(int) y;
				//if(count%5!=3&&count%5!=4){ //mask_mod: uncomment for dashed boundaries
					if(((a!=a2)||(b!=b2))&&(a2>=0)&&(a2<images->xmax)&&(b2>=0)&&(b2<images->ymax)){
						//New point
						a=a2;
						b=b2;
						images->d[(b*images->xmax+a)]=border;  // border=found_border; tif_routines.h: #define found_border 5
					}
				//} //mask_mod: uncomment for dashed boundaries
      }
			//count++; //mask_mod: uncomment for dashed boundaries
    }
    //A hack--break out of loop if only doing the passed in list.
    if(p_in!=NULL) break;
  }

  return;
}

/****************************************************/
/**
 * @brief Draws a list of points (a contour or an interior) with one intensity;
 * helper of add_cell_mask_data().
 *
 * @ingroup output
 */
void add_points_to_data(const struct images *images,struct point *p_start, int cell_id){
	// mask_mod: this is a helper function for "add_boundary_and_interior_points_to_data".
	// It is called with a p_start pointer as argument, which points to the first
	// point (pixel) in a linked list of either boundary or interior points.

	struct point *p1;
	struct point *p2;
	int i;
	float step=.01;
	float mx,my,s;
	float x0,y0,x,y;
	int a,b,a2,b2;

	//Loop over boundary/interior points until reaching the end
	for(p1=p_start;p1!=NULL;p1=p1->next){
		p2=p1->next;
		if(p2==NULL) p2=p_start; //So make full circuit

		// Calculate x-shift and y-shift between current and next point
		mx=(float)( (p2->i)-(p1->i) );
		my=(float)( (p2->j)-(p1->j) );

		// Get xpos and ypos of current point
		a=p1->i;
		b=p1->j;

		x0=(float) a;
		y0=(float) b;

		// mask_mod: Not sure what this loop achieves
		for(s=step;s<=1.0;s+=step){
			x=x0+mx*s+0.5; //0.5 to round off (place integers in middle of bins)
			y=y0+my*s+0.5;

			//Convert to integers
			a2=(int) x;
			b2=(int) y;

			if(((a!=a2)||(b!=b2))&&(a2>=0)&&(a2<images->xmax)&&(b2>=0)&&(b2<images->ymax)){
				//New point
				a=a2;
				b=b2;
				//Add to image array (b*xmax since it's a 1-dim array)
				// mask_mod: d>=cellid_offset is the offset to trigger the tif.c write
				// border with cell-identifying intensity
				images->d[(b*images->xmax+a)]=cell_id+cellid_offset;
			}
		}
	}
}

/****************************************************/
/**
 * @brief Draws contours and, optionally, interiors with intensity 65535 -
 * cellID - 1, for the mask options -l, -i and -w (C70, C71).
 *
 * Skips the buds merged into their mothers (x < 0): their contour is the
 * mother's (combine_cells_in_cs_array(), B48).
 *
 * @param parameters The parameters (read only, core/parameters.h).
 *
 * @ingroup output
 */
void add_cell_mask_data(const struct parameters *parameters, const struct images *images, const struct cell_history *tracked, struct point *p_in, int i_t, int fill_interior, int label_cells, int interior_offset){
	// mask_mod: this is a modification of the "add_boundary_points_to_data" function.
	// Instead of simply adding the boundaries with a flat intensity value, this
	// function adds both boundaries and (optionall) interior points, with
	// intensity values corresponding to the object's cellID.
  struct blob *cellblob;

  struct point *p1;
  struct point *p2;
  int i;
  float step=.01;
  float mx,my,s;
  float x0,y0,x,y;
  int a,b,a2,b2;

  int border;
	int interior_offset_threshold=2500; // mask_mod: used in integer division to calculate
														 					// offset between interior and boundary points.
														 					// If changed here, also change the interior_offset_threshold
														 					// definition in read_tiff_masks in Rcell2!
	interior_offset=(tracked->n_known/interior_offset_threshold+2)*interior_offset_threshold*interior_offset;

	//Add boundary points for border list p_in.
  //if p_in==NULL then do all n_known borders.
  //add found_border to d[] array in appropriate place.

	if(label_cells==1) add_cell_number_to_the_data(parameters,images,tracked,i_t);

  for(i=0;i<tracked->n_known;i++){ //Loop over all cells
    cellblob=tracked->cs[i]; 			// cs is defined above as "struct blob *cs[max_cells];"
                    			// therefore cs is a list of "blob" objects, each representing a cell's data
                    			// defined below as cs[n_known]=bnew;
    if(cellblob->i_time==i_t){
      if(((cellblob->x)<0.0)||((cellblob->y)<0.0)) continue; // a bud merged into its mother (combine_cells_in_cs_array(), B48): its lists are no longer its own
      border=cellblob->index; // mask_mod: get cellID for pixel intensity value

      //Write number i at position (b->x,b->y)
      //     printf("Adding number %i at (%e,%e).\n",b->index,b->x,b->y);
      //fflush(stdout);

      //p_in==NULL when function is called, meaning that no objects have yet been
      //treated. Therefore, put p_start=boundary[i] to point to get first cell
      //if (p_in==NULL)p_start=boundary[i];         // mask_mod: replace p_start=boundary[i]; by p_start=cellblob->boundary;
      if (p_in==NULL){															// mask_mod: cellblob is cs[i] which in turn is one "blob", so we'll use its boundary element
				// mask_mod: fill interior
		  	if(fill_interior==1){
		  		add_points_to_data(images,cellblob->interior,border+interior_offset);
		  	}
				// mask_mod: add boundary
				add_points_to_data(images,cellblob->boundary,border);
		  }
    }
  }

  return;
}
