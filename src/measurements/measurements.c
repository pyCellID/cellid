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
 * Functions of module measurements moved verbatim from segment.c
 * (docs/developer/reorganization.md).
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "core/state.h"
#include "segmentation/segmentation.h"  // struct found_cells
#include "geometry/geometry.h"
#include "io/io.h"
#include "core/parameters.h"
#include "core/images.h"
#include "measurements.h"

/* Variables moved from segment.c, used only by this module. */
float back_cur=0.0;
struct point *p_nuclear_center[max_cells];

/*************************************************************/
/**
 * @brief Places the nucleus of each cell at its geometric centre: the mean of
 *        its interior pixels, rounded (`force_nucleus_in_center`, P06).
 *
 * Until 1.6.0 this was part of internal_structure(). The centre is computed
 * again each time, in case the cells were re-aligned.
 *
 * @param cells      The found cells (their interiors).
 * @param nloop_low  First cell.
 * @param nloop_high One past the last cell.
 * @ingroup measurements
 */
static void geometric_nuclear_centres(const struct found_cells *cells,int nloop_low,int nloop_high){
  int i;
  float tmpx,tmpy;
  int n_p;
  struct point *p;


    for (i=nloop_low;i<nloop_high;i++){
      //printf("----> %i %e %e\n",i,mean_x[i],mean_y[i]);fflush(stdout);
      if(p_nuclear_center[i]==NULL){
				p_nuclear_center[i]=(struct point *)malloc(sizeof(struct point));
      }
      //Recalculate geometric center in case re-aligning cells
      tmpx=0.0;
      tmpy=0.0;
      n_p=0;
      for(p=cells->interior[i];p!=NULL;p=p->next){
				tmpx+=( (float)(p->i) );
				tmpy+=( (float)(p->j) );
				n_p++;
      }
      tmpx/=((float)n_p);
      tmpy/=((float)n_p);
      p_nuclear_center[i]->i=(int)(tmpx+0.5);
      p_nuclear_center[i]->j=(int)(tmpy+0.5);
    }
}

/*************************************************************/
/**
 * @brief Measures the nucleus of one cell with the disc of one radius: the
 *        disc where the search image is brightest (P13, C54), its centre
 *        (xpos.nucl, ypos.nucl, for the first radius), its area and the sums
 *        of the fluorescence and the search image over it. With a third image
 *        and `third_image nuclear_label`, the first disc is marked in d[].
 *
 * Until 1.6.0 this was part of internal_structure().
 *
 * @param parameters The parameters (nucleus_radii, third_image_type).
 * @param images     The images (fluorescence, third image, d[]).
 * @param cell_fl    Where the nucleus columns are written.
 * @param cells      The found cells (their interiors).
 * @param array      The image searched: the third image or the fluorescence.
 * @param i          The cell.
 * @param itype      The radius (0 to nucleus_distribution_types-1).
 * @param list_x_out Where the x of the disc pixels is left (for the FRET copy).
 * @param list_y_out Where the y of the disc pixels is left.
 * @param n_list_out Where the number of disc pixels is left.
 * @ingroup measurements
 */
static void measure_nucleus_disc(const struct parameters *parameters,const struct images *images,struct cell_fluorescence *cell_fl,const struct found_cells *cells,float *array,int i,int itype,int **list_x_out,int **list_y_out,int *n_list_out){
  int k;
  int u;
  float sum1,sum2;
  int *list_x;
  int *list_y;
  int n_list;
  float nucleus_radius;


			//V1.4.5 ussing the no Gaussian code only (see commented code below)
				//Now loop over each interior point and maximize a disk of
				//of fluorescence centered at that point.  Make sure the disk
				//is entirely within the cell.
			nucleus_radius=((float)parameters->nucleus_radii[itype]);

				maximum_pixels_within_fixed_radius(array,images->xmax,images->ymax,
						   cells->interior[i],
						 nucleus_radius,
						 &list_x,&list_y,&n_list,
						 (p_nuclear_center+i));
				//list_x[],list_y[] are a set of n_list points that start at the
				//center of a circle of radius nucleus_radius that have the brightest
				//per_pixel values of array[].
				//*(p_nuclear_center) contains new value if started out NULL.

				if(itype==0){
					cell_fl->x_nucl[i]=p_nuclear_center[i]->i;
					cell_fl->y_nucl[i]=p_nuclear_center[i]->j;
				}

				cell_fl->area_nucleus[i][itype]=((float)n_list);
				sum1=0.0;
				sum2=0.0;
				for (k=0;k<n_list;k++){
				u=(list_y[k]*images->xmax)+(list_x[k]);
				sum1+=images->fl[u];
				sum2+=array[u];
				}
				cell_fl->fl_nucleus[i][itype]=sum1; //Value from fluorescence array
				cell_fl->fl_nucleus_from_search[i][itype]=sum2; //The value from search image

				if ((array==images->third_image)&&(parameters->third_image_type==nuclear_label)&&
			(itype==0)){
				//Mark nuclear boundaries in d[] array
				//printf("For cell %i: %i pixels\n",i,n_list);fflush(stdout);
				for (k=0;k<n_list;k++){
				u=(list_y[k]*images->xmax)+(list_x[k]);
				images->d[u]=cell_nucleus;
				//if (i==0){
				//  printf("Nucleus: (x,y)=(%i,%i)\n",list_x[k],list_y[k]);
				//}
				}
				//	}else if ((array==third_image)&&(itype==do_contiguous)&&
				  //		  (third_image_type==vacuole_label)){
				//	  //For the vacuole label, use the do_contiguous[] method
				//for (k=0;k<n_list;k++){
				//  u=(list_y[k]*xmax)+(list_x[k]);
				//  d[u]=cell_nucleus;
				//  //if (i==0){
				//  //  printf("Nucleus: (x,y)=(%i,%i)\n",list_x[k],list_y[k]);
				//  //}
				//	}
				}

  *list_x_out=list_x;
  *list_y_out=list_y;
  *n_list_out=n_list;
}

/*************************************************************/
/**
 * @brief With a FRET split image, measures the disc of one cell in the other
 *        half: the same pixels, moved by the difference between the centres
 *        of the cell and its copy, give the area and the sums of the copy.
 *        With `third_image nuclear_label`, the first disc is marked in d[],
 *        as in the half searched (B53).
 *
 * Until 1.6.0 this was part of internal_structure().
 *
 * @param parameters The parameters (third_image_type).
 * @param images     The images (fluorescence, d[]).
 * @param cell_fl    Where the nucleus columns of the copy are written.
 * @param shape      The centres of the cells (mean_x, mean_y).
 * @param cells      The found cells (n_before_fret_copy).
 * @param array      The image searched: the third image or the fluorescence.
 * @param i          The cell.
 * @param itype      The radius (0 to nucleus_distribution_types-1).
 * @param flag       0: cell i is in the lower half; 1: in the upper half.
 * @param list_x     The x of the disc pixels (measure_nucleus_disc()).
 * @param list_y     The y of the disc pixels.
 * @param n_list     The number of disc pixels.
 * @ingroup measurements
 */
static void copy_nucleus_to_other_half(const struct parameters *parameters,const struct images *images,struct cell_fluorescence *cell_fl,const struct cell_shape *shape,const struct found_cells *cells,float *array,int i,int itype,int flag,int *list_x,int *list_y,int n_list){

  int k;
  int u;
  int ix,iy;
  int npoints;
  float sum1,sum2;
  int vec_x,vec_y;
  int icopy;

				//Use the region found above for the other part of the
				//split images (after offsetting to the other part).
				if (flag==0){
				icopy=i+cells->n_before_fret_copy; //bottom to top
				}else{
				icopy=i-cells->n_before_fret_copy; //top to bottom
				}
				vec_x=((int)(shape->mean_x[icopy]-shape->mean_x[i])); //To go from cell i
				vec_y=((int)(shape->mean_y[icopy]-shape->mean_y[i])); //to cell icopy
				//if ((fret_copy_type[i]==0)&&
				//    (fret_copy_type[icopy]==0)){
				//  printf("%e   %e   %e\n",mean_x[i],
				//		   (mean_x[icopy]-mean_x[i]),
				//	   (mean_y[icopy]-mean_y[i]));fflush(stdout);
				//}

				npoints=0;
				sum1=0.0;
				sum2=0.0;
				for (k=0;k<n_list;k++){
				ix=(list_x[k])+vec_x;
				iy=(list_y[k])+vec_y;
				//Make sure still in bounds (just in case)
				if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
				npoints++;
				u=(iy*images->xmax)+ix;
				sum1+=images->fl[u];
					sum2+=array[u];
				if ((array==images->third_image)&&(parameters->third_image_type==nuclear_label)&&(itype==0))(images->d[u]=cell_nucleus);  //As in the half searched (B53)
				}
				}
				cell_fl->area_nucleus[icopy][itype]=((float)npoints);
				cell_fl->fl_nucleus[icopy][itype]=sum1;
				cell_fl->fl_nucleus_from_search[icopy][itype]=sum2;
}

/*************************************************************/
/**
 * @brief Nucleus (and vacuole) of every cell.
 *
 * The nucleus is placed at the position, inside the cell, where the disc of
 * radius nucleus_radius_1 gathers the most fluorescence (P13); with a third
 * image and `third_image nuclear_label`, that image is searched instead (C54),
 * and with `vacuole_label`, a masked copy of it (C55). Ties are resolved by
 * scan order (C51). Around that position, the discs of nucleus_radius_1 to _6
 * (2 to 7 pixels by default; 0 means the whole cell) give a.nucl1 to a.nucl6
 * and the f.nucl and f.nucl.tag columns, cut by the contour; f.nucl and a.nucl
 * repeat the third disc (P05, C56). The vacuole comes from find_vacuole().
 *
 * @param parameters The parameters (read only, core/parameters.h).
 * @param recalculate_internal 1 to search again (main() sets it); set to 0 here.
 * @param flag  Which image to search (fluorescence, or part of a FRET image).
 * @param flag2 0 to use the cell's geometric centre
 *              (`force_nucleus_in_center`, P06), 1 to search the image. With a
 *              third image, main() always passes 1 (B24).
 *
 * @par Columns of out_all
 * xpos.nucl and ypos.nucl (x_nucl[], y_nucl[]), f.nucl1 to f.nucl6 and
 * a.nucl1 to a.nucl6 (fl_nucleus[], area_nucleus[]), f.nucl and a.nucl (the
 * third disc) and f.nucl.tag1 to f.nucl.tag6 (fl_nucleus_from_search[]).
 *
 * @ingroup measurements
 */
void internal_structure(const struct parameters *parameters,const struct images *images,struct cell_fluorescence *cell_fl,const struct cell_shape *shape,const struct found_cells *cells,int *recalculate_internal,int flag,int flag2){
  //Search through the found cells and within
  //each cell, make some statistics related to the internal structure
  //of the fluorescence in that cell.

  //First we look for a nucleus based on brightest circle of fixed
  //radius in fluorescence.
  //Then we calculate the membrane fluorescence and how many pixels
  //went into that sum.

  //flag2==0 means use geometric center, 1 means use image according to flag
  //flag==0 means use the FL image to find nucleus, or, for
  //        the fret case, use the lower part of fret image.
  //flag==1 means use the upper part of the FRET image


  int i;
  int itype;

  float *array;

  int nloop_low,nloop_high;
  int *list_x;
  int *list_y;
  int n_list;

  //int do_gauss=(nucleus_distribution_types-1);
  //  int do_contiguous=(nucleus_distribution_types-1);
  //int do_contiguous=-999; //Drop this method 7/29/03
  //int all_pixels=(nucleus_distribution_types-2);


  //float gauss_x,gauss_y,gauss_sig;
  //float back;


  //double dsum1,dsum2;
  //double f1,f2,wt,sum_wt;
  //double dtmp1,dtmp2,dr2,half_inv_sig2;
  //double mu_x,mu_y;

  static int first=1;

  if (first==1){
    first=0;
    printf("Initializing nuclear centers array.\n");
    for(i=0;i<max_cells;i++){
      p_nuclear_center[i]=NULL;
    }
  }

  if (flag>1){
    printf("Unknown flag value in internal_structure(%i)\n",flag);
    return;
  }

  //Loop over each of the found cells
  if (cells->have_fret_image==1){
    if (flag==0){ //Using lower part of image
      nloop_low=0;
      nloop_high=cells->n_before_fret_copy;
    }else if (flag==1){
      nloop_low=cells->n_before_fret_copy;
      nloop_high=cells->n_found;
    }
  }else{
    nloop_low=0;
    nloop_high=cells->n_found;
  }

  if (flag2==0){//Use geometric center of the cell
    geometric_nuclear_centres(cells,nloop_low,nloop_high);
  }else{ // (flag2==1) use image acording to flag
    if (*recalculate_internal==1){ //We haven't searched these
      //cells yet. Set centers to be NULL so they get set below
      for (i=nloop_low;i<nloop_high;i++){
				free(p_nuclear_center[i]);
				p_nuclear_center[i]=NULL;
      }
    }
  }
  *recalculate_internal=0; //Don't do again unless reset in cell.c

  //If there is a nuclear_labelled image use that, otherwise
  //use the FL[] image itself.
  if ((images->third_image!=NULL)&&
      ((parameters->third_image_type==nuclear_label)||
       (parameters->third_image_type==vacuole_label))){
    array=images->third_image;
    printf("Internal structure using third image.\n");
  }else{
    array=images->fl;
    printf("Internal structure using fluorescence image.\n");
  }

  for(i=nloop_low;i<nloop_high;i++){ //Loop over all the cells

    for(itype=0;itype<nucleus_distribution_types;itype++){

				measure_nucleus_disc(parameters,images,cell_fl,cells,array,i,itype,&list_x,&list_y,&n_list);
				if (cells->have_fret_image==1){
				  copy_nucleus_to_other_half(parameters,images,cell_fl,shape,cells,array,i,itype,flag,list_x,list_y,n_list);
				}





			/* V1.4.5 Commented out
			//find best center, next times use that center.
      if ((itype!=do_contiguous)&&(itype!=do_gauss)){
        //do_gauss=nucleus_distribution_type - 1
				//Now loop over each interior point and maximize a disk of
				//of fluorescence centered at that point.  Make sure the disk
				//is entirely within the cell.
				if (itype<all_pixels){ //all_pixels=nucleus_distribution_types - 2
	  			nucleus_radius=(2.0+((float)itype));
				}else{
	  			nucleus_radius=-1.0; //Will simply return all pixels in interior[]
				}
				maximum_pixels_within_fixed_radius(array,xmax,ymax,
						   interior[i],
					  	 nucleus_radius,
					   	 &list_x,&list_y,&n_list,
					   	 (p_nuclear_center+i));
				//list_x[],list_y[] are a set of n_list points that start at the
				//center of a circle of radius nucleus_radius that have the brightest
				//per_pixel values of array[].
				// *(p_nuclear_center) contains new value if started out NULL.

			}else if (itype==do_contiguous){ //Do contiguous cut method
				maximum_contiguous_pixels(array,xmax,ymax,interior[i],
						  &list_x,&list_y,&n_list);
      }	else if (itype==do_gauss){
				if (third_image_type==vacuole_label){
	  			maximum_contiguous_pixels(array,xmax,ymax,interior[i],
				    	&list_x,&list_y,&n_list);

				}else{
	  			//Assume that we've already done the maximum_pixels_.... stuff
	  			back=(area_nucleus[i][all_pixels]-area_nucleus[i][all_pixels-2]);
	  			if (back<=0.0){
	    			back=0.0;
	  			}else{
	    			back=(fl_nucleus_from_search[i][all_pixels]-
	    					fl_nucleus_from_search[i][all_pixels-2])/back;
	  			}
	  			//Back is now estimated fluorescence/pixels of background
	  			get_gauss_2d_parameters(array,xmax,ymax,back,interior[i],
						  &gauss_x,&gauss_y,&gauss_sig,
					  	&list_x,&list_y,&n_list);

	  			if (gauss_sig<=0.0)gauss_sig=1.0e5; //Essentially flat

	  			//printf("------->back=%e and (%i,%i)-->(%e,%e,%e)\n",
	  			//       back,
	  			//       p_nuclear_center[i]->i,
	  			//       p_nuclear_center[i]->j,
	  			//       gauss_x,gauss_y,gauss_sig);fflush(stdout);
				}

				if ((array==third_image)&&(third_image_type==vacuole_label)){
	  			//Mark gaussian sigma on images
	  			for (k=0;k<n_list;k++){
	    			u=(list_y[k]*xmax)+(list_x[k]);
	    			d[u]=cell_nucleus;
	    			//if (i==0){
	    			//  printf("Nucleus: (x,y)=(%i,%i)\n",list_x[k],list_y[k]);
	    			//}
	  			}
				}

      }


      //Sum-up the data for non-gaussian types (or for
      //vacuole_label types do for do_gauss also)
      if ((itype!=do_gauss)||((itype==do_gauss)&&
			     (third_image_type==vacuole_label))){
				area_nucleus[i][itype]=((float)n_list);
				sum1=0.0;
				sum2=0.0;
				for (k=0;k<n_list;k++){
	  			u=(list_y[k]*xmax)+(list_x[k]);
	  			sum1+=fl[u];
	  			sum2+=array[u];
				}
				fl_nucleus[i][itype]=sum1; //Value from fluorescence array
				fl_nucleus_from_search[i][itype]=sum2; //The value from search image

				if ((array==third_image)&&(third_image_type==nuclear_label)&&
	    		(itype==0)){
	  			//Mark nuclear boundaries in d[] array
	  			//printf("For cell %i: %i pixels\n",i,n_list);fflush(stdout);
	  			for (k=0;k<n_list;k++){
	    			u=(list_y[k]*xmax)+(list_x[k]);
	    			d[u]=cell_nucleus;
	    			//if (i==0){
	    			//  printf("Nucleus: (x,y)=(%i,%i)\n",list_x[k],list_y[k]);
	    			//}
	  			}
	  			//	}else if ((array==third_image)&&(itype==do_contiguous)&&
	 			  //		  (third_image_type==vacuole_label)){
	  			//	  //For the vacuole label, use the do_contiguous[] method
	  			//for (k=0;k<n_list;k++){
	  			//  u=(list_y[k]*xmax)+(list_x[k]);
	  			//  d[u]=cell_nucleus;
	  			//  //if (i==0){
	  			//  //  printf("Nucleus: (x,y)=(%i,%i)\n",list_x[k],list_y[k]);
	  			//  //}
	  			//	}
				}
				if (have_fret_image==1){
	  			//Use the region found above for the other part of the
	  			//split images (after offsetting to the other part).
	  			if (flag==0){
	    			icopy=i+n_before_fret_copy; //bottom to top
	  			}else{
	    			icopy=i-n_before_fret_copy; //top to bottom
	  			}
	  			vec_x=((int)(mean_x[icopy]-mean_x[i])); //To go from cell i
	  			vec_y=((int)(mean_y[icopy]-mean_y[i])); //to cell icopy
	  			//if ((fret_copy_type[i]==0)&&
	  			//    (fret_copy_type[icopy]==0)){
	  			//  printf("%e   %e   %e\n",mean_x[i],
	  			//		   (mean_x[icopy]-mean_x[i]),
	  			//	   (mean_y[icopy]-mean_y[i]));fflush(stdout);
	  			//}

	  			npoints=0;
	  			sum1=0.0;
	  			sum2=0.0;
	  			for (k=0;k<n_list;k++){
	    			ix=(list_x[k])+vec_x;
	    			iy=(list_y[k])+vec_y;
	    			//Make sure still in bounds (just in case)
	    			if ((ix>=0)&&(ix<xmax)&&(iy>=0)&&(iy<ymax)){
	      			npoints++;
	      			u=(iy*xmax)+ix;
	      			sum1+=fl[u];
	     				sum2+=array[u];
	      			if (itype==0)(d[u]=cell_nucleus);
	    			}
	  			}
	  			area_nucleus[icopy][itype]=((float)npoints);
	  			fl_nucleus[icopy][itype]=sum1;
	  			fl_nucleus_from_search[icopy][itype]=sum2;
				}

      }else{ //For summing the data with gaussian weights

				mu_x=((double)gauss_x);
				mu_y=((double)gauss_y);
				half_inv_sig2=0.5/((double)(gauss_sig*gauss_sig));
				sum_wt=0.0;
				dsum1=0.0;
				dsum2=0.0;
				for(p=interior[i];p!=NULL;p=(p->next)){
	  			ix=(p->i);
	  			iy=(p->j);
	  			if ((ix>=0)&&(ix<xmax)&&(iy>=0)&&(iy<ymax)){
	    			dtmp1=((double)ix)-mu_x;
	    			dtmp2=((double)iy)-mu_y;
	   	 			dr2=(dtmp1*dtmp1+dtmp2*dtmp2);
	    			wt=exp(-dr2*half_inv_sig2);
	    			sum_wt+=wt;

	    			u=(iy*xmax+ix);
	    			f1=((double)fl[u]);
	    			f2=((double)array[u]);

	    			dsum1+=(f1*wt);
	    			dsum2+=(f2*wt);

	  			}
				}
				area_nucleus[i][itype]=3.14159*gauss_sig*gauss_sig;
				//Average intensity from fluorescence array
				if ((npoints>0)&&(gauss_sig<1000.0)){
	  			fl_nucleus[i][itype]=((float)(dsum1/sum_wt));
	  			fl_nucleus_from_search[i][itype]=
	    			((float)(dsum2/sum_wt)); //The value from search image
				}else{
	  			fl_nucleus[i][itype]=0.0;
	  			fl_nucleus_from_search[i][itype]=0.0;
				}
				if (have_fret_image==1){
	  			//Use the region found above for the other part of the
	  			//split images (after offsetting to the other part).
	 				if (flag==0){
	    			icopy=i+n_before_fret_copy; //bottom to top
	  			}else{
	    			icopy=i-n_before_fret_copy; //top to bottom
	  			}
	  			mu_x+=((double)(mean_x[icopy]-mean_x[i]));
	  			mu_y+=((double)(mean_y[icopy]-mean_y[i]));

	  			//Repeat sum for icopy image
	  			sum_wt=0.0;
	  			dsum1=0.0;
	  			dsum2=0.0;
	  			npoints=0;
	  			for(p=interior[icopy];p!=NULL;p=(p->next)){
	    			ix=(p->i);
	    			iy=(p->j);
	    			if ((ix>=0)&&(ix<xmax)&&(iy>=0)&&(iy<ymax)){
	      			npoints++;
	      			dtmp1=((double)ix)-mu_x;
	     	 			dtmp2=((double)iy)-mu_y;
	      			dr2=(dtmp1*dtmp1+dtmp2*dtmp2);
	      			wt=exp(-dr2*half_inv_sig2);
	      			sum_wt+=wt;

	      			u=(iy*xmax+ix);
	      			f1=((double)fl[u]);
	      			f2=((double)array[u]);

	      			dsum1+=(f1*wt);
	      			dsum2+=(f2*wt);

	    			}
	  			}
	  			area_nucleus[icopy][itype]=3.14159*gauss_sig*gauss_sig;
	  			if ((npoints>0)&&(gauss_sig<1000.0)){
	    			fl_nucleus[icopy][itype]=
	      				((float)(dsum1/sum_wt)); //Value from fluorescence array
	    			fl_nucleus_from_search[icopy][itype]=
	      				((float)(dsum2/sum_wt)); //The value from search image
	  			}else{
	    			fl_nucleus[icopy][itype]=0.0;
	    			fl_nucleus_from_search[icopy][itype]=0.0;
	  			}


				}
      }//End if of whether doing normal sum or gaussian weighted sums
			*/ //End V1.4.5 commented out

    }//End loop over different types of searches


    // printf("----->Cell %i: %e-->%e\n",
    //	   i,
    //	   fl_nucleus[i][3]/area_nucleus[i][3],
    //	   fl_nucleus[i][do_gauss]/area_nucleus[i][do_gauss]);fflush(stdout);


  }//End loop over all the found cells
  return;
}

/***********************************************************/
/**
 * @brief Fluorescence background of the current image (f.bg).
 *
 * Builds the histogram of the fluorescence pixels outside the cells and takes
 * its mode: the average of its three highest bins, widening the bins until
 * those three are next to each other.
 *
 * @param i_time Time index of the image.
 *
 * @bug When all background pixels have the same value, the function returns
 *      before computing and f.bg stays 0 (B03).
 * @bug When the three highest bins never come next to each other, even with
 *      the widest bins, f.bg is written as -1e6 and only the log says so (B30).
 *
 * @par Columns of out_all
 * f.bg (back_pixels[i_time]), the same for every cell of the image.
 *
 * @ingroup measurements
 */
void background_level(const struct images *images,struct overlap_map *map,const struct found_cells *cells,struct time_background *background,int i_time){
  //Calculate the mode of all the pixels that aren't found in the
  //interior of any cells.  Also calculate the total fluorescence in
  //all cells that are found.

  float h[nbins_for_cut_calculation];
  float w;

  float min_pixel_value;
  float max_pixel_value;

  float tmp;
  int i,j;
  int k;
  int u;

  float mu;
  float mu1,mu2,mu3;

  int nbins;
  int nbins_max;
  float bin_width;
  float inv_bin_width;

  int i1,i2,i3;
  float hmax1,hmax2,hmax3;
  float max_bin_width;

  int max_calc_done;

  int fret_region;

  nbins_max=nbins_for_cut_calculation;

  //  double back_calc;

  //Try a new method of averaging the largest contiguous region that's
  //not a border.  This is calculated in find_cells() above and is
  //in the variable back_average.
  /*
  if(n_pixels_for_background>0){
    back_calc=0.0;
    for(k=0;k<n_pixels_for_background;k++){
      i=(int)(pixels_for_background_x[k]);
      j=(int)(pixels_for_background_y[k]);
      back_calc+=(double)(fl[i][j]);
      printf("%i %i %e %e\n",i,j,fl[i][j],c[i][j]);fflush(stdout);
    }
    back_calc/=((double)n_pixels_for_background);
    back_pixels[i_time]=(float)(back_calc);;
    exit(0);
    return;
  }
  */

  //If no pixles found from above, try the old method of finding the
  //mode of the unused cells.

  background->back_pixels[i_time]=0.0;
  background->back_pixels_1[i_time]=0.0;
  background->back_pixels_2[i_time]=0.0;

  //First add all known cells to overlap array so we can remove them
  //from the mode calculation
  update_overlap_value(map);
  for(i=0;i<cells->n_found;i++){//was "<n_known" before 03/12/04-which is
    //wrong. interior[] is only defined for n_found.
    fill_overlap_array_with_point_list(map,cells->interior[i]);
  }

  //Get max and min pixel value for histogramming
  //Only use pixels that aren't in any other cells
  if (cells->have_fret_image==1){
    if (images->fret_labels==NULL){
      printf("No split-labels for split image in background");
      printf(" calculation.\n");
      exit(9);  // Exit code for an internal error (M18; was 0 until 1.5.0)
    }
    fret_region=1; //The upper part of the image (lower y) is labelled 2
  }

 start_fret_goto:

  min_pixel_value=1.0e30;
  max_pixel_value=-1.0;
  if (cells->have_fret_image==1){
    for(u=0;u<images->xmax_ymax;u++){
      if (images->fret_labels[u]==fret_region){
	if(map->over[u]!=map->overlap_value){
	  tmp=images->fl[u];
	  if (tmp<=0.1) continue;
	  if(tmp<min_pixel_value) min_pixel_value=tmp;
	  if(tmp>max_pixel_value) max_pixel_value=tmp;
	}
      }
    }
  }else{
    for(u=0;u<images->xmax_ymax;u++){
      if(map->over[u]!=map->overlap_value){
	tmp=images->fl[u];
	if (tmp<=0.1) continue;
	if(tmp<min_pixel_value) min_pixel_value=tmp;
	if(tmp>max_pixel_value) max_pixel_value=tmp;
      }
    }
  }

  if(min_pixel_value==max_pixel_value){
    printf("min=%e=%e=max, returning cut value of zero. \n",
	   min_pixel_value,max_pixel_value);
    return;
  }

  max_bin_width=(max_pixel_value-min_pixel_value)/10.0;

  //width of bins has to be an integer since fluorescence values
  //are actually integers from ccd camera.
  for(i=1;;i++){
    w=(max_pixel_value-min_pixel_value)/((float)i)+1.0; //~number of bins
    if (w<((float)nbins_max)) break; //is ok
  }
  bin_width=((float)i);

  background->back_pixels[i_time]=-1.0e6; //Initialization just in case can't find
  //adequate bin size.
  max_calc_done=0;
  while(max_calc_done==0){
    //Will increase bin_width in loop if think too small

    inv_bin_width=1.0/bin_width;
    w=min_pixel_value;
    for(i=0;w<=max_pixel_value;i++){
      h[i]=0.0;
      w+=bin_width;
    }

    if (cells->have_fret_image==1){
      for(u=0;u<images->xmax_ymax;u++){
	if(images->fret_labels[u]==fret_region){
	  if(map->over[u]!=map->overlap_value){
	    k=(int)(  (images->fl[u] - min_pixel_value)*inv_bin_width );
	    if((k>=0)&&(k<nbins_for_cut_calculation)){
	      h[k]+=1.0;
	    }
	  }
	}
      }
    }else{
      for(u=0;u<images->xmax_ymax;u++){
	if(map->over[u]!=map->overlap_value){
	  k=(int)(  (images->fl[u] - min_pixel_value)*inv_bin_width );
	  if((k>=0)&&(k<nbins_for_cut_calculation)){
	    h[k]+=1.0;
	  }
	}
      }
    }

    //Find highest three bins
    hmax1=-1.0;
    hmax2=-1.0;
    hmax3=-1.0;
    i1=0;
    i2=5;
    i3=10;//Initialize far apart just in case.
    w=min_pixel_value;
    nbins=0;
    for(i=0;w<=max_pixel_value;i++){
      //printf("%i %e\n",i,h[i]);fflush(stdout);
      tmp=h[i];
      if(tmp>hmax1){ //Find top three bins
	hmax3=hmax2;
	hmax2=hmax1;
	hmax1=tmp;
	i3=i2;
	i2=i1;
	i1=i;
      }else if (tmp>hmax2){
	hmax3=hmax2;
	hmax2=tmp;
	i3=i2;
	i2=i;
      }else if (tmp>hmax3){
	hmax3=tmp;
	i3=i;
      }
      w+=bin_width;
      nbins++;
    }

    //Now check that the top three bins are all near each other. If
    //not then bin width might have been too low
    i=i1-i2;
    if (i<0) i=(-i);
    j=i2-i3;
    if (j<0) j=(-j);
    k=i1-i3;
    if (k<0) k=(-k);
    if ((i>1)||((j>1)&&(k>1))){ //Make bin_width bigger
      bin_width+=1.0;
      if(bin_width>=max_bin_width){
	max_calc_done=2; //Break out of loop but flag error
      }
    }else{
      max_calc_done=1; //Done calculation, calculation ok
    }
  } //End while(max_calc_done==0)

  if (max_calc_done==2){
    printf("***** Couldn't get good mode calculation for background");
    printf("pixels. *****\n");
    background->back_pixels[i_time]=-1.0e6;
    if (cells->have_fret_image==1){
      printf("***** (for split-image region=%i\n",fret_region);
      if (fret_region==1){
	background->back_pixels_1[i_time]=-1.0e6;
      }else{
	background->back_pixels_2[i_time]=-1.0e6;
      }
    }
  }else{ //mode calculation went ok
    //Average the three top locations
    mu1=min_pixel_value+( (((float)i1)+0.5)*bin_width );
    mu2=min_pixel_value+( (((float)i2)+0.5)*bin_width );
    mu3=min_pixel_value+( (((float)i3)+0.5)*bin_width );

    mu=(mu1*hmax1+mu2*hmax2+mu3*hmax3)/(hmax1+hmax2+hmax3);

    background->back_pixels[i_time]=mu;
    back_cur=mu;
    if (cells->have_fret_image==1){
      if (fret_region==1){
	background->back_pixels_1[i_time]=mu;
      }else{
	background->back_pixels_2[i_time]=mu;
      }
    }
  }
  if (cells->have_fret_image==1){
    printf("Background in non-cells at time t=%i for region %i is %e.\n",
	   i_time,fret_region,background->back_pixels[i_time]);
    if (fret_region==1){
      fret_region=2;
      goto start_fret_goto; //To do next fret region
    }
  }else{
    printf("Background in non-cells at time t=%i is %e (bin_width=%e).\n",
	   i_time,background->back_pixels[i_time],bin_width);
  }

  return;
}

/**********************************************************/
/**
 * @brief Sums of fluorescence over every cell and its annuli.
 *
 * For each cell, sums the fluorescence image over the interior (f.tot) and over
 * the annuli (.p1, .m1, .m2, .m3), and computes the local background columns
 * from the outer contours. On a flat image each sum is the value times its
 * area (C32). The code that would leave the vacuole pixels of a
 * `third_image vacuole_label` out of the sums is disabled (`if (0==1)`), so
 * every pixel of the cell is summed (C55).
 *
 * @return Status code.
 *
 * @par Columns of out_all
 * f.tot and a.tot (fluorescence[], cell_area[]); f.tot.p1, a.tot.p1 and
 * f.tot.m1 to a.tot.m3 (the annuli); a.vacuole and f.vacuole (find_vacuole() on
 * the contour 3 pixels inside); f.local.bg, a.local, a.local.bg and the local2
 * columns. The local background arrays (back_p5[] and the others) are filled
 * through the pointer arrays flback[], pixelsback[] and pixelstotal[], so a
 * search for assignments to them finds nothing.
 *
 * @ingroup measurements
 */
int calculate_fluorescence_with_r_info(const struct images *images,struct cell_fluorescence *cell_fl,struct overlap_map *map,const struct found_cells *cells){

  int i,j;
  struct point *p;
  double total;
  float count;
  int u;
  int ix,iy;

  //Stuff for local background calculation
  struct point *p1;
  struct point *p2;
  float dx,dy,x0,y0,x,y;
  int ix2,iy2;
  float step=.01;
  float s;
  float *flback[2];
  float *pixelsback[2];
  float *pixelstotal[2];
  struct point *const *bstart[2];  //const: the contours are only read here
  struct point *b;

  int fret_region;

  int *clist_x;
  int *clist_y;
  int n_vacuole;

  //double dtmp,dtmp1,dtmp2;
  //double mu1,mu2;
  //int j;
  static int asg_time_tmp=-1;
  //static FILE *fp_tmp=NULL;

  //double mu,rms,val,tmp;
  //int j,k,iy2,u2;

  asg_time_tmp++;

  //Loop over all the interior points (assume they're already calculated)
  //and sum up fl[] array (assume it's already filled with fluorescence
  //data.
  //All calculate the distance of each pixel from the boundary.

  //If we have a third image that is a vacuole-label, then we
  //want to exclude the vacuole part of the image. To do this, we
  //have set the d[] array in the internal_structure. To speed things
  //up I do the check up front, and then just write the code twice (so
  //in case we don't want to do the check, we don't have to figure that
  //out at every point).
  //  if (third_image_type==vacuole_label){
  if (0==1){ //Asg--never do this part

    for(i=0;i<cells->n_found;i++){
      total=0.0;
      count=0.0;
      for(p=cells->interior[i];p!=NULL;p=p->next){
	ix=(p->i);
	iy=(p->j);
	if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	  u=iy*images->xmax+ix;
	  if (images->d[u]!=cell_nucleus){
	    total+=(double)(images->fl[u]);
	    count+=1.0;
	  }
	}
      }
      cell_fl->fluorescence[i]=((float)total);
      cell_fl->cell_area[i]=count; //See comment above in calculate_fluorecence()

      //radius increased by 1
      total=0.0;
      count=0.0;
      for(p=cells->interior_p1[i];p!=NULL;p=p->next){
	ix=(p->i);
	iy=(p->j);
	if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	  u=iy*images->xmax+ix;
	  if (images->d[u]!=cell_nucleus){
	    total+=(double)(images->fl[u]);
	    count+=1.0;
	  }
	}
      }
      cell_fl->fluorescence_p1[i]=((float)total);
      cell_fl->cell_area_p1[i]=count;

      //radius decreased by 1
      total=0.0;
      count=0.0;
      for(p=cells->interior_m1[i];p!=NULL;p=p->next){
	ix=(p->i);
	iy=(p->j);
	if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	  u=iy*images->xmax+ix;
	  if (images->d[u]!=cell_nucleus){
	    total+=(double)(images->fl[u]);
	    count+=1.0;
	  }
	}
      }
      cell_fl->fluorescence_m1[i]=((float)total);
      cell_fl->cell_area_m1[i]=count;

      //radius decreased by 2
      total=0.0;
      count=0.0;
      for(p=cells->interior_m2[i];p!=NULL;p=p->next){
	ix=(p->i);
	iy=(p->j);
	if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	  u=iy*images->xmax+ix;
	  if (images->d[u]!=cell_nucleus){
	    total+=(double)(images->fl[u]);
	    count+=1.0;
	  }
	}
      }
      cell_fl->fluorescence_m2[i]=((float)total);
      cell_fl->cell_area_m2[i]=count;

      //radius decreased by 3
      total=0.0;
      count=0.0;
      for(p=cells->interior_m3[i];p!=NULL;p=p->next){
	ix=(p->i);
	iy=(p->j);
	if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	  u=iy*images->xmax+ix;
	  if (images->d[u]!=cell_nucleus){
	    total+=(double)(images->fl[u]);
	    count+=1.0;
	  }
	}
      }
      cell_fl->fluorescence_m3[i]=((float)total);
      cell_fl->cell_area_m3[i]=count;

    }

  }else{

    for(i=0;i<cells->n_found;i++){

      total=0.0;
      count=0.0;
      for(p=cells->interior[i];p!=NULL;p=p->next){
	ix=(p->i);
	iy=(p->j);
	if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	  u=iy*images->xmax+ix;
	  total+=(double)(images->fl[u]);
	  count+=1.0;
	}
      }
      cell_fl->fluorescence[i]=((float)total);
      cell_fl->cell_area[i]=count; //See comment above in calculate_fluorecence()

      //radius increased by 1
      total=0.0;
      count=0.0;
      for(p=cells->interior_p1[i];p!=NULL;p=p->next){
	ix=(p->i);
	iy=(p->j);
	if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	  u=iy*images->xmax+ix;
	  total+=(double)(images->fl[u]);
	  count+=1.0;
	}
      }
      cell_fl->fluorescence_p1[i]=((float)total);
      cell_fl->cell_area_p1[i]=count;

      //radius decreased by 1
      total=0.0;
      count=0.0;
      for(p=cells->interior_m1[i];p!=NULL;p=p->next){
	ix=(p->i);
	iy=(p->j);
	if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	  u=iy*images->xmax+ix;
	  total+=(double)(images->fl[u]);
	  count+=1.0;
	}
      }
      cell_fl->fluorescence_m1[i]=((float)total);
      cell_fl->cell_area_m1[i]=count;

      //radius decreased by 2
      total=0.0;
      count=0.0;
      for(p=cells->interior_m2[i];p!=NULL;p=p->next){
	ix=(p->i);
	iy=(p->j);
	if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	  u=iy*images->xmax+ix;
	  total+=(double)(images->fl[u]);
	  count+=1.0;
	}
      }
      cell_fl->fluorescence_m2[i]=((float)total);
      cell_fl->cell_area_m2[i]=count;

      //radius decreased by 3
      total=0.0;
      count=0.0;
      for(p=cells->interior_m3[i];p!=NULL;p=p->next){
	ix=(p->i);
	iy=(p->j);
	if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	  u=iy*images->xmax+ix;
	  total+=(double)(images->fl[u]);
	  count+=1.0;
	}
      }
      cell_fl->fluorescence_m3[i]=((float)total);
      cell_fl->cell_area_m3[i]=count;

      find_vacuole(cells->interior_m3[i],images->fl,images->xmax,images->ymax,
		   &clist_x,
		   &clist_y,
		   &n_vacuole);
      //Sum of fluorescence associated with my vacuole location
      total=0.0;
      count=0.0;
      for (j=0;j<n_vacuole;j++){
	ix=clist_x[j];
	iy=clist_y[j];
	if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	  u=iy*images->xmax+ix;
	  total+=(double)(images->fl[u]);
	  count+=1.0;
	}
      }

      cell_fl->vacuole_area[i]=count;
      cell_fl->vacuole_fl[i]=((float)total);

    }

  }

  //Now do local background calculations using
  //boundary_p5 and boundary_phalfminor. To do this, mark the
  //pixels that correspond to found cells. Use the +1 radii
  update_overlap_value(map);
  for(i=0;i<cells->n_found;i++){
    fill_overlap_array_with_point_list(map,cells->interior_p1[i]);
  }
  //Copy stuff from "add_boundary_points_to_data" code. The boundary points
  //aren't necessarily contiguous....We could do interior_p5 and then
  //take the difference from interior_p4, but this should do the same.
  //Put the pointers into an array so can use the same code.

  flback[0]=cell_fl->back_p5;
  pixelsback[0]=cell_fl->pixels_back_p5;
  pixelstotal[0]=cell_fl->pixels_total_p5;
  bstart[0]=cells->boundary_p5;

  flback[1]=cell_fl->back_phalfminor;
  pixelsback[1]=cell_fl->pixels_back_phalfminor;
  pixelstotal[1]=cell_fl->pixels_total_phalfminor;
  bstart[1]=cells->boundary_phalfminor;

  for (i=0;i<cells->n_found;i++){
    //For fret image, don't cross out of fret-region. Use the
    //the fret region for this cell.
    if (cells->have_fret_image==1){
      p=cells->interior[i];
      ix=(p->i);
      iy=(p->j);
      if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	u=iy*images->xmax+ix;
	fret_region=images->fret_labels[u];
      }
    }
    for(j=0;j<2;j++){
      (flback[j])[i]=0.0;
      (pixelsback[j])[i]=0.0;
      (pixelstotal[j])[i]=0.0;
      b=(bstart[j])[i];
      for(p1=b;p1!=NULL;p1=p1->next){
	p2=p1->next;
	if(p2==NULL) p2=b; //So make full circuit

	dx=(float)( (p2->i)-(p1->i) );
	dy=(float)( (p2->j)-(p1->j) );
	ix=p1->i;
	iy=p1->j;
	x0=(float) ix;
	y0=(float) iy;
	for(s=step;s<=1.0;s+=step){
	  x=x0+dx*s+0.5; //0.5 to round off (place integers in middle of bins)
	  y=y0+dy*s+0.5;
	  ix2=(int) x;
	  iy2=(int) y;
	  if(((ix!=ix2)||(iy!=iy2))&&
	     (ix2>=0)&&(ix2<images->xmax)&&(iy2>=0)&&(iy2<images->ymax)){
	    //New point
	    ix=ix2;
	    iy=iy2;
	    if ((ix>=0)&&(ix<images->xmax)&&(iy>=0)&&(iy<images->ymax)){
	      u=iy*images->xmax+ix;
	      (pixelstotal[j])[i]+=1.0;
	      if (map->over[u]==map->overlap_value) continue;
	      if (cells->have_fret_image==1){//If we have a fret image
		if (images->fret_labels[u]!=fret_region) continue;
	      }
	      //If we're here, then we're not in another cell, or
	      //we haven't crossed a fret-boundary for fret images.
	      (pixelsback[j])[i]+=1.0;
	      (flback[j])[i]+=(images->fl[u]);
	    }
	  }
	}
      }
      //Make into an average
      if (((pixelsback[j])[i])>0.0){
	((flback[j])[i])/=((pixelsback[j])[i]);
      }else{
	(flback[j][i])=0.0;
      }
    }

  }

return 1;
}
