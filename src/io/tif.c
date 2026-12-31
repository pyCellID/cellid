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
#include <string.h>
#include <stdint.h>
#include <limits.h>
#include <tiffio.h>
#include <time.h>
#include "io.h"
#include "memory/memory.h"


//We'll write the data into c[][] and fl[][].  These are declared
//extern in tif_routines.h.

#define  xmax8  255.0
#define xmax16 65535.0

//Whether to invert c[][] or not (sometimes boundary of cells has deeper dark
//spots than light) (the inversion is c-->(max-c)).  1=yes, 0=no
//dark==NULL means no correction, otherwise points to an image to
//subtract from the data.
/**
 * @brief Reads a TIFF image into an array of floats (8 or 16 bits).
 *
 * @param file          Image file.
 * @param invert        1 to invert the image (each value becomes max - value).
 *                      No option or parameter of Cell-ID sets it today (M24).
 * @param dark          Image to subtract, or NULL.
 * @param xmax_address  Receives the width.
 * @param ymax_address  Receives the height.
 * @return The image, x varying fastest; NULL if the file cannot be read, if
 *         it is not supported (more than one sample per pixel, tiles, more
 *         pixels than an int counts: B35 to B37) or if memory runs out.
 *
 * @ingroup io
 */
float *get_data_from_tif_file(char *file,
            int invert,
            float *dark,
            int *xmax_address,
            int *ymax_address){

  TIFF *tif;

  tdata_t buf;
  uint32_t image_width,image_length,row,rowsperstrip;
  uint16_t planarconfig,bitspersample,samplesperpixel;
  uint16_t photometric; //whether black or white is high

  int scanline_size;

  float array_max;

  unsigned short *data_16;
  unsigned short *tmp_p;

  unsigned char *data_8;
  unsigned char *tmp_p8;

  //float c_max; //For inversion
  float *image_data;

  //Make the datetime_array[] two long because the TIFFGetField
  //call below wants a pointer to an array, and I want to make sure
  //that it doesn't attempt to write to datatime_array[1] also.
  char *datetime_array[]={"abcdefghijklmnopqrstuvwxyz.",
        "abcdefghijklmnopqrstuvwxyz."};
  char *datetime;
  int i;
  int xmax,ymax;
  int xmax_ymax;

  // we turn off Warnings (maybe a bad idea) since many photoshop images
  // have newfangled tags that confuse libtiff
  // See: research.cs.wisc.edu/graphics/Courses/638-f1999/Examples/TIFF/TiffTest/tiffTest.cpp
  TIFFErrorHandler warn = TIFFSetWarningHandler(0);

  if((tif=TIFFOpen(file,"r"))==NULL){
    printf("Can't open file %s.\n",file);
    return NULL;
  }

  // turn warnings back on, just in case
  TIFFSetWarningHandler(warn);

  //Get data from file (code lifted from
  //http://www.libtiff.org/libtiff.html#Version)
  if(tif){

    //Get some header fields in case we want to write a tiff file
    TIFFGetField(tif,TIFFTAG_IMAGEWIDTH, &image_width);
    TIFFGetField(tif,TIFFTAG_IMAGELENGTH, &image_length);
    TIFFGetField(tif,TIFFTAG_PHOTOMETRIC, &photometric);
    TIFFGetField(tif,TIFFTAG_DATETIME,datetime_array);
    datetime=datetime_array[0];

    //    printf("Photometric is %i.\n",photometric);
    //printf("Image Width and length in pixels = %i, %i\n",
    //     image_width,image_length);

    //Only grey-level images in strips (not tiles), with a number of pixels
    //an int can count (B35, B36, B37): checked before any size is computed
    //or memory reserved.
    if(TIFFIsTiled(tif)){
      printf("Cell-ID reads images in strips only: %s is tiled.\n",file);
      TIFFClose(tif);
      return NULL;
    }
    TIFFGetFieldDefaulted(tif,TIFFTAG_SAMPLESPERPIXEL, &samplesperpixel);
    if(samplesperpixel!=1){
      printf("Cell-ID reads grey-level images only: %s has %i samples per pixel.\n",
             file,samplesperpixel);
      TIFFClose(tif);
      return NULL;
    }
    if((image_width==0)||(image_length==0)||
       ((uint64_t)image_width*image_length>INT_MAX)){
      printf("Image size %ux%u of %s is not supported.\n",
             image_width,image_length,file);
      TIFFClose(tif);
      return NULL;
    }

    xmax=image_width;
    ymax=image_length;
    *xmax_address=xmax;
    *ymax_address=ymax;

    xmax_ymax=xmax*ymax;
    //Will put data in *image_data
    image_data=(float *)cellid_malloc(xmax_ymax*sizeof(float));
    if(image_data==NULL){
      printf("Not enough memory to read %s.\n",file);
      TIFFClose(tif);
      return NULL;
    }

    TIFFGetField(tif,TIFFTAG_PLANARCONFIG, &planarconfig);
    //Don't really know what this is, but need it for writing TIFF below
    //printf("Planar Configuration = %i\n",planarconfig);

    TIFFGetField(tif,TIFFTAG_BITSPERSAMPLE, &bitspersample);
    //printf("Bits per pixel = %i\n",bitspersample);
    if((bitspersample!=8)&&(bitspersample!=16)){
      printf("Unknown bits per pixel size: %i.\n",bitspersample);
      free(image_data);
      TIFFClose(tif);
      return NULL;
    }

    TIFFGetField(tif,TIFFTAG_ROWSPERSTRIP, &rowsperstrip);
    //printf("Rows per strip = %i\n",rowsperstrip);

    scanline_size=TIFFScanlineSize(tif);
    //printf("Scsanline size = %i.\n",scanline_size);
    buf = _TIFFmalloc(scanline_size);

    //Allocate space for reading 16-bit data or 8-bit data
    if(bitspersample==16){
      data_16=(unsigned short *)cellid_malloc(xmax_ymax*sizeof(unsigned short));
      if((buf==NULL)||(data_16==NULL)){
        printf("Not enough memory to read %s.\n",file);
        free(data_16);
        _TIFFfree(buf);
        free(image_data);
        TIFFClose(tif);
        return NULL;
      }
      tmp_p=data_16;

      for(row=0;row<image_length;row++){
  if(TIFFReadScanline(tif,buf,row,1)<0){
    printf("Can't read row %u of %s.\n",row,file);
    free(data_16);
    _TIFFfree(buf);
    free(image_data);
    TIFFClose(tif);
    return NULL;
  }
  memcpy(tmp_p,buf,scanline_size);
  tmp_p+=xmax;
      }

    }else{
      data_8=(unsigned char *)cellid_malloc(xmax_ymax*sizeof(unsigned short));
      if((buf==NULL)||(data_8==NULL)){
        printf("Not enough memory to read %s.\n",file);
        free(data_8);
        _TIFFfree(buf);
        free(image_data);
        TIFFClose(tif);
        return NULL;
      }
      tmp_p8=data_8;

      for(row=0;row<image_length;row++){
  if(TIFFReadScanline(tif,buf,row,1)<0){
    printf("Can't read row %u of %s.\n",row,file);
    free(data_8);
    _TIFFfree(buf);
    free(image_data);
    TIFFClose(tif);
    return NULL;
  }
  memcpy(tmp_p8,buf,scanline_size);
  tmp_p8+=xmax;
      }

    }

    _TIFFfree(buf);

    TIFFClose(tif);
  }

  if(bitspersample==16){

    for(i=0;i<xmax_ymax;i++){
      image_data[i]=(float)data_16[i];
    }
    free(data_16);

  }else{
    for(i=0;i<xmax_ymax;i++){
      image_data[i]=(float)data_8[i];
    }
    free(data_8);
  }

  //Subtract off dark image if it was requested
  if (dark!=NULL){
    for(i=0;i<xmax_ymax;i++){
      image_data[i]-=(dark[i]);
    }
  }

  //Check if want to use inverted image
  if(invert==1){
    array_max=-1.0;
    for(i=0;i<xmax_ymax;i++){
      if(image_data[i]>array_max)array_max=image_data[i];
    }
    for(i=0;i<xmax_ymax;i++){
      image_data[i]=array_max-image_data[i];
    }
  }

  return image_data;
}

/******************************************************/
/**
 * @brief Writes an image to a TIFF file, optionally with contours or labels
 * drawn on it.
 *
 * Used for the annotated images (`.out.tif`), whose format depends on the mask
 * options -l, -i, -m and -w (C70-C72).
 *
 * @return 1 when the image is written; 0 when the file cannot be opened
 *         (libtiff prints why) or the bit depth is not 8 or 16.
 *
 * @ingroup io
 */
int output_data_to_tif_file(char *file,
                            float *output_data,
                            int xmax_data,
                            int ymax_data,
                            int *labels,
                            int type,
                            int bit_size,
                            int invert,
                            int mask_output){


  //Output array output_data to a file.
  //The array labels tells where to add boundaries, etc. (NULL for none)
  //(xmax_data,ymax_data)=size of input array (ie, "output_data")

  //uint32 rowsperstrip=8;
  uint32_t planarconfig=1;
  uint16_t bitspersample=8;
  uint32_t image_width=xmax_data;
  uint16_t photometric=1;

  float tmp;
  float onetmp;

  float array_max,array_min;
  float scale;

  tdata_t data_buf;

  TIFF *tif;

  int i,j,k;

  unsigned char *p_char;
  unsigned short *p_short;

  //  char *datetime;
  char datetime[50];
  time_t rawtime;
  struct tm * timeinfo;

  int u;

  //mask_mod
  float intensity_max=xmax16;
  float labels_max;
  float intensity_offset=5050.0;

  //Get max and min image pixel values
  array_max=0.0;
  array_min=1.0e15;
  for(j=0;j<ymax_data;j++){
    for(i=0;i<xmax_data;i++){
      u=j*xmax_data+i;
      if(output_data[u]>array_max)array_max=output_data[u];
      if(output_data[u]<array_min)array_min=output_data[u];
    }
  }

  // mask_mod: unique cell boundaries value will surely need enough bits.
  // 8 bits (for 255 CellIDs) may not be enough.
  if (mask_output>0 && type==0) {
    bit_size=16;
    if(mask_output==2){
      labels_max=0.0;
      // Get max labels value
      if (labels!=NULL){
        for(j=0;j<ymax_data;j++){
          for(i=0;i<xmax_data;i++){
            u=j*xmax_data+i;
            if(labels[u]-cellid_offset>labels_max) labels_max=labels[u]-cellid_offset;
          }
        }
      }
      // Calculate max allowed intensity value
      // This ensures that image instensities are at least "intensity_offset"
      // points from mask intensities.
      intensity_max=intensity_max-(intensity_offset+labels_max+1);
    }
  }

  //Calculate scale factor for pixel intensity normalization
  if (array_max>array_min){
    scale=1.0/(array_max-array_min);
  }else{
    scale=0.0;
  }

  bitspersample=(uint16_t)bit_size;

  //Value of one degree of grayness:
  if (bitspersample==8){
    onetmp=1.0/(scale*xmax8);
  } else{
    onetmp=1.0;
  }

  tif=TIFFOpen(file,"w");
  if(tif==NULL){ //libtiff has already said why (B29, fixed in 1.5.1)
    return 0;
  }

  //Set some headers that need to be set
  TIFFSetField(tif,TIFFTAG_IMAGEWIDTH, image_width);
  TIFFSetField(tif,TIFFTAG_PLANARCONFIG, planarconfig);
  TIFFSetField(tif,TIFFTAG_BITSPERSAMPLE, bitspersample);
  TIFFSetField(tif,TIFFTAG_PHOTOMETRIC, photometric);
  //  TIFFSetField(tif,TIFFTAG_ROWSPERSTRIP, rowsperstrip);


  //Write out current time into file
  time(&rawtime); //rawtime=current time since Jan 1, 1970 in seconds
  timeinfo=localtime(&rawtime);
  //datetime=asctime(timeinfo);
  strftime(datetime,sizeof(datetime),"%Y:%m:%d %H:%M:%S",timeinfo);
  TIFFSetField(tif,TIFFTAG_DATETIME, datetime);

  //Allocate space for data (either 16-bit or 8-bit)
  if(bitspersample==8){
    data_buf = (unsigned char *)cellid_malloc(xmax_data);
    p_char=data_buf;
  }else if(bitspersample==16){
    data_buf = (unsigned short *)cellid_malloc(xmax_data*2);
    p_short=data_buf;
  }else{
    printf("Bits per sample too high: %i.\n",bitspersample);
    TIFFClose(tif);
    return 0;
  }
  if(data_buf==NULL){ //Out of memory: as any file that cannot be written (exit code 7)
    printf("Not enough memory to write %s.\n",file);
    TIFFClose(tif);
    return 0;
  }

  //Loop over all pixels in image
  for(j=0;j<ymax_data;j++){
    for(i=0;i<xmax_data;i++){
      //in bounds (get position in 1D-array corresponding to XY coordinate)
      u=j*xmax_data+i;
      //Get pixel value
      tmp=output_data[u];
      //Convert data to 8 bit or 16 bit
      if(invert==1){ //Flip values back from array_max-c[][]
        if(tmp>0.0)tmp=array_max-tmp;
      }

      if (labels!=NULL){
        //type determines what set of labels to write out
        // "labels" corresponds to the "d" array in "add_boundary_points_to_data" (segment.c)
        k=labels[u];
        if (type==0){   // The default value for BF type and flat_cors is 0.
          // As modified in segment.c, values of "k=labels[u]" >= cellid_offset
          // should be cell boundary or interior points (a different value per
          // cellID starting at cellid_offset).
          if(k>=cellid_offset){
            // mask_mod: Subtract cellid_offset from k to adjust for the offset
            // defined in "add_points_to_data" to recover true cellID. Also add
            // "1" since CellIDs are zero-indexed, and we want to reserve
            // max_intensity for cell numbers.

            // (1+k-cellid_offset) is then subtracted from xmax16 to ensure that
            // mask points have the maximal image intensity values
            tmp=xmax16-(1+k-cellid_offset);
          }else if(k==found_border){
            // mask_mod: this triggers when mask_output==0
 				    tmp=array_max;
 				  }else if(k==found_border_a){
 				    tmp=array_max-onetmp;
 				  }else if(k==found_border_b){
 				    tmp=array_max-(2.0*onetmp);
 				  }else if(k==found_border_c){
 				    tmp=array_max-(3.0*onetmp);
 				  }else if(k==found_border_d){
 				    tmp=array_max-(4.0*onetmp);
 				  }else if(k==found_border_e){
 				    tmp=array_max-(5.0*onetmp);
 				  }else if(k==found_border_f){
 				    tmp=array_max-(6.0*onetmp);
 				  }else if(k==found_border_g){
 				    tmp=array_max-(7.0*onetmp);
          }else if(k==cell_label){
            if(mask_output>0){
              //mask_mod: set cell labels/numbers to max image value
              tmp=xmax16;
            } else{
              //mask_mod: original output
              tmp=array_max-(15.0*onetmp);
            }
          }else if(k==delete_pixel){
				    tmp=array_min;
          }else {
            if(mask_output==1){
              // mask_mod: sets image pixels (i.e., non-label pixels) to zero.
              // this makes background black
              tmp=0.0;
            } else if(mask_output==2){
              // mask_mod: scales image pixels (i.e., non-label pixels) such
              // that their intensities range from 0 to "intensity_max".
              tmp=(tmp-array_min)*scale*intensity_max;
            }
          }
        }else if (type==1){                // The default value for FL type is 1
          if(labels[u]==found_border){
            tmp=array_max;
          } else if(k>=cellid_offset){
            tmp=array_max-(k-cellid_offset)*onetmp;
          }

        }else if (type==2){                // The default value for third_image type is 2
          if(labels[u]==found_border){
            tmp=array_max;
          }else if (labels[u]==cell_nucleus){
            tmp=array_max-5.0;
          }
        }
      }

      if(bitspersample==8){
        *(p_char+i)=(unsigned char) ((tmp-array_min)*scale*xmax8);
      }else{
        if (tmp<0.0) tmp=0.0;
        if(tmp>xmax16)tmp=xmax16;
        *(p_short+i)=(unsigned short) tmp;
        //Original is assumed to be 16-bit data, so just replace it here.
      }
    }
    TIFFWriteScanline(tif,data_buf,j,1);
  }

  TIFFClose(tif);
  free(data_buf);
  return 1;
}
