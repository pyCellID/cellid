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

/* Reading parameters.txt (module core): the defaults of struct parameters and
 * struct run_options, and the strict reader of the file. Until 1.6.0 this was
 * part of main() (stage 3 of docs/developer/reorganization.md). */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <errno.h>
#include <math.h>

#include "cellid.h"
#include "core/limits.h"
#include "core/parameters.h"

/**
 * @brief Reads a whole decimal number, with nothing after it.
 *
 * Unlike `%i`, a leading 0 is not octal and `0x` is not hexadecimal: `075`
 * is 75, and `8e3` or `2000.7` are not whole numbers (B21).
 *
 * @param text  the text of the value.
 * @param value where the number is stored.
 * @return 1 if the text is a whole decimal number that fits in an int, 0
 *         otherwise.
 * @ingroup core
 */
static int read_whole_number(const char *text, int *value){
  char *end;
  long number;
  errno=0;
  number=strtol(text,&end,10);
  if (end==text || *end!='\0' || errno!=0 || number<INT_MIN || number>INT_MAX){
    return 0;
  }
  *value=(int)number;
  return 1;
}

/**
 * @brief Reads a finite number, with nothing after it.
 *
 * @param text  the text of the value.
 * @param value where the number is stored.
 * @return 1 if the text is a finite number, 0 otherwise.
 * @ingroup core
 */
static int read_real_number(const char *text, double *value){
  char *end;
  double number;
  errno=0;
  number=strtod(text,&end);
  if (end==text || *end!='\0' || errno!=0 || !isfinite(number)){
    return 0;
  }
  *value=number;
  return 1;
}

/**
 * @brief Whether a word is one of a list, compared whole.
 *
 * @param word  the word.
 * @param words the accepted words, ending with NULL.
 * @return 1 if it is one of them, 0 otherwise.
 * @ingroup core
 */
static int is_one_of(const char *word, const char *const *words){
  int i;
  for(i=0;words[i]!=NULL;i++){
    if (strcmp(word,words[i])==0){
      return 1;
    }
  }
  return 0;
}

/**
 * @brief Prints an error about a line of the parameters file and counts it.
 *
 * @param file   the name of the parameters file.
 * @param number the number of the line, from 1.
 * @param text   the message, already formatted.
 * @param errors the count of errors, incremented.
 * @ingroup core
 */
static void parameter_error(const char *file, int number, const char *text,
                            int *errors){
  printf("Error in %s, line %i: %s\n",file,number,text);
  (*errors)++;
}

/**
 * @brief Reads parameters.txt into the parameters and the run options,
 *        after setting their defaults.
 *
 * Read strictly (P11, M27): one parameter per line, its name and the values
 * it takes, an optional "# note" after them; blank lines and lines starting
 * with "#" are skipped. Every error is listed with its line number.
 * Until 1.6.0 this was part of main().
 *
 * @param param_file The parameters file.
 * @param parameters Where the parameters are stored.
 * @param options    Where the settings that only main() uses are stored.
 * @return CELLID_OK; CELLID_ERR_FILE if the file cannot be opened;
 *         CELLID_ERR_PARAMETERS if it has errors (all of them printed).
 * @ingroup core
 */
cellid_status read_parameters_file(const char *param_file,struct parameters *parameters,struct run_options *options){
  static const char *const image_types[]={"brightfield",
    "confocal_transmission","metamorph_deconvolution","hexagonal_grid",NULL};
  static const char *const mappings[]={"list","time",NULL};
  static const char *const third_images[]={"nuclear_label","vacuole_label",NULL};
  static const char *const fret_words[]={"bf_top_only","bf_bottom_only",
    "bf_bottom_and_top","nuclear_top","nuclear_bottom",NULL};
  char *name,*values[3],*hash,message[2*max_strlen];
  int n_values,line_number=0,parameter_errors=0;
  FILE *fp;
  char line[max_strlen+20];
  int itmp;
  double double_tmp;
  float tmp;

  //First set parameters to default values
  *options=(struct run_options){.str_image_type="brightfield"}; //The rest: 0 or ""
  parameters->third_image_type=no_third_image; //default type, value defined in core/parameters.h as "#define no_third_image 4"
  options->nuclear_fret_lower=-1;
  parameters->image_type=bright_field;         //default, core/parameters.h says: "#define bright_field 0"
  options->fret_image=0;                    //default to false (image_type for fret images also tells what _kind_ of fret image, so set this fret_image flag also).
  parameters->overall_id_offset=-1; //flag value, will be changed to 0 later
  options->max_d_over_s_cut_t0=-999.0;
  options->max_split_d_over_minor_t0=-999.0;
  options->max_split_d_over_minor=0.5;
  options->max_d_over_s_cut=6.0;
  parameters->max_pixels_per_cell=1500;
  parameters->min_pixels_per_cell=75;
  parameters->background_reject_factor=3.0;
  parameters->I_over_U_for_match=0.2;
  parameters->nucleus_radii[0]=2; //V1.4.5 radii size initialization
  parameters->nucleus_radii[1]=3;
  parameters->nucleus_radii[2]=4;
  parameters->nucleus_radii[3]=5;
  parameters->nucleus_radii[4]=6;
  parameters->nucleus_radii[5]=7;
  options->bf_fl_mapping=bf_fl_mapping_time;//V1.2a
  options->paw_output=0; //V1.3a


  if((fp=fopen(param_file,"r"))==NULL){
    printf("\nCannot open the parameters file %s.\n",param_file);
    return CELLID_ERR_FILE;  // Exit code 7 for a file that cannot be opened (C06).
  }
  printf("Reading %s\n",param_file);
  while((fgets(line,450,fp))!=NULL){ //next line (while not EOF)
    line_number++;
    if((hash=strchr(line,'#'))!=NULL) *hash='\0'; //the note is not read
    name=strtok(line," \t\r\n");
    if(name==NULL) continue; //blank line or comment
    n_values=0;
    while(n_values<3 && (values[n_values]=strtok(NULL," \t\r\n"))!=NULL) n_values++;

    //Switches: the name alone.
    if(strcmp(name,"paw_output")==0 || strcmp(name,"force_nucleus_in_center")==0 ||
       strcmp(name,"output_individual_cells")==0 || strcmp(name,"align_fl_to_first")==0 ||
       strcmp(name,"align_fl_to_bf")==0 ||
       strcmp(name,"treat_brightfield_as_fluorescence_also")==0 ||
       strcmp(name,"align_individual_cells")==0 ||
       strcmp(name,"align_individual_cells_boundary")==0 ||
       strcmp(name,"do_recombination")==0 || strcmp(name,"recombination_all_new_cells")==0){
      if(n_values!=0){
        snprintf(message,sizeof(message),"%s is a switch and takes no value.",name);
        parameter_error(param_file,line_number,message,&parameter_errors);
      }else if(strcmp(name,"paw_output")==0){
        options->paw_output=1;
      }else if(strcmp(name,"force_nucleus_in_center")==0){
        options->force_nucleus_in_center=1;
      }else if(strcmp(name,"output_individual_cells")==0){
        options->output_individual_cells=1;
      }else if(strcmp(name,"align_fl_to_first")==0){
        options->align_fl=1;
      }else if(strcmp(name,"align_fl_to_bf")==0){
        options->align_fl=2;
      }else if(strcmp(name,"treat_brightfield_as_fluorescence_also")==0){
        options->treat_brightfield_as_fluorescence=1;
      }else if(strcmp(name,"align_individual_cells")==0){
        options->align_individual_cells=1;
      }else if(strcmp(name,"align_individual_cells_boundary")==0){
        options->align_individual_cells=1;
        options->align_individual_cells_boundary=1;
      }else if(strcmp(name,"do_recombination")==0){
        options->do_recombination=1;
      }else{ //recombination_all_new_cells
        options->recombination_cuts_type[options->n_recomb_cuts]=2;
        options->recombination_cuts[options->n_recomb_cuts]=0.0;
        options->recombination_cuts_flag[options->n_recomb_cuts]=0;
        printf("All cells produced after i_t 0 will be recombined.\n");
        options->n_recomb_cuts++;
        if (options->n_recomb_cuts>=n_recomb_cuts_max){
          printf("Too many recombination cuts, dropping recombination_all_new_cells.\n");
          options->n_recomb_cuts--;
        }
      }

    //One number, not necessarily whole.
    }else if(strcmp(name,"max_split_over_minor")==0 || strcmp(name,"max_split_over_minor_t0")==0 ||
             strcmp(name,"max_dist_over_waist")==0 || strcmp(name,"max_dist_over_waist_t0")==0 ||
             strcmp(name,"background_reject_factor")==0 ||
             strcmp(name,"tracking_comparison")==0){
      if(n_values!=1 || !read_real_number(values[0],&double_tmp)){
        snprintf(message,sizeof(message),"%s takes one number.",name);
        parameter_error(param_file,line_number,message,&parameter_errors);
      }else if(strcmp(name,"max_split_over_minor")==0){
        options->max_split_d_over_minor=double_tmp;
      }else if(strcmp(name,"max_split_over_minor_t0")==0){
        options->max_split_d_over_minor_t0=double_tmp;
      }else if(strcmp(name,"max_dist_over_waist")==0){
        options->max_d_over_s_cut=double_tmp;
      }else if(strcmp(name,"max_dist_over_waist_t0")==0){
        options->max_d_over_s_cut_t0=double_tmp;
      }else if(strcmp(name,"background_reject_factor")==0){
        parameters->background_reject_factor=double_tmp;
      }else{ //tracking_comparison
        parameters->I_over_U_for_match=double_tmp;
      }

    //One whole decimal number.
    }else if(strcmp(name,"max_pixels_per_cell")==0 || strcmp(name,"min_pixels_per_cell")==0 ||
             strcmp(name,"append_output")==0 ||
             (strncmp(name,"nucleus_radius_",15)==0 && name[15]>='1' && name[15]<='6' &&
              name[16]=='\0')){
      if(n_values!=1 || !read_whole_number(values[0],&itmp)){
        snprintf(message,sizeof(message),"%s takes one whole number.",name);
        parameter_error(param_file,line_number,message,&parameter_errors);
      }else if(strcmp(name,"max_pixels_per_cell")==0){
        parameters->max_pixels_per_cell=itmp;
      }else if(strcmp(name,"min_pixels_per_cell")==0){
        parameters->min_pixels_per_cell=itmp;
      }else if(strcmp(name,"append_output")==0){
        if(itmp<0){ //Until 1.5.0, stopped later with exit code 0 (B27)
          parameter_error(param_file,line_number,"append_output must be 0 or more.",
                          &parameter_errors);
        }
        parameters->overall_id_offset=itmp;
      }else{ //nucleus_radius_1 to nucleus_radius_6
        parameters->nucleus_radii[name[15]-'1']=itmp;
      }

    //A flag and a cut.
    }else if(strcmp(name,"recombination_fl_per_a_nucleus")==0 ||
             strcmp(name,"recombination_is_a_cell_fl_per_a")==0){
      if(n_values!=2 || !read_whole_number(values[0],&itmp) ||
         !read_real_number(values[1],&double_tmp)){
        snprintf(message,sizeof(message),
                 "%s takes the flag of a channel and a cut.",name);
        parameter_error(param_file,line_number,message,&parameter_errors);
      }else{
        tmp=(float)double_tmp;
        options->recombination_cuts_type[options->n_recomb_cuts]=
          (strcmp(name,"recombination_fl_per_a_nucleus")==0) ? 0 : 1;
        options->recombination_cuts[options->n_recomb_cuts]=tmp;
        options->recombination_cuts_flag[options->n_recomb_cuts]=itmp;
        if(options->recombination_cuts_type[options->n_recomb_cuts]==0){
          printf("Will try to recombine cells with nucleus fluorescence\n");
          printf("intensity below %e for fl images with flag=%i.\n",
                 options->recombination_cuts[options->n_recomb_cuts],
                 options->recombination_cuts_flag[options->n_recomb_cuts]);
        }else{
          printf("For recomb only, considering cells with total FL\n");
          printf("intensity above ");
          printf("%e for fluorescence images with flag=%i.\n",
                 options->recombination_cuts[options->n_recomb_cuts],
                 options->recombination_cuts_flag[options->n_recomb_cuts]);
        }
        options->n_recomb_cuts++;
        if (options->n_recomb_cuts>=n_recomb_cuts_max){
          printf("Too many recombination cuts, dropping %s.\n",name);
          options->n_recomb_cuts--;
        }
      }

    //One word from a list.
    }else if(strcmp(name,"image_type")==0){
      if(n_values!=1 || !is_one_of(values[0],image_types)){
        snprintf(message,sizeof(message),"image_type takes brightfield, "
                 "confocal_transmission, metamorph_deconvolution or hexagonal_grid.");
        parameter_error(param_file,line_number,message,&parameter_errors);
      }else{
        strcpy(options->str_image_type,values[0]);
      }
    }else if(strcmp(name,"bf_fl_mapping")==0){
      if(n_values!=1 || !is_one_of(values[0],mappings)){
        parameter_error(param_file,line_number,"bf_fl_mapping takes list or time.",
                        &parameter_errors);
      }else if(strcmp(values[0],"list")==0){
        options->bf_fl_mapping=bf_fl_mapping_list;
      }else{
        options->bf_fl_mapping=bf_fl_mapping_time;
      }
    }else if(strcmp(name,"third_image")==0){
      if(n_values!=1 || !is_one_of(values[0],third_images)){
        parameter_error(param_file,line_number,
                        "third_image takes nuclear_label or vacuole_label.",
                        &parameter_errors);
      }else{
        strcpy(options->str_third_img_label,values[0]);
      }
    }else if(strcmp(name,"fret")==0){
      if(n_values!=1 || !is_one_of(values[0],fret_words)){
        parameter_error(param_file,line_number,"fret takes bf_top_only, bf_bottom_only, "
                        "bf_bottom_and_top, nuclear_top or nuclear_bottom.",
                        &parameter_errors);
      }else{
        options->fret_image=1; //To indicate that we have a fret split image
        if(strcmp(values[0],"bf_top_only")==0){
          parameters->image_type=fret_bf_top_only;
        }else if(strcmp(values[0],"bf_bottom_only")==0){
          parameters->image_type=fret_bf_bottom_only;
        }else if(strcmp(values[0],"bf_bottom_and_top")==0){
          parameters->image_type=fret_bf_bottom_and_top;
        }else if(strcmp(values[0],"nuclear_top")==0){
          options->nuclear_fret_lower=1;
        }else{ //nuclear_bottom
          options->nuclear_fret_lower=0;
        }
      }
    }else{
      snprintf(message,sizeof(message),"unknown parameter %s.",name);
      parameter_error(param_file,line_number,message,&parameter_errors);
    }
  } //End of while loop over parameters.txt
  fclose(fp);
  if(parameter_errors>0){
    printf("%i error(s) in %s: Cell-ID stops. The parameters are described in "
           "docs/user/parameters.md.\n",parameter_errors,param_file);
    return CELLID_ERR_PARAMETERS;  // Exit code 2 for an invalid parameters file.
  }
  return CELLID_OK;
}
