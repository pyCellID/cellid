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

// rcel22 imports
#include <unistd.h>
#include <getopt.h>
#include <libgen.h>           // for basename()

// original imports
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <errno.h>
#include <ctype.h>
#include "output/output.h"
#include "io/io.h"
#include "core/state.h"
#include "segmentation/segmentation.h"
#include "tracking/tracking.h"
#include "measurements/measurements.h"
#include "geometry/geometry.h"
#include "core/parameters.h"
#include "corrections/corrections.h"
#include "fret/fret.h"

//V1.2a TEST

int seconds_per_day=86400;
#define max_files 1000  //Images per list (B07, checked since 1.5.1)
//Longest name in a list or in -o: what fits in max_strlen with its final '\0'
//(B15, checked since 1.5.1). The names Cell-ID builds from them add at most
//17 characters ("_all_masks.tsv.gz"), so those buffers have max_strlen+20.
#define max_name_length (max_strlen-1)


//new_phase tells if we have a new file to search for cells.  It's
//external since if there's not a new file, we don't need to try to
//match the cells again to their location in the list of known cells,
//when we calculate new fluorescence values.  We declare it here since
//it's extern since segment.c uses it to decide whether to do the match
//against the known cells or just to use the previous values.
//Since 1.6.0 it is passed to update_list_of_found_cells() instead, and static.
static int new_phase=0;

//What measurements measures in the cells of the current image. Static, not a
//local variable of main(): it is about 30 MB (measurements/measurements.h).
static struct cell_fluorescence cell_fl;
//What geometry measures in the cells of the current image (about 14 MB,
//geometry/geometry.h).
static struct cell_shape shape;
//The cells found in the current image: contours and counts (about 20 MB,
//segmentation/segmentation.h).
static struct found_cells cells;
//The background of each time point (measurements/measurements.h).
static struct time_background background;
//The cells followed over time (tracking/tracking.h).
static struct cell_history tracked;

/**
 * @brief Reads a list of images: names separated by spaces or new lines.
 *
 * The list must be a text file (B06: a TIFF image given by mistake is an
 * error), with at most max_files names (B07), each of at most
 * max_name_length characters (B15). Every error is printed.
 *
 * @param list_name the name of the list.
 * @param option    the option that names it, for the messages ("-b", "-D"...).
 * @param files     where the names are stored (max_files places).
 * @param n         the number of names stored.
 * @return 0 if the list is valid; 8 if it is not (errors printed); 7 if it
 *         cannot be opened (nothing printed: each caller says what follows).
 * @ingroup core
 */
static int read_image_list(const char *list_name, const char *option,
                           char **files, int *n){
  FILE *fp;
  char name[max_strlen+1]; //Room to tell a name one character too long
  unsigned char magic[4];
  int count=0;
  int errors=0;
  int c;

  fp=fopen(list_name,"r");
  if(fp==NULL){
    return 7;
  }
  if((fread(magic,1,4,fp)==4)&&
     (((magic[0]=='I')&&(magic[1]=='I')&&(magic[2]==42)&&(magic[3]==0))||
      ((magic[0]=='M')&&(magic[1]=='M')&&(magic[2]==0)&&(magic[3]==42)))){
    printf("Error in %s: it is a TIFF image, but %s expects a list of images "
           "(a text file with one name per line).\n",list_name,option);
    errors++;
  }else{
    rewind(fp);
    while(fscanf(fp,"%500s",name)==1){ //One more than max_name_length
      count++;
      if(strlen(name)>max_name_length){
        printf("Error in %s: image %i has a name longer than %i characters.\n",
               list_name,count,max_name_length);
        errors++;
        c=fgetc(fp); //Skip the rest of a name longer than the buffer
        while((c!=EOF)&&(!isspace(c))){
          c=fgetc(fp);
        }
      }else if(count<=max_files){
        files[count-1]=(char *)malloc(max_strlen*sizeof(char));
        strcpy(files[count-1],name);
      }
    }
    if(count>max_files){
      printf("Error in %s: %i images; Cell-ID accepts at most %i per list.\n",
             list_name,count,max_files);
      errors++;
    }
  }
  fclose(fp);
  if(errors>0){
    printf("%i error(s) in %s: Cell-ID stops.\n",errors,list_name);
  }
  *n=(count<max_files) ? count : max_files;
  return (errors>0) ? 8 : 0;
}

// rcell2 getopt declarations
extern char *optarg;
extern int optind, opterr, optopt;

/**
 * @brief The images of a run: the names in each list given on the command
 *        line, how many there are, and what main() learns about them.
 *
 * Until 1.6.0 these were local variables of main().
 */
struct image_lists {
  char *phase_files[max_files];  /**< -b: bright-field images */
  char *fluor_files[max_files];  /**< -f: fluorescence images (and bright fields, with treat_brightfield_as_fluorescence) */
  char *third_files[max_files];  /**< -g: third images */
  char *dark_files[max_files];   //For subtracting fixed background (-D)
  char *flat_files[max_files];   //For flattening image (-F)
  int n_phase;
  int n_fluor;
  int n_third;
  int n_dark;
  int n_flat;
  int flag_bf[max_files];        /**< 1: this fluorescence image is a bright field */
  int n_bf_as_fl;                //V1.4.2 Bright fields added as fluorescence images
  float exposure[max_files];     /**< Exposure time of each dark image */
};

/**
 * @brief When each image of the lists was taken: its day and its time of day,
 *        and the earliest day of each list, to count seconds from it. Pairing
 *        by list, all of them are 0.
 *
 * The bright fields (ph_), the fluorescence images (fl_), the third images
 * (third_) and the flats (flat_). Until 1.6.0 these were local variables of
 * main().
 */
struct acquisition_times {
  int ph_d[max_files],ph_t[max_files],ph_dmin;
  int fl_d[max_files],fl_t[max_files],fl_dmin;
  int third_d[max_files],third_t[max_files],third_dmin;
  int flat_d[max_files],flat_t[max_files],flat_dmin;
};

/**
 * @brief The corrections in use in the loop over images: the dark image
 *        (-D), the exposure time used to choose it, and which flat (-F) was
 *        loaded last.
 *
 * Until 1.6.0 these were local variables of main().
 */
struct corrections {
  float *dark;
  float t_exposure;   /**< The exposure time of the image to correct, to choose its dark image */
  int flat_cur;       /**< The position in the -F list of the flat loaded last; -1 before */
};

/**
 * @brief The fluorescence image of this turn of the loop over images: its
 *        pixels, when it was taken and its size.
 *
 * Until 1.6.0 these were local variables of main().
 */
struct current_fluorescence {
  float *fl;
  int d_cur,t_cur;          /**< The day and time of day it was taken */
  int xmax_new,ymax_new;    /**< Its size, to check it against the first image */
};

/**
 * @brief The bright field in use in the loop over images: its pixels, which
 *        one of the list it is, the cells found in it and what the next steps
 *        need from that search.
 *
 * Until 1.6.0 these were local variables of main().
 */
struct current_bright_field {
  float *bf;
  int j_cur;                       /**< Its position in the -b list */
  int first;                       /**< 1 once cells were searched in a bright field */
  int *bf_fl_labels;               /**< The cells drawn on the output images */
  int *fret_label_array;           /**< The halves of a FRET split image */
  double max_d_over_s_cut,max_split_d_over_minor; //Start as read, change during the run
  int recalculate_internal;        //1: internal_structure() must search again; it sets 0
  int i_last_find_cell_call;       /**< The fluorescence image of the last search */
  int n_found_cells;
  struct point **found_boundary_points;
  struct point **found_interior_points;
};

/**
 * @brief The third image in use in the loop over images (-g): its pixels,
 *        which one of the list it is, and the labels drawn from it.
 *
 * Until 1.6.0 these were local variables of main().
 */
struct current_third {
  float *third_image;
  int third_cur;          /**< Its position in the -g list; -999 before the first */
  int *third_labels;      /**< Labels set by internal_structure() (nucleus, vacuole) */
  int output_third_image; /**< 1: write the third image with the cells drawn */
};

/**
 * @brief What the command line says: the files and the switches of a run.
 *
 * Filled by parse_command_line(); the parameters file is read after it,
 * because -p names it. Until 1.6.0 these were local variables of main().
 */
struct command_line {
  char *param_file;      /**< -p (default parameters.txt) */
  char *bright_list_file; /**< -b */
  char *fluor_list_file; /**< -f */
  char *third_list_file; /**< -g */
  char *output_basename; /**< -o */
  char *dark_list_file;  /**< -D (default dark.txt) */
  char *flat_list_file;  /**< -F (default flat.txt) */
  int label_cells;     // mask_mod: label cells in BF.out optionally, default disabled (-l)
  int fill_interior;   // mask_mod: fill cells in BF.out. overrides label_cells. default disabled (-i)
  int mask_output;     // mask_mod: cellID-adjusted mask output option in BF.out TIFF, default disabled (-m)
  int out_mask;        // mask_mod: optionally output interior/boundary coords to TSV, default disabled (-t)
  int interior_offset; // mask_mod: offset interior and boundary pixel intensities (-w)
  int time_of_t0_flag; /**< -z (default disabled) */
  int help_flag;       /**< -h, -?, --help or no arguments */
};

/**
 * @brief Reads the command line: getopt() first, then -p, --param and the
 *        help options once more by hand, as before 1.6.0.
 *
 * An unknown option or one without its value is printed and skipped. Until
 * 1.6.0 this was part of main().
 *
 * @param argc The number of words.
 * @param argv The words; argv[0] is the program.
 * @param cl   Where the files and switches are stored.
 * @return 0; 3 if -p or --param has no file name after it.
 * @ingroup core
 */
static int parse_command_line(int argc, char *argv[], struct command_line *cl){
  int i;
  int opt;
  char *equal_sign = NULL;
  *cl=(struct command_line){.param_file="parameters.txt",.dark_list_file="dark.txt",
                            .flat_list_file="flat.txt"}; //The rest: NULL or 0

  // rcell2 chunk: getopts option parser
  opterr = 0;  // https://stackoverflow.com/a/24331449/11524079
  optind = 1;  // https://stackoverflow.com/a/25937743/11524079

  while((opt = getopt(argc, argv, "p:b:f:g:o:D:F:limtwzh")) != -1) {
    printf("Parsing getopt options\n");
    switch(opt) {
    case 'p':
       printf(" -p parameters: ");
       printf("%s\n", optarg);
      cl->param_file=optarg;
      break;

    case 'b':
       printf(" -b brightfield: ");
       printf("%s\n", optarg);
      cl->bright_list_file=optarg;
      break;

    case 'f':
       printf(" -f fluorescence: ");
       printf("%s\n", optarg);
      cl->fluor_list_file=optarg;
      break;
      
    case 'g':
      printf(" -g third image (nucleus or vacuole): ");
      printf("%s\n", optarg);
      cl->third_list_file=optarg;
      break;
      
    case 'o':
       printf(" -o output_prefix: ");
       printf("%s\n", optarg);
      cl->output_basename=optarg;
      break;

    case 'D':
      printf(" -D dark file list: ");
      printf("%s\n", optarg);
      cl->dark_list_file=optarg;
      break;
      
    case 'F':
      printf(" -F flat file list: ");
      printf("%s\n", optarg);
      cl->flat_list_file=optarg;
      break;
      
    case 'l':
       printf(" -l Label cells in BF.\n");
       if(cl->fill_interior==0) cl->label_cells=1;
      break;

    case 'i':
       printf(" -i Fill interior pixels in BF.out\n");
       cl->fill_interior=1;
       cl->label_cells=0;
      break;

    case 'm':
       printf(" -m Replace BF.out with segmentation masks only, removing image data.\n");
       cl->mask_output=1;
      break;

    case 't':
       printf(" -t Output cell boundary and interior coords to TSV file.\n");
       cl->out_mask=1; // enable
      break;

    case 'w':
       printf(" -w Offset boundary and interior mask intensities.\n");
       cl->interior_offset = 1; // enable
      break;

    case 'z':
      printf(" -z Time of t0 flag enabled.\n");
      cl->time_of_t0_flag = 1;
      break;

    case 'h':
        printf(" -h Help flag enabled.\n");
        cl->help_flag = 1;
      break;

    case ':':
       printf(" - option needs a value\n");
      break;

    case '?':
       printf(" - unknown option: ");
       printf("%c\n", optopt);
      break;
    }
  }

  // mask_mod: Check and set mask_output type
  if((cl->fill_interior==1||cl->label_cells==1)&&cl->mask_output==0) cl->mask_output=2;

  // Get all of the non-option arguments and print them
  //https://azrael.digipen.edu/~mmead/www/Courses/CS180/getopt.html
  if (optind < argc) {
    printf(" - Non-option args: ");
    while (optind < argc){
      printf("%s ", argv[optind++]);
    }
    printf("\n");
  }

  //Checking for parameters file option in command line manually
  if(argc==1) cl->help_flag = 1;  //No arguments: the loop below does not run (B42)
  for(i=1;i<argc;i++){
    if(strstr(argv[i],"-?")!=NULL||strstr(argv[i],"--help")!=NULL||argc==1){
      cl->help_flag = 1;
      break;
    }
    if(strcmp(argv[i],"-p")==0 || strcmp(argv[i],"--param")==0 || strncmp(argv[i],"--param=",8)==0){  //--param=name too (B43)
      equal_sign=strstr(argv[i],"=");
      if(equal_sign==NULL){
        if(i+1<argc && argv[i+1][0]!='-'){
          cl->param_file=argv[i+1];
        }else{
          printf("Filename required after -p or --param option");
          return 3;  // Exit code for bad parameters argument.
        }
      } else {
        cl->param_file=++equal_sign;
      }
    }
  }
  return 0;
}

/**
 * @brief Prints the help of the command line (-h, -?, --help).
 *
 * Until 1.6.0 this was part of main().
 *
 * @ingroup core
 */
static void print_help(void){
  printf("\n\n");
  printf("CellID help:\n");
  printf("  -- Usage: cell -b BF/list/file.txt -f FL/list/file.txt -p parameters/list/file.txt -o output/path/prefix/Position4/out [-D dark/list/file.txt] [-F flat/list/file.txt] [-l] [-i] [-m] [-t] [-w] [-h] \n");
  printf("  -- For detailed usage, visit: https://github.com/darksideoftheshmoo/cellid-linux/tree/mask_mod\n");
  printf("  -- Parameters: \n");
  printf("     -p <path> Path to a text file containing a list of segmentation parameters.\n");
  printf("     -b <path> Path to a text file containing a list of paths to 'BF' images used for segmentation.\n");
  printf("     -f <path> Path to a text file containing a list of paths to 'FL' images used for quantification.\n");
  printf("     -o <path> Output path prefix; the relative or absolute path where output files will be saved, including the file prefix (tipically 'out').\n");
  printf("     -g <path> Path to a text file containing a list of paths to 'third' images used for estimating the position of the nucleus or vacuole.\n");
  printf("     -D <path> Path to a list of 'dark' images used for background correction, one name per line (optional, correction skipped by default).\n");
  printf("     -F <path> Path to a list of 'flat' images used for flattening correction, one name per line (optional, correction skipped by default).\n");
  printf("     -l        Set cell boundary pixel intensities proportional to each cellID, following the relationship 'cellID = 65535 - boundary_intensity - 1'. Also adds cellID numbers to the cells, with maximum pixel intensity (65535). (optional, off by default).\n");
  printf("     -i        Set cell boundary and interior pixel intensities proportional to each cellID (optional, disabled by default). This overrides cell labeling with '-l'.\n");
  printf("     -m        Replace contents of the BF.out TIFF files with segmentation masks only, removing image data (optional, disabled by default).\n");
  printf("     -t        Output cell boundary and interior coords to a compressed TSV file (optional, disabled by default).\n");
  printf("     -w        Offset boundary and interior pixel intensities by a calculated 'interior_offset' threshold. cellID will relate to interior pixel intensities with the relationship 'cellID = 65535 - boundary_intensity - interior_offset - 1'. The offset defaults to 5000, but may have a larger value for images or time series with more than 2500 cells.\n");
  printf("     -z        Write the absolute time of the first image to a text file (optional, disabled by default).\n");
  printf("     -h        Show the help message.\n");
  printf("\n\n");
}

/**
 * @brief Settles the configuration of the run from what parameters.txt and
 *        the command line said, and prints it: the image type, the side of a
 *        FRET image, the third image, the alignment and the id offset.
 *
 * Until 1.6.0 this was part of main().
 *
 * @param parameters The parameters: image_type, third_image_type and
 *                   overall_id_offset are settled here.
 * @param options    The run options: nuclear_fret_lower and
 *                   align_individual_cells are settled here.
 * @param cl         The command line (whether there is a -g list).
 * @param append     "a" when the output is appended (append_output).
 * @param do_append  1 when the output is appended.
 * @ingroup core
 */
static void settle_configuration(struct parameters *parameters,struct run_options *options,const struct command_line *cl,char *append,int *do_append){
  //V1.4.5
  printf("Using nucleus radii %i %i %i %i %i %i px.\n",parameters->nucleus_radii[0],parameters->nucleus_radii[1]
              ,parameters->nucleus_radii[2],parameters->nucleus_radii[3],parameters->nucleus_radii[4],parameters->nucleus_radii[5]);


  //Printing the final fret and image type parameters
  if (options->fret_image==1){
     printf("Searching a split FRET image.\n");
    if(parameters->image_type==fret_bf_top_only){
      printf("Cells on top part of BF image only.\n");
    }else if(parameters->image_type==fret_bf_bottom_only){
        printf("Cells on bottom part of BF image only.\n");
      }else if(parameters->image_type==fret_bf_bottom_and_top){
        printf("Cells on bottom and top part of BF image.\n");
      }
    //If nuclear_fret_lower wasn't set, set to defaults
    //third_image_type is settled further down in this function, so here it
    //is always no_third_image and the default is always the top (Q09).
    if (options->nuclear_fret_lower==(-1)){
      if (parameters->third_image_type==no_third_image){
          options->nuclear_fret_lower=1; //Upper part if no third image
      }else{
          options->nuclear_fret_lower=0; //Lower part if third image
      }
    }
    if (options->nuclear_fret_lower==1){
      printf("Using top part of nuclear-image for nucleus.\n");
    }else{
      printf("Using bottom part of nuclear-image for nucleus.\n");
    }

  } else {
    //image_type is either a fret type, or one of the following
    if (strstr(options->str_image_type,"bright")!=NULL){
        parameters->image_type=bright_field;                                         // "#define bright_field 0" at core/parameters.h
        printf("Searching brightfield image for cells.\n");
      }else if(strstr(options->str_image_type,"decon")!=NULL){
        parameters->image_type=metamorph_deconvolution;
        printf("Searching metamorph_deconvolution image for cells.\n");
      }else if(strstr(options->str_image_type,"hex")!=NULL){
        parameters->image_type=hexagonal_grid;
        printf("Searching hexagonal_grid image type for cells.\n");
      //}else if(strstr(str_image_type,"membrane_tagged_fl")!=NULL){
      //  image_type=membrane_tagged_fl;
      //  printf("Searching a membrane tagged fluor image for cells.\n");
      }else if(strstr(options->str_image_type,"confocal")!=NULL){
        parameters->image_type=confocal_transmission;
        printf("Searching a confocal transmission image for cells.\n");
      }
  }


  //Printing final values
  printf("\nConfiguration for this run:\n");
  if(options->align_fl==1){
    printf("    Will align all FL files to first FL file.\n");
  }else if (options->align_fl==2){
    //Every FL file is aligned to the bright field of its time point, not
    //only the first one (P15, docs/behavior.md).
    printf("    Will align first FL files to brightfield.\n");
  }


  if(options->treat_brightfield_as_fluorescence==1){
      printf("    Adding BF image as additional fluorescence image.\n");
  }

  //Cheking for third image type, note that the same string has been read in
  //parametes.txt
  if((strstr(options->str_third_img_label,"nuclear")!=NULL)){
      parameters->third_image_type=nuclear_label;
      printf("    Third image will be used to label nucleus.\n");
    }else if(strstr(options->str_third_img_label,"vacuole")!=NULL){
      parameters->third_image_type=vacuole_label;
      printf("    Third image will be used to correct for vacuole.\n");
    }else{
      if(cl->third_list_file!=NULL){
      printf("    Unknown third image type, ignoring third images.");
    }
      parameters->third_image_type=no_third_image;
    }

  //printing values
  if(options->align_individual_cells_boundary==1){
    options->align_individual_cells=1;
      printf("    Will wiggle each cell around to re-align with BF using boundary.\n");
    }else if(options->align_individual_cells==1){
    printf("    Will wiggle each cell around to re-align with BF.\n");
  }


  if (parameters->overall_id_offset>=0){

      strcpy(append,"a");
      *do_append=1;
      printf("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
      printf("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
      printf("!!!!              !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
      printf("!!!!    WARNING   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
      printf("!!!!              !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
      printf("!!!!                                       !!!!!!\n");
      printf("!!!! We're going to OVERWRITE output data. !!!!!!\n");
      printf("!!!!                                       !!!!!!\n");
      printf("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
      printf("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
      printf("All cells will be given ID offset %i.\n",
        parameters->overall_id_offset);

  }else{ //-1: no append_output line (a negative offset is an error, B27)
    parameters->overall_id_offset=0;
  }
}

/**
 * @brief Adds the bright-field images to the fluorescence list, to measure
 *        them as one more channel (treat_brightfield_as_fluorescence_also).
 *
 * Pairing by list, each bright field is inserted after its last use; pairing
 * by time, it is added once at the end and sorted by time later. Until 1.6.0
 * this was part of main().
 *
 * @param options The run options (how images are paired).
 * @param lists   The image lists, changed here.
 * @return 0; 8 if the lists would have more than max_files images (B07).
 * @ingroup core
 */
static int add_bright_fields_as_fluorescence(const struct run_options *options,struct image_lists *lists){
  int i,j;
  int phase_exists; //mask_mod

  //if mapping list we have to duplicate the phase file list
  if(options->bf_fl_mapping==bf_fl_mapping_list){
    /*
    mask_mod: commented this section, as it incorrectly copied phase files.
    See comment below

    //adding first bf as fl
    phase_files[n_phase]=(char *)malloc(max_strlen*sizeof(char));
    strcpy(phase_files[n_phase],phase_files[0]);
    fluor_files[n_fluor]=(char *)malloc(max_strlen*sizeof(char));
    strcpy(fluor_files[n_fluor],phase_files[0]);

    n_bf_as_fl=1;

    //adding new bf as fl
    for(i=1;i<n_phase;i++){
        for(j=0;j<i;j++){
            if(strstr(phase_files[i],phase_files[j])==NULL){//new bf
              phase_files[n_phase+n_bf_as_fl]=(char *)malloc(max_strlen*sizeof(char));
              strcpy(phase_files[n_phase+n_bf_as_fl],phase_files[i]);
              fluor_files[n_fluor+n_bf_as_fl]=(char *)malloc(max_strlen*sizeof(char));
              strcpy(fluor_files[n_fluor+n_bf_as_fl],phase_files[i]);
              n_bf_as_fl++;
            }
        }
    }
    n_phase+=n_bf_as_fl;
    n_fluor+=n_bf_as_fl;
    */

    // mask_mod: this corrects the addition of 'phase' images to the 'fluor'
    // list. It first gets a list of unique phase (BF) images, and then
    // inserts them as the last FL channel in fluor_files, and at the
    // corresponding position in phase_files.

    // Get unique phase image names from phase_files
    char *phase_unique[lists->n_phase];
    lists->n_bf_as_fl=0;
    // Loop over all phase images in phase_files
    for(i=0;i<lists->n_phase;i++){
      phase_exists=0;
      for(j=0;j<lists->n_bf_as_fl;j++){
        // Check if phase image already exists in phase_unique
        if(strstr(lists->phase_files[i],phase_unique[j])!=NULL) phase_exists=1;
      }
      // If it does not, add it to phase_unique
      if(phase_exists==0){
        phase_unique[lists->n_bf_as_fl]=(char *)malloc(max_strlen*sizeof(char));
        strcpy(phase_unique[lists->n_bf_as_fl],lists->phase_files[i]);
        lists->n_bf_as_fl++;
      }
    }

    // Add unique phase images into phase_files and fluor_files as last fluor
    // channel
    int insert_pos;
    // Loop over unique phase images in phase_unique
    for(i=0;i<lists->n_bf_as_fl;i++){
      // Find last occurence of phase image in phase_files
      insert_pos=-1;
      for(j=0;j<lists->n_phase;j++) if(strstr(phase_unique[i],lists->phase_files[j])!=NULL) insert_pos=j+1;

      // This should always be true, but just in case...
      if((insert_pos>-1)&&(lists->n_phase>=max_files)){
        printf("Error: with treat_brightfield_as_fluorescence_also the lists "
               "have more than %i images; Cell-ID accepts at most %i.\n",
               max_files,max_files);
        return 8;  // Exit code for a list beyond Cell-ID's limits (B07).
      }
      if(insert_pos>-1){
        // Allocate space at end of phase_files and fluor_files
        lists->phase_files[lists->n_phase]=(char *)malloc(max_strlen*sizeof(char));
        lists->fluor_files[lists->n_phase]=(char *)malloc(max_strlen*sizeof(char));
        // Move all files behind insert_pos one index forward
        for(j=lists->n_phase;j>insert_pos;j--){
          lists->phase_files[j]=lists->phase_files[j-1];
          lists->fluor_files[j]=lists->fluor_files[j-1];
        }
        // Insert phase image at insert_pos in phase_files and fluor_files
        lists->phase_files[insert_pos]=phase_unique[i];
        lists->fluor_files[insert_pos]=phase_unique[i];
        lists->flag_bf[insert_pos]=1; //mark that is a brightfield
        lists->n_phase++;
        lists->n_fluor++;
      }
    }

  }else{
    /*
    mask_mod: replaced by next for loop. See comment below.
    //Copy brightfield image names into fluor list
    for(i=0;i<n_phase;i++){
      fluor_files[n_fluor]=(char *)malloc(max_strlen*sizeof(char));
      strcpy(fluor_files[n_fluor],phase_files[i]);
      flag_bf[n_fluor]=1; //mark that is a brightfield
      n_fluor++;
    }
    */

    //mask_mod: this is an attempt to fix BF_as_FL when bf_fl_mapping==bf_fl_mapping_time.
    // However, the image sorting by acquisition time doesn't seem to work
    // correctly, so although this fixes the addition of 'phase' images
    // to the 'fluor' list, there are more errors downstream.
    //Copy brightfield image names into fluor list
    for(i=0;i<lists->n_phase;i++){
      phase_exists=0;
      for(j=0;j<lists->n_fluor;j++){
        if(strstr(lists->phase_files[i],lists->fluor_files[j])!=NULL) phase_exists=1;
      }
      if((phase_exists==0)&&(lists->n_fluor>=max_files)){
        printf("Error: with treat_brightfield_as_fluorescence_also the "
               "fluorescence list has more than %i images; Cell-ID accepts "
               "at most %i.\n",max_files,max_files);
        return 8;  // Exit code for a list beyond Cell-ID's limits (B07).
      }
      if(phase_exists==0){
        lists->fluor_files[lists->n_fluor]=(char *)malloc(max_strlen*sizeof(char));
        strcpy(lists->fluor_files[lists->n_fluor],lists->phase_files[i]);
        lists->flag_bf[lists->n_fluor]=1; //mark that is a brightfield
        lists->n_fluor++;
      }
    }
  }
  return 0;
}

/**
 * @brief Reads the image lists of the command line (-b, -f, -g, -D, -F),
 *        adds the bright fields as fluorescence images if asked, and checks
 *        that there is one third image per fluorescence image.
 *
 * The lists -D and -F are optional: if missing, there are no corrections.
 * The exposure time of each dark image is read here. Until 1.6.0 this was
 * part of main().
 *
 * @param cl      The command line (the names of the lists).
 * @param options The run options.
 * @param lists   Where the lists are stored.
 * @return 0; 3 if -g and -f differ in length; 7 if -b, -f or -g cannot be
 *         opened; 8 if a list is not valid (B06, B07, B15).
 * @ingroup core
 */
static int read_image_lists(const struct command_line *cl,const struct run_options *options,struct image_lists *lists){
  int i;
  int list_status; //What read_image_list() returned

  for(i=0;i<max_files;i++){
    lists->flag_bf[i]=0; //for case of treat_bright_field_as_fluorescnece,
                  //this will mark which files were the brighr field files
  }
  lists->n_bf_as_fl=0; //V1.4.2

  //Read in the names of the phase and fluorescence files.
  printf("\nRead in the names of the phase and fluorescence files.\n");

  //loading brightfield file names into array phase_files
  list_status=read_image_list(cl->bright_list_file,"-b",lists->phase_files,&lists->n_phase);
  if(list_status==7){
    printf("Couldnt open file %s.\n",cl->bright_list_file);
    return 7;  // Exit code for problems opening a file.
  }
  if(list_status==8){
    return 8;  // Exit code for a list that is not valid (B06, B07, B15).
  }

  //loading fluorescence file names into array fluor_files
  list_status=read_image_list(cl->fluor_list_file,"-f",lists->fluor_files,&lists->n_fluor);
  if(list_status==7){
    printf("Couldnt open file %s.\n",cl->fluor_list_file);
    return 7;  // Exit code for problems opening a file.
  }
  if(list_status==8){
    return 8;  // Exit code for a list that is not valid (B06, B07, B15).
  }

  lists->n_third=0;
  if (cl->third_list_file!=NULL){//if there is a third image
    list_status=read_image_list(cl->third_list_file,"-g",lists->third_files,&lists->n_third);
    if(list_status==7){
      printf("Couldnt open file %s.\n",cl->third_list_file);
      return 7;  // Exit code for problems opening a file.
    }
    if(list_status==8){
      return 8;  // Exit code for a list that is not valid (B06, B07, B15).
    }
  }

  if (options->treat_brightfield_as_fluorescence==1){
    list_status=add_bright_fields_as_fluorescence(options,lists);
    if(list_status!=0){
      return list_status;
    }
  }

  //One third image per fluorescence image, counting the bright fields
  //measured as fluorescence (B19, checked since 1.5.1).
  if ((cl->third_list_file!=NULL)&&(lists->n_third!=lists->n_fluor)){
    printf("The number of elements in %s (%i) and %s (%i) must be equal:\n",
           cl->third_list_file,lists->n_third,cl->fluor_list_file,lists->n_fluor);
    printf("one third image per fluorescence image");
    if (options->treat_brightfield_as_fluorescence==1){
      printf(", counting the bright fields measured as fluorescence");
    }
    printf(".\n");
    return 3;  // Exit code for lists of different lengths.
  }

  //dark files
  list_status=read_image_list(cl->dark_list_file,"-D",lists->dark_files,&lists->n_dark);
  if(list_status==7){
    printf("%s not found. No dark-field corrections.\n", cl->dark_list_file);
    lists->n_dark=0;
  }else if(list_status==8){
    return 8;  // Exit code for a list that is not valid (B06, B07, B15).
  }else{
    for(i=0;i<lists->n_dark;i++){
      //Get exposure time of each. (Note that we're going to end up
      //reading these in every time, instead of saving them in memory. We
      //only do the correction once and we don't want to have them sitting
      //around in memory probably.)
      lists->exposure[i]=get_exposure(lists->dark_files[i]);
      printf("Found %s with exposure time: %f\n", lists->dark_files[i], lists->exposure[i]);
    }
  }

  //Files to flatten image
  list_status=read_image_list(cl->flat_list_file,"-F",lists->flat_files,&lists->n_flat);
  if(list_status==7){
    printf("%s not found. No flattening-image corrections.\n",cl->flat_list_file);
    lists->n_flat=0;
  }else if(list_status==8){
    return 8;  // Exit code for a list that is not valid (B06, B07, B15).
  }
  return 0;
}

/**
 * @brief Sorts the fluorescence images by acquisition time; images taken at
 *        the same time, by the first letter of their names. Their days, times
 *        and bright-field marks move with them.
 *
 * Until 1.6.0 this was part of main().
 *
 * @param lists The image lists: the fluorescence list is reordered.
 * @param times The acquisition times: those of the fluorescence images move.
 * @ingroup core
 */
static void sort_fluorescence_by_time(struct image_lists *lists,struct acquisition_times *times){
  int i,j,k;
  int d_cur,t_cur;
  char line[max_strlen+20]; //A name, while two are swapped
  //We're going to read in the data in the order of the
  //fluorescence files, and we match other images based on their
  //closeness in time to the fluorescence images. Here, we sort
  //the FL images by time (so even if the user sends them in a different
  //order, they'll always be run time-sorted)--(ie, if you don't want
  //this, comment out the sort here).
  for (i=0;i<(lists->n_fluor-1);i++){
    for(j=i;j<lists->n_fluor;j++){
      if ((((times->fl_d[i]-times->fl_dmin)*seconds_per_day)+(times->fl_t[i]))>
           (((times->fl_d[j]-times->fl_dmin)*seconds_per_day)+(times->fl_t[j]))){
        //Swap them
          d_cur=times->fl_d[i];
          t_cur=times->fl_t[i];
          strcpy(line,lists->fluor_files[i]);
          times->fl_d[i]=times->fl_d[j];
          times->fl_t[i]=times->fl_t[j];
          strcpy(lists->fluor_files[i],lists->fluor_files[j]);
          times->fl_d[j]=d_cur;
          times->fl_t[j]=t_cur;
          strcpy(lists->fluor_files[j],line);
          k=lists->flag_bf[i];
          lists->flag_bf[i]=lists->flag_bf[j];
          lists->flag_bf[j]=k;
      }else if ((((times->fl_d[i]-times->fl_dmin)*seconds_per_day)+(times->fl_t[i]))==
                  (((times->fl_d[j]-times->fl_dmin)*seconds_per_day)+(times->fl_t[j]))){
          //This is the case that the times are _equal_. This
          //could happen if the user has, say, symbolic links to
          //the same file to create holder-spaces at time points where
          //certain colors weren't obtained--to simplify the offline
          //data structure, etc. For this case, consider the first
          //letter of the name to sort by
          if ((*lists->fluor_files[i])>(*lists->fluor_files[j])){ //swap
            d_cur=times->fl_d[i];
            t_cur=times->fl_t[i];
            strcpy(line,lists->fluor_files[i]);
            times->fl_d[i]=times->fl_d[j];
            times->fl_t[i]=times->fl_t[j];
            strcpy(lists->fluor_files[i],lists->fluor_files[j]);
            times->fl_d[j]=d_cur;
            times->fl_t[j]=t_cur;
            strcpy(lists->fluor_files[j],line);
            k=lists->flag_bf[i];
             lists->flag_bf[i]=lists->flag_bf[j];
            lists->flag_bf[j]=k;
          }//end swap if
      }//end equal time if
    }//end j for
  }//end i for
}

/**
 * @brief Reads when each image was taken (pairing by time) or sets every time
 *        to 0 (pairing by list), and sorts the fluorescence images by time.
 *
 * Pairing by time, an image without acquisition time gets a line in the log
 * and the time 0, except a flat, which stops the run (C06). Pairing by list,
 * the bright-field and fluorescence lists must have the same length. Until
 * 1.6.0 this was part of main().
 *
 * @param cl      The command line (the names of the lists, for messages).
 * @param options The run options (how images are paired).
 * @param lists   The image lists: the fluorescence list may be reordered.
 * @param times   Where the times are stored.
 * @return 0; 3 if -b and -f differ in length when pairing by list; 5 if a
 *         flat has no acquisition time.
 * @ingroup core
 */
static int read_acquisition_times(const struct command_line *cl,const struct run_options *options,struct image_lists *lists,struct acquisition_times *times){
  int i;
  int dtmp,t;
  float xstage,ystage;

  //V1.2b I
  if (options->bf_fl_mapping==bf_fl_mapping_time){ //Mapping by time
    //Loop over all the files and calculate dates and times of each
    //(have to pull this out of metamorph's special tag in the tiff file)
    //V1.2a TODO modify, beware of ph_t, ph_dmin, ph_d arrays for future use
    times->ph_dmin=(int)(0x1ffffff);
    for(i=0;i<lists->n_phase;i++){
      if(get_date_and_time(lists->phase_files[i],&dtmp,&t,&xstage,&ystage)==0){
        printf("Couldn't get date and time for %s.\n",lists->phase_files[i]);
        dtmp=0.0;
        t=0.0;
        xstage=-99999.0;
        ystage=-99999.0;
      }
      t=t/1000; //Convert to seconds
      times->ph_t[i]=t;
      if (dtmp<times->ph_dmin){
        times->ph_dmin=dtmp;
      }
      times->ph_d[i]=dtmp;
      printf("Stage position: %e  %e\n",xstage,ystage);fflush(stdout);
    }

   //V1.2a TODO modify, beware of the fl_d, fl_dmin, fl_t arrays
    times->fl_dmin=(int)(0x1ffffff);
    for(i=0;i<lists->n_fluor;i++){
      if(get_date_and_time(lists->fluor_files[i],&dtmp,&t,&xstage,&ystage)==0){
        printf("Couldn't get date and time for %s.\n",lists->fluor_files[i]);
        dtmp=0.0;
        t=0.0;
        xstage=-99999.0;
        ystage=-99999.0;
      }
      t=t/1000; //Convert to seconds
      if (dtmp<times->fl_dmin){
        times->fl_dmin=dtmp;
      }
      times->fl_d[i]=dtmp;
      times->fl_t[i]=t;
    }

    //V1.2a TODO modify, beware of the third_t, dmin, d arrays
    times->third_dmin=(int)(0x1ffffff);
    for(i=0;i<lists->n_third;i++){
      if(get_date_and_time(lists->third_files[i],&dtmp,&t,&xstage,&ystage)==0){
        printf("Couldn't get date and time for %s.\n",lists->third_files[i]);
        dtmp=0.0;
        t=0.0;
        xstage=-99999.0;
        ystage=-99999.0;
      }
      t=t/1000;//Convert to seconds
      times->third_t[i]=t;
      if (dtmp<times->third_dmin){
        times->third_dmin=dtmp;
      }
      times->third_d[i]=dtmp;
      printf("Thirdtime %i: %i  %i\n",i,times->third_t[i],times->third_d[i]);
    }

    times->flat_dmin=(int)(0x1ffffff);
    for(i=0;i<lists->n_flat;i++){
      if(get_date_and_time(lists->flat_files[i],&dtmp,&t,&xstage,&ystage)==0){
        printf("Couldn't get date and time for %s.\n",lists->flat_files[i]);
        return 5;  // Exit code for problems getting time info from image.
      }else{
        t=t/1000; //Convert to seconds
        times->flat_t[i]=t;
        if (dtmp<times->flat_dmin){
            times->flat_dmin=dtmp;
        }
        times->flat_d[i]=dtmp;
      }
    }

    sort_fluorescence_by_time(lists,times);
  }else if (options->bf_fl_mapping==bf_fl_mapping_list){ //V1.2a Mapping by list order

    if (lists->n_phase!=lists->n_fluor){
      printf("The number of elements in %s (%i) and %s (%i) \n",cl->bright_list_file,lists->n_phase,cl->fluor_list_file,lists->n_fluor);
      printf("must be equal. Make sure not lo leave any blank spaces at the end of the files");
      return 3;  // Exit code for bad parameters.
    }

    //Assining null time values
    times->ph_dmin=0.0;
    times->fl_dmin=0.0;
    for(i=0;i<lists->n_phase;i++){
      times->ph_d[i]=0.0;
      times->ph_t[i]=0.0;
      times->fl_d[i]=0.0;
      times->fl_t[i]=0.0;
    }

    times->third_dmin=0.0;
    for(i=0;i<lists->n_third;i++){
      times->third_t[i]=0.0;
      times->third_d[i]=0.0;
    }

    times->flat_dmin=0.0;
    for(i=0;i<lists->n_flat;i++){
      times->flat_t[i]=0.0;
      times->flat_d[i]=0.0;
    }
  }
  return 0;
}

/**
 * @brief Gives each fluorescence image the number of its channel (its flag):
 *        images whose names start with the same three letters share it.
 *
 * Only the name of the file counts, not its folder (V1.4a). The flags are
 * printed when there is more than one. Until 1.6.0 this was part of main().
 *
 * @param lists The image lists (the fluorescence images).
 * @param flag  Where the flag of each fluorescence image is stored.
 * @ingroup core
 */
static void assign_channel_flags(const struct image_lists *lists,int *flag){
  int i,j;
  char c0,c1,c2;  // for flag/channel identification from file names
  //V1.4a
  char *file_basename = NULL; // rcell2: used to be gchar, unsure if this is ok
                                                            // for getting correct channel identification from filenames with paths

  void free(void *ptr); // rcell2: declaration for replacing g_free
  // https://developer.gnome.org/glib/stable/glib-Memory-Allocation.html#g-free
  // https://github.com/GNOME/glib/blob/master/glib/gmem.c
  // https://developer.gnome.org/glib/stable/glib-Basic-Types.html#gpointer
  // https://stackoverflow.com/a/20297598/11524079

  //Do a comparison of names to see if we should give the different
  //fluorescence files different flags.
  //Assume a three-letter prefix on the names identifies what the flag
  //value should be.
  flag[0]=0;
  for(i=1;i<lists->n_fluor;i++){
    //V1.4a file names can have paths
    file_basename= basename(lists->fluor_files[i]);
    c0=(file_basename)[0];
    c1=(file_basename)[1];
    c2=(file_basename)[2];
    // free(file_basename);  // rcell2: g_free replacement, not necessary
                             // https://stackoverflow.com/a/20297598/11524079
    flag[i]=flag[i-1]+1;     //Default to new flag

    //Look for a match among previous files
    // rcell2: we cant disable this for multi-z images, since time courses would be affected.
    // rcell2: the only choice is to increase the comparison up to the first N characters.
    for(j=0;j<i;j++){
            file_basename= basename(lists->fluor_files[j]);
        if (
         (((file_basename)[0])==c0)&&
         (((file_basename)[1])==c1)&&
         (((file_basename)[2])==c2)
         ){
           flag[i]=flag[j]; //Found a match
           break;
      }
        // free(file_basename);  // rcell2: g_free replacement, not necessary
                                 // https://stackoverflow.com/a/20297598/11524079
        }
  }
  //Print out message if we have different flags set.
  j=0;
  for(i=0;i<lists->n_fluor;i++){
    if (flag[i]!=0){
      j=1;
      break;
    }
  }
  if (j!=0){
    for(i=0;i<lists->n_fluor;i++){
      printf("File %s is given flag number %i\n",
         lists->fluor_files[i],flag[i]);
    }
  }
}

/**
 * @brief Appends the acquisition time of the first fluorescence image to
 *        time_of_t0.txt (-z), in seconds since midnight of its day, to
 *        correct later for the different t0 of each position.
 *
 * If the file cannot be opened, prints a line and goes on. Until 1.6.0 this
 * was part of main().
 *
 * @param times The acquisition times.
 * @ingroup core
 */
static void write_time_of_t0(const struct acquisition_times *times){
  FILE *fp;
  int dt;
  if( (fp=fopen("time_of_t0.txt","a")) == NULL ){
    printf("Couldnt open file time_of_t0.txt.\n");
  }else{
    dt=((times->fl_d[0]-times->fl_dmin)*seconds_per_day)+(times->fl_t[0]);
    fprintf(fp,"%i\n",dt);
    fclose(fp);
  }
}

/**
 * @brief Writes the image of the cells after recombination, next to its
 *        bright-field image: images/BF.tif gives images/COMBINE_BF.tif.out.tif.
 *
 * If it cannot be written, prints a line and goes on. Until 1.6.0 this code
 * was in main() twice, and only one copy had the fix of B29 (B45).
 *
 * @param bf_file      The name of the bright-field image, with its folder.
 * @param bf           Its pixels.
 * @param xmax         Its width.
 * @param ymax         Its height.
 * @param bf_fl_labels The labels drawn on it.
 * @param mask_output  -m: how the cells are drawn.
 * @ingroup core
 */
static void write_combined_image(char *bf_file,float *bf,int xmax,int ymax,int *bf_fl_labels,int mask_output){
  char line[max_strlen+20]; //Also a name with a prefix or suffix (B15)
  char *s2,*s3;

  //Write out the files, next to the bright-field image:
  //images/BF.tif gives images/COMBINE_BF.tif.out.tif (B29, fixed in 1.5.1).
  s2=strrchr(bf_file,'/');
  s3=strrchr(bf_file,'\\');
  if(s3!=NULL && (s2==NULL || s3>s2)) s2=s3;
  s2=(s2==NULL) ? bf_file : s2+1; //the file name, without its folder
  strncpy(line,bf_file,(size_t)(s2-bf_file));
  line[s2-bf_file]='\0';
  strcat(line,"COMBINE_");
  strcat(line,s2);
  strcat(line,".out.tif");
  //strcat(line,".out_cfp.tif");
  printf("Writing found cells and data to output file %s.\n",line);
  if(output_data_to_tif_file(line,
                             bf,
                             xmax,
                             ymax,
                             bf_fl_labels,
                             0,
                             8,
                             0,
                             mask_output)==0){
    printf("Couldn't output data to tif file %s.\n",line);
  }
}

/**
 * @brief Writes the table that says which bright-field image was used for each
 *        fluorescence image: -o and "_bf_fl_mapping" (V1.2a).
 *
 * One row per fluorescence image: its name, its channel (flag), its t.frame,
 * the bright field and whether it was itself a bright field. Until 1.6.0 this
 * was part of main().
 *
 * @param output_basename -o.
 * @param lists           The image lists.
 * @param flag            The channel of each fluorescence image.
 * @param time_index      The t.frame of each fluorescence image.
 * @param bf_index        The bright field used for each fluorescence image.
 * @return 0; 7 if the file cannot be opened.
 * @ingroup core
 */
static int write_bf_fl_mapping(const char *output_basename,const struct image_lists *lists,const int *flag,const int *time_index,const int *bf_index){
  int i;
  FILE *bf_fl_file=NULL;
  char bf_fl_file_name[max_strlen+20]; //-o and "_bf_fl_mapping"

  strcpy(bf_fl_file_name, output_basename);
  strcat(bf_fl_file_name, "_bf_fl_mapping");

  if((bf_fl_file=fopen(bf_fl_file_name,"w"))==NULL){
    printf("Couldn't open file %s\n",bf_fl_file_name);
    fflush(stdout);
    return 7;  // Exit code for problems opening a file.
  }

  fprintf(bf_fl_file,"fluor\tflag\tt.frame\tbright\tbf.as.fl\n");
  for(i=0;i<lists->n_fluor;i++){
    fprintf(bf_fl_file,"%s\t%i\t%i\t%s\t%i\n",lists->fluor_files[i],flag[i],
                          time_index[i],lists->phase_files[bf_index[i]],lists->flag_bf[i]);
  }

  if (bf_fl_file!=NULL)fclose(bf_fl_file);
  return 0;
}

/**
 * @brief Aligns the fluorescence image (align_fl) and, if asked, each cell to
 *        it (align_individual_cells), and makes it the current fluorescence
 *        image of images.
 *
 * Until 1.6.0 this was part of the loop over images in main().
 *
 * @param options The run options.
 * @param images  The images: fl becomes the current fluorescence image.
 * @param map     The overlap map.
 * @param cells   The found cells: their contours move with alignment.
 * @param fl      The fluorescence image, aligned in place.
 * @param xmax    Its width.
 * @param ymax    Its height.
 * @param i       Its position in the fluorescence list.
 * @ingroup core
 */
static void align_to_fluorescence(const struct run_options *options,struct images *images,struct overlap_map *map,struct found_cells *cells,float *fl,int xmax,int ymax,int i){
  //Check if we want to align to BF image (or also to previous
  //fl image) to correct for bad repositioning.
  if ((options->align_fl==1)||(options->align_fl==2)){ //Re-align fl to first fl image
    align_image(fl,xmax,ymax,1); //First call will automatically
    //save fl for later alignments if hasn't been called yet
    if ((i==0)&&(options->align_fl==2)){ //Only compare first image to BF
        //align_image(fl,xmax,ymax,0);
        //printf("Only comparing first FL image to BF.\n");
    }

  }
  load_global_arrays(images,map,1,fl,NULL,xmax,ymax); // Make sure to add new fl[] array to global variables in segment.c
                                           // se pasa fl a v1, y despues fl=v1; o sea que fl = fl ?? no entiendo

  //Each cell may have wiggled a bit. If the correction option was
  //passed in parameters.txt then re-align individual cells with
  //the current fluorescence image.
  // mask_mod: This bit aligns/offsets points in many arrays such as boundary[i], for each "n_found"
  if (options->align_individual_cells==1){
    if (options->align_individual_cells_boundary==1){
      align_found_cells_to_fl(images,map,cells,2); //2 to use boundary
    }else{
      align_found_cells_to_fl(images,map,cells,0);
    }
  }
}

/**
 * @brief Searches the nucleus or the vacuole of each cell: in the third image
 *        or in a half of a FRET image, or else in the fluorescence image.
 *
 * Until 1.6.0 this was part of the loop over images in main().
 *
 * @param parameters           The parameters.
 * @param options              The run options.
 * @param images               The images: the third labels become d.
 * @param map                  The overlap map.
 * @param cell_fl              Where the measurements are stored.
 * @param shape                The shape of each cell.
 * @param cells                The found cells.
 * @param third                The third image in use (its labels).
 * @param recalculate_internal 1: search again; internal_structure() sets 0.
 * @param xmax                 The width of the images.
 * @param ymax                 Their height.
 * @ingroup core
 */
static void find_internal_structure(const struct parameters *parameters,const struct run_options *options,struct images *images,struct overlap_map *map,struct cell_fluorescence *cell_fl,const struct cell_shape *shape,const struct found_cells *cells,struct current_third *third,int *recalculate_internal,int xmax,int ymax){
  //Check for nucleus or vacuole, etc, using third image.
  if ((parameters->third_image_type!=no_third_image)||(options->fret_image==1)){

    //Conditions to find internal structure, etc
    if (third->third_labels==NULL){
        third->third_labels=(int *)malloc(xmax*ymax*sizeof(int));
        memset(third->third_labels,0,(xmax*ymax*sizeof(int)));
    }

    //The third_labels[] may be used in calculate_fluorescence...
    //to determine which pixels to ignore.
    load_global_arrays(images,map,3,NULL,third->third_labels,xmax,ymax);  // con type==3, bf_fl_labels se _asocia_ con el array "d"
    memset(third->third_labels,0,(xmax*ymax*sizeof(int)));

    //If there is no third image, then we use the top part of the fret
    //fl image. Whether to use third_image or not is decided by existence
    //of third image in internal_structure().
    //In other words, if you take out the third image for a FRET image
    //it defaults to using the upper part of the image for the nucleus.
    if (parameters->third_image_type==no_third_image){
        *recalculate_internal=1; //Always re-do if not using a third image
    }
    if(options->nuclear_fret_lower==0){
        internal_structure(parameters,images,cell_fl,shape,cells,recalculate_internal,0,1); //Use lower part for fret image
    }else{
        internal_structure(parameters,images,cell_fl,shape,cells,recalculate_internal,1,1); //Use upper part for fret image
    }
  }else{
    //do internal_structure() always using FL image

    *recalculate_internal=1; //Re-do search for centers
    if (options->force_nucleus_in_center==1){
        internal_structure(parameters,images,cell_fl,shape,cells,recalculate_internal,0,0);
    }else{
        internal_structure(parameters,images,cell_fl,shape,cells,recalculate_internal,0,1);
    }

  }
}

/**
 * @brief Writes an image with the cells drawn on it, next to it: NAME.out.tif
 *        and, with output_individual_cells, an image of each cell in cells/.
 *
 * If NAME.out.tif cannot be written, prints a line and goes on. Until 1.6.0
 * this code was in the loop over images in main() three times: for the
 * fluorescence image, the third image and the bright field.
 *
 * @param tracked                 The history of the cells (their numbers).
 * @param i                       The position of the fluorescence image.
 * @param name                    The name of the image, with its folder.
 * @param pixels                  Its pixels.
 * @param labels                  The labels drawn on it.
 * @param type                    0: bright field; 1: fluorescence; 2: third image.
 * @param xmax                    The width of the images.
 * @param ymax                    Their height.
 * @param output_individual_cells 1: also an image of each cell.
 * @param mask_output             -m: how the cells are drawn.
 * @ingroup core
 */
static void write_output_images(const struct cell_history *tracked,int i,char *name,float *pixels,int *labels,int type,int xmax,int ymax,int output_individual_cells,int mask_output){
  char line[max_strlen+20]; //Also a name with a prefix or suffix (B15)

  if (output_individual_cells==1){
      strcpy(line,"cells/");
      strcat(line,name);
      if(output_individual_cells_to_file(tracked,i,line,pixels,xmax,ymax,0,8,0,mask_output)==0){
        printf("Couldn't output individual to tif file %s.\n",line);
      }
  }

  strcpy(line,name);
  strcat(line,".out.tif");
  printf("Writing found cells and data to output file %s.\n",line);

  if(output_data_to_tif_file(line,
                             pixels,
                             xmax,
                             ymax,
                             labels,
                             type,
                             8,
                             0,
                             mask_output)==0){
      printf("Couldn't output data to tif file %s.\n",line);
    }
}

/**
 * @brief Loads the fluorescence image i, after subtracting the dark image
 *        of the same exposure time (-D), and checks its size against the
 *        images already loaded.
 *
 * Until 1.6.0 this was part of the loop over images in main().
 *
 * @param i           Its position in the fluorescence list.
 * @param options     The run options (how images are paired).
 * @param lists       The image lists.
 * @param times       The acquisition times.
 * @param fluor       Where the image, its time and its size are stored.
 * @param corrections The dark image chosen, and the exposure time.
 * @param xmax        The width of the images; set by the first one loaded.
 * @param ymax        Their height.
 * @return 0; 4 if it cannot be opened; 6 if its size is not the one of the
 *         images already loaded.
 * @ingroup core
 */
static int load_fluorescence(int i,const struct run_options *options,const struct image_lists *lists,const struct acquisition_times *times,struct current_fluorescence *fluor,struct corrections *corrections,int *xmax,int *ymax){
  int j;
  unsigned short year;
  unsigned char month,day;
  int hours,minutes,seconds;

  //Load dark image to subtract for this exposure time
  free(fluor->fl);
  free(corrections->dark);
  corrections->dark=NULL;
  // Use dark correction on this FL image 
  // only if there is a dark image 
  // with the same exposure time
  // rcell2 TO-DO: this should simply obey the dark file list.
  corrections->t_exposure=get_exposure(lists->fluor_files[i]);
  printf("Current fluor file exposure time: %f\n", corrections->t_exposure);
  for(j=0;j<lists->n_dark;j++){
    //if (fabs(t_exposure-exposure[j])<0.001){
    printf("Checking dark file %s with exposure time: %f\n", basename(lists->dark_files[j]), lists->exposure[j]);
    if (corrections->t_exposure==lists->exposure[j]){
      printf("Correcting with dark image %s\n",lists->dark_files[j]); fflush(stdout);
      corrections->dark=get_data_from_tif_file(lists->dark_files[j],0,NULL,&fluor->xmax_new,&fluor->ymax_new);
      break;
    } else {
      printf("Skipping dark correction with file %s. Exposure times were not equal.\n",lists->dark_files[j]);
    }
  }

  if((fluor->fl=get_data_from_tif_file(lists->fluor_files[i],0,corrections->dark,
                            &fluor->xmax_new,&fluor->ymax_new))==NULL){
    printf("Couldn't open tif file %s.\n",lists->fluor_files[i]);
    return 4;  // Exit code for problems opening an image file.
  }
  if (((*xmax>0)&&(*xmax!=fluor->xmax_new))||((*ymax>0)&&(*ymax!=fluor->ymax_new))){
    printf("New file has different dimensions that others\n");
    printf("that were already loaded. (%i,%i) is not (%i,%i)\n",
           *xmax,*ymax,fluor->xmax_new,fluor->ymax_new);
    free(fluor->fl);
    return 6;  // Exit code for problems with an image's dimensions.
  }
  if ((fluor->xmax_new<=0)||(fluor->ymax_new<=0)){
    printf("Couldn't get data from tif file %s\n",lists->fluor_files[i]);
    free(fluor->fl);
    return 4;  // Exit code for problems opening an image file.
  }
  *xmax=fluor->xmax_new; //xmax<0 means haven't done yet, so just redefine
  *ymax=fluor->ymax_new;//here even though usually the same

  if (options->bf_fl_mapping==bf_fl_mapping_time){
    JulianToYMD(times->fl_d[i],&year,&month,&day);
    Int_To_Hours_Minutes_Seconds(times->fl_t[i],&hours,&minutes,&seconds);
    printf("The time stamp of this file is: ");
    date_stamp(year,month,day);
    printf(" at ");
    time_stamp(hours,minutes,seconds);
    printf(".\n");
  }

  fluor->d_cur=times->fl_d[i]; //Date and time of the current fluorescence file
  fluor->t_cur=times->fl_t[i];
  return 0;
}

/**
 * @brief Flattens the fluorescence image i with the flat of its channel
 *        (-F): the one whose name starts with the same three letters and was
 *        taken closest in time. Its correction is calculated once, written to
 *        FLAT.corrections.tif in the current folder, and read from there in
 *        later runs.
 *
 * Until 1.6.0 this was part of the loop over images in main().
 *
 * @param i           The position of the fluorescence image.
 * @param cl          The command line (-m, to write the correction).
 * @param lists       The image lists.
 * @param times       The acquisition times.
 * @param fluor       The fluorescence image, flattened in place.
 * @param corrections The dark image, and which flat is loaded.
 * @param xmax        The width of the images.
 * @param ymax        Their height.
 * @return 0; 4 if the flat cannot be opened; 6 if its size is not the one
 *         of the images. Until 1.6.0 the image was left without correction,
 *         and the next image of its channel crashed (B46).
 * @ingroup core
 */
static int apply_flat(int i,const struct command_line *cl,const struct image_lists *lists,const struct acquisition_times *times,struct current_fluorescence *fluor,struct corrections *corrections,int xmax,int ymax){
  static float *flat_cors=NULL; //The correction of the flat loaded; until 1.6.0 a global of cell.c
  int j,j_min;
  int dt,dt_min;
  char *s,*s2,*s3,*s4;
  char c0,c1,c2;
  float *ftmp;
  char line[max_strlen+20]; //A name with a suffix

  //Load a "should-be-flat" image to use to flatten out this image.
  //Choose the image which has the same three-letter prefix as
  //the current image and is also closest in time.
  j_min=-1;
  dt_min=-1;
  
  //rcell2: the following was bugged.
  // c0=(fluor_files[i])[0];
  // c1=(fluor_files[i])[1];
  // c2=(fluor_files[i])[2];
  
  //rcell2: replaced the bug by this:
  s3=lists->fluor_files[i];
  s4=s3;
  while ((*s3)!='\0'){
    if((*s3)=='/'){
      s4=(s3+1);
    }
    s3++;
  }
  //rcell2: s4 now points to first location after last "/" in name (copied from below).
  //rcell2: save the first three charachters of the basename.
  c0=s4[0];
  c1=s4[1];
  c2=s4[2];
  
  for(j=0;j<lists->n_flat;j++){
    //Only consider images with the current three-character prefix.
    //But don't assume that these images are necessarily the same
    //directory, so go to the end of the directory information in the
    //name.
    // printf("Checking if flat file '%s' can be used for the current image\n", flat_files[j]);
    
    s=lists->flat_files[j];
    s2=s;
    while ((*s)!='\0'){
        if((*s)=='/'){
          s2=(s+1);
        }
        s++;
    }
    //s2 now points to first location after last "/" in name.
    
    //Make sure name is more than three letters.
    if ((*s2)=='\0') continue;
    if ((*(s2+1))=='\0') continue;
    if ((*(s2+2))=='\0') continue;
    if ((c0==s2[0])&&(c1==s2[1])&&(c2==s2[2])){
        // printf("Found a flattening image with matching channel prefix.\n");
        dt=abs((fluor->d_cur-times->flat_d[j])*seconds_per_day+(fluor->t_cur-times->flat_t[j]));
        //Note we converted time to seconds from milliseconds above
        if ((dt_min<0)||(dt<dt_min)){
          dt_min=dt;
          j_min=j;
        }
    }
  }
  if (j_min<0){
    printf("No suitable flattening correction files found, not doing any flattening correction.\n");
  }else{
    printf("Correcting with should-be-flat image %s\n", lists->flat_files[j_min]);
    //Calculate new corrections
    if (corrections->flat_cur!=j_min){ //We haven't done this correction yet (note: flat_cur is initialized as "-1").
        corrections->flat_cur=j_min;
        
        //Remove directory information
        s=lists->flat_files[corrections->flat_cur]; 
        s2=s;
        while ((*s)!='\0'){
          if((*s)=='/'){
            s2=(s+1);
          }
          s++;
        }
        //s2 now points to first location after last "/" in name.
        
        //See if correction was already written to disk
        strcpy(line,s2);
        strcat(line,".corrections.tif");
        free(flat_cors);
        if((flat_cors=get_data_from_tif_file(line,0,NULL,
                                  &fluor->xmax_new,&fluor->ymax_new))==NULL){
          //File isn't there, so calculate correction
          ftmp=get_data_from_tif_file(lists->flat_files[corrections->flat_cur],0,corrections->dark,
                    &fluor->xmax_new,&fluor->ymax_new);
          if (ftmp==NULL){
          printf("Couldnt open corrections file: %s\n",lists->flat_files[corrections->flat_cur]);
            return 4;  // Exit code for problems opening an image file (B46).
          }
          if ((fluor->xmax_new!=xmax)||(fluor->ymax_new!=ymax)){
            printf("Cant do corrections with this size image: (%i x %i)\n",
                 fluor->xmax_new,fluor->ymax_new);
            free(ftmp);
            return 6;  // Exit code for problems with an image's dimensions (B46).
          }
        flat_cors=flatten_image(ftmp,xmax,ymax,return_correction_array,
                                                              x_and_y, nonlinear);
          free(ftmp);
          //Write out correction file in current-directory.
          //use "line" as defined just above
          printf("Writing corrections to output file %s.\n",line);
          //Scale corrections by 20000.0 for writing out
          for(j=0;j<(xmax*ymax);j++)(flat_cors[j])*=(20000.0);
          if(output_data_to_tif_file(line,
                                     flat_cors,
                                     xmax,
                                     ymax,
                                     NULL,  // do not write cell labels for "flat_cors"
                                     0,
                                     16,
                                     0,
                                     cl->mask_output)==0){
            printf("Couldn't output data to tif file %s.\n",line);
          }
        }
        //If we just wrote out corrections, then we just scaled them
        //by 20000 and similarly if we just read them in then they were
        //already scaled by 20000.0.  Unscale them here.
        for(j=0;j<(xmax*ymax);j++)(flat_cors[j])/=20000.0;
    }
    //Apply correction
    for(j=0;j<(xmax*ymax);j++){
        fluor->fl[j]*=(flat_cors[j]);
    }

  }
  return 0;
}

/**
 * @brief Loads the third image (-g) for the fluorescence image of this turn,
 *        after subtracting the dark image of its exposure time, and checks
 *        its size. With vacuole_label, it also subtracts the fluorescence
 *        image from it.
 *
 * The image closest in time is calculated, but the next one of the list is
 * taken (C104). Until 1.6.0 this was part of the loop over images in main().
 *
 * @param parameters           The parameters (the type of third image).
 * @param lists                The image lists.
 * @param times                The acquisition times.
 * @param fluor                The fluorescence image of this turn.
 * @param third                The third image in use, changed here.
 * @param corrections          The dark image chosen, and the exposure time.
 * @param recalculate_internal Set to 1 when a new third image is loaded.
 * @param images               The images: the third image becomes c.
 * @param map                  The overlap map.
 * @param xmax                 The width of the images.
 * @param ymax                 Their height.
 * @return 0; 4 if it cannot be opened; 6 if its size is not the one of the
 *         images.
 * @ingroup core
 */
static int load_third_image(const struct parameters *parameters,const struct image_lists *lists,const struct acquisition_times *times,struct current_fluorescence *fluor,struct current_third *third,struct corrections *corrections,int *recalculate_internal,struct images *images,struct overlap_map *map,int xmax,int ymax){
  int j,j_min;
  int dt,dt_min;
  int nloop,iloop;
  float tmp,tmp1,tmp2;

  //Find third-image from third-image list which is closest in time to
  //the fluorescence image. (If there's a third image (ie, n_third!=0)
  if (lists->n_third>0){
    j_min=-1;
    dt_min=(int)(0x1ffffff);
    for(j=0;j<lists->n_third;j++){
        dt=abs((fluor->d_cur-times->third_d[j])*seconds_per_day+(fluor->t_cur-times->third_t[j]));
        //Note we converted time to seconds from milliseconds above
        if(dt<dt_min){
          dt_min=dt;
          j_min=j;
        }
    }
    //If we haven't loaded this file already, then load it
    //-->11/29/04-->Hack to just take next third image

    if (third->third_cur<0){
        j_min=0;
    }else{
        j_min=third->third_cur+1;
    }


    if (j_min!=third->third_cur){
        third->third_cur=j_min;
        free(third->third_image); //get_data...() routine will allocate space
        //Load dark image to subtract for this exposure time
        free(corrections->dark);
        corrections->dark=NULL;
        corrections->t_exposure=get_exposure(lists->third_files[third->third_cur]);
        for(j=0;j<lists->n_dark;j++){
          if (corrections->t_exposure==lists->exposure[j]){
            corrections->dark=get_data_from_tif_file(lists->dark_files[j],0,NULL,&fluor->xmax_new,&fluor->ymax_new);
            printf("Correcting third image with dark image %s\n",lists->dark_files[j]);
            break;
          }
        }
        if((third->third_image=get_data_from_tif_file(lists->third_files[third->third_cur],0,corrections->dark,
                                                       &fluor->xmax_new,&fluor->ymax_new))==NULL){
          printf("Couldn't open tif file %s.\n",lists->third_files[third->third_cur]);
          return 4;  // Exit code for problems opening an image file.
        }
        if ((xmax!=fluor->xmax_new)||(ymax!=fluor->ymax_new)){
          printf("Third file has different dimensions than others\n");
          printf("that were already loaded. (%i,%i) is not (%i,%i)\n",
              xmax,ymax,fluor->xmax_new,fluor->ymax_new);
          free(third->third_image);
          return 6;  // Exit code for problems with an image's dimensions.
        }
        //Subtract fluorescence image as a test--for vacuole type
        if(parameters->third_image_type==vacuole_label){
          nloop=xmax*ymax;
          tmp1=0.0;
          tmp2=0.0;
          for(iloop=0;iloop<nloop;iloop++){
            tmp1+=(third->third_image[iloop]);
            tmp2+=(fluor->fl[iloop]);
          }
          tmp1/=((float)nloop);
          tmp2/=((float)nloop);
          for(iloop=0;iloop<nloop;iloop++){
            tmp=fluor->fl[iloop]-tmp2;
            if (tmp>100.0){
              tmp=10.0;
              third->third_image[iloop]=(third->third_image[iloop]-tmp1)/tmp;
              if (third->third_image[iloop]<=0.0) third->third_image[iloop]=0.0;
            }else{
              third->third_image[iloop]=0.0;
            }
          }
        }

        *recalculate_internal=1; //Must re-calculate centers
        third->output_third_image=1; //Haven't written it out yet
        //Make sure to add new array to global variables in segment.
        load_global_arrays(images,map,2,third->third_image,NULL,xmax,ymax);
    }
  }
  return 0;
}

/**
 * @brief Chooses the bright field of the fluorescence image i: the closest in
 *        time when pairing by time, or the one at its position in the list.
 *
 * With metamorph_deconvolution the one at its position is taken even when
 * pairing by time, since the deconvolution was probably done off line. Until
 * 1.6.0 this was part of the loop over images in main().
 *
 * @param i          The position of the fluorescence image.
 * @param parameters The parameters (the image type).
 * @param options    The run options (how images are paired).
 * @param lists      The image lists.
 * @param times      The acquisition times.
 * @param fluor      The fluorescence image of this turn (its time).
 * @return The position of the bright field in the -b list.
 * @ingroup core
 */
static int choose_bright_field(int i,const struct parameters *parameters,const struct run_options *options,const struct image_lists *lists,const struct acquisition_times *times,const struct current_fluorescence *fluor){
  int j,j_min;
  int dt,dt_min;

  if(options->bf_fl_mapping==bf_fl_mapping_time){
    //Find brightfield file which is closest in time to the current
    //fluorescence image.
    j_min=-1;
    dt_min=(int)(0x1ffffff);
    if (parameters->image_type==metamorph_deconvolution){
      //asg--Assume a 1-1 correspondence between the two file sets for
      //the metamorph-deconvolution case (since the decon was probably done
      //off line).
      j_min=i;
    }else{
      for(j=0;j<lists->n_phase;j++){
           dt=abs((fluor->d_cur-times->ph_d[j])*seconds_per_day+(fluor->t_cur-times->ph_t[j]));
          //Note we converted time to seconds from milliseconds above
          if(dt<dt_min){
            dt_min=dt;
            j_min=j;
          }
      }
    }
  } else {
    //Mapping bright field and fluorescence by order.
    j_min=i;
  }
  return j_min;
}

/**
 * @brief Merges the buds into their mothers (recombination_check(), if
 *        do_recombination) and writes the merged contours next to the bright
 *        field (COMBINE_, write_combined_image()).
 *
 * Called before each new bright field, for the fluorescence images read since
 * the last search of cells, and once after the loop, for the last ones. Until
 * 1.6.0 these were two copies in main(): the same code, but for the message
 * printed before the first one and the condition that skips its image before
 * the first bright field (B45 was a difference between them).
 *
 * With a mask option (-l, -i, -m) the contours are encoded with the cellID, as
 * in BF.tif.out.tif (add_cell_mask_data()); before 1.6.0 they were drawn with
 * one value (B48).
 *
 * @param i          The fluorescence image of this turn: the image of the
 *                   cells merged is the one before (i-1).
 * @param write      1 to write the merged contours; 0 before the first
 *                   bright field, when there is nothing to write.
 * @param parameters The parameters.
 * @param options    The run options (the recombination cuts). Not const:
 *                   recombination_check() takes the cuts as int * and float *.
 * @param cl         The command line (-l, -i, -m, -w: how the cells are drawn).
 * @param lists      The image lists (the name of the bright field).
 * @param bright     The bright field in use (its pixels, labels and the
 *                   fluorescence image of its last search of cells).
 * @param images     The arrays of the images (load_global_arrays()).
 * @param map        The map of marked pixels.
 * @param cells      The cells found in the current bright field.
 * @param background The background of each time point.
 * @param tracked    The cells followed over time.
 * @param xmax       The width of the images.
 * @param ymax       The height of the images.
 * @ingroup core
 */
static void recombine_cells(int i,int write,const struct parameters *parameters,struct run_options *options,const struct command_line *cl,const struct image_lists *lists,const struct current_bright_field *bright,struct images *images,struct overlap_map *map,struct found_cells *cells,const struct time_background *background,struct cell_history *tracked,int xmax,int ymax){
  recombination_check(images,map,cells,background,tracked,bright->i_last_find_cell_call,
                      options->n_recomb_cuts,
                      options->recombination_cuts_type,
                      options->recombination_cuts_flag,
                      options->recombination_cuts);
  if (write){
    //Make output with re-combined data
    load_global_arrays(images,map,3,NULL,bright->bf_fl_labels,xmax,ymax);  // "just in case"
                                                        // con type==3, bf_fl_labels se _asocia_ con el array "d"
                                                        // bf_fl_labels is declared above as "int *bf_fl_labels=NULL;" and not used in other files

    memset(bright->bf_fl_labels,0,(xmax*ymax*sizeof(int)));     // llenar bf_fl_labels con ceros, esto quizas haga que "d" tenga ceros también

    if(cl->mask_output>0){                   // mask_mod: -l, -i or -m; contours encoded with the cellID, as in BF.out (B48)
      add_cell_mask_data(parameters,images,tracked,NULL,i-1,cl->fill_interior,cl->label_cells,cl->interior_offset);  // with -l it also draws the numbers
    }
    else{
      add_boundary_points_to_data(images,cells,NULL);   // only executed for enabled do_recombination (default disabled)
    }

    //Write out the files, next to the bright-field image (B45)
    write_combined_image(lists->phase_files[bright->j_cur],bright->bf,xmax,ymax,bright->bf_fl_labels,cl->mask_output);
  }
}

/**
 * @brief Loads the new bright field: prints its name and time stamp, reads it
 *        (without dark correction), checks its size against the images
 *        already loaded, and makes it the image to segment and, with
 *        align_fl 2, the image to align the fluorescence to.
 *
 * Until 1.6.0 this was part of the loop over images in main().
 *
 * @param options The run options (how images are paired; align_fl).
 * @param lists   The image lists.
 * @param times   The acquisition times.
 * @param bright  The bright field in use: its position j_cur, and where its
 *                pixels are stored.
 * @param fluor   Where the size of the image read is stored (xmax_new,
 *                ymax_new), as for the fluorescence images.
 * @param images  The arrays of the images (load_global_arrays()).
 * @param map     The map of marked pixels.
 * @param xmax    The width of the images.
 * @param ymax    Their height.
 * @return 0; 4 if it cannot be opened; 6 if its size is not the one of the
 *         images already loaded.
 * @ingroup core
 */
static int load_bright_field(const struct run_options *options,const struct image_lists *lists,const struct acquisition_times *times,struct current_bright_field *bright,struct current_fluorescence *fluor,struct images *images,struct overlap_map *map,int xmax,int ymax){
  unsigned short year;
  unsigned char month,day;
  int hours,minutes,seconds;

  printf("Doing new cell search.\n");
  printf("----------------------------------------------------\n");
  printf("New brightfield image: %s.\n",lists->phase_files[bright->j_cur]);
  printf("----------------------------------------------------\n");
  fflush(stdout);

  if(options->bf_fl_mapping==bf_fl_mapping_time){
    JulianToYMD(times->ph_d[bright->j_cur],&year,&month,&day);
    Int_To_Hours_Minutes_Seconds(times->ph_t[bright->j_cur],&hours,&minutes,&seconds);
    printf("The time stamp of this file is: ");fflush(stdout);
    date_stamp(year,month,day);
    printf(" at ");
    time_stamp(hours,minutes,seconds);
    printf(".\n"); fflush(stdout);
  }

  //Read in brightfield image data for ith file
  free(bright->bf);
  //Do no dark field correction for bright field image....
  if((bright->bf=get_data_from_tif_file(lists->phase_files[bright->j_cur],0,NULL,&fluor->xmax_new,&fluor->ymax_new))==NULL){
    printf("Couldn't open tif file %s.\n",lists->phase_files[bright->j_cur]);
    free(bright->bf);
    return 4;  // Exit code for problems opening an image file.
  }
  if ((xmax!=fluor->xmax_new)||(ymax!=fluor->ymax_new)){
          printf("BF file has different dimensions than others\n");
          printf("that were already loaded. (%i,%i) is not (%i,%i)\n",
              xmax,ymax,fluor->xmax_new,fluor->ymax_new);
          free(bright->bf);
          return 6;  // Exit code for problems with an image's dimensions.
  }

  //Make sure to add new array to global variables in segment.
  load_global_arrays(images,map,0,bright->bf,NULL,xmax,ymax);

  //In case of aligning to bf, load the current bf image
  if (options->align_fl==2){
    align_image(bright->bf,xmax,ymax,0); //Load bf to compare fl to
  }
  return 0;
}

/**
 * @brief Finds the cells in the new bright field: prepares the work array of
 *        labels, splits a FRET image into its two halves with the current
 *        fluorescence image, calls find_cells(), and frees the contours of
 *        earlier time points (not with -t, whose output still needs them).
 *
 * Until 1.6.0 this was part of the loop over images in main().
 *
 * @param parameters The parameters.
 * @param options    The run options (fret_image).
 * @param cl         The command line (-t).
 * @param fluor      The current fluorescence image (to split a FRET image).
 * @param bright     The bright field in use: its cuts, its arrays of labels,
 *                   and where the cells found are stored.
 * @param images     The arrays of the images (load_global_arrays()).
 * @param shape      The work arrays of find_cells().
 * @param map        The map of marked pixels.
 * @param cells      Where find_cells() stores the cells found.
 * @param tracked    The cells followed over time.
 * @param xmax       The width of the images.
 * @param ymax       Their height.
 * @return 0; 6 if image_type is hexagonal_grid and the image is not square
 *         with a side that is a power of 2 (B44); 9 if a FRET image cannot be
 *         split (find_split_regions()) or find_cells() runs out of memory.
 * @ingroup core
 */
static int segment_bright_field(const struct parameters *parameters,const struct run_options *options,const struct command_line *cl,const struct current_fluorescence *fluor,struct current_bright_field *bright,struct images *images,struct cell_shape *shape,struct overlap_map *map,struct found_cells *cells,const struct cell_history *tracked,int xmax,int ymax){
  int side;

  //The Fourier transform of hexagonal_grid needs a square image whose side is
  //a power of 2; find_cells() crashed on any other (B44).
  if (parameters->image_type==hexagonal_grid){
    for(side=xmax;(side>1)&&((side%2)==0);side=side/2);
    if ((xmax!=ymax)||(side!=1)){
      printf("image_type hexagonal_grid needs a square image whose side is a\n");
      printf("power of 2 (64, 128, 256...); these are %i x %i.\n",xmax,ymax);
      return 6;  // Exit code for problems with an image's dimensions (B44).
    }
  }

  //Search over this file to get cells and fill boundary[] and
  //interior[] in segment.c.

  //Make the labels[] array (only used as work array in find_cells).
  //printf("labels\n");fflush(stdout);
  if (bright->bf_fl_labels==NULL){
    bright->bf_fl_labels=(int *)malloc(xmax*ymax*sizeof(int));  // declarar bf_fl_labels como un array para los pixeles
  }                                                     // ver: www.geeksforgeeks.org/dynamic-memory-allocation-in-c-using-malloc-calloc-free-and-realloc
  memset(bright->bf_fl_labels,0,(xmax*ymax*sizeof(int)));       // luego lo llena de ceros (porque se inicializa con "junk")
  load_global_arrays(images,map,3,NULL,bright->bf_fl_labels,xmax,ymax);    // con type==3, bf_fl_labels se _asocia_ con el array "d"

  //Now if we have a fret image, find the split between the
  //upper and lower using the current fluorescence image.
  if (options->fret_image==1){
     free(bright->fret_label_array);
     cellid_status status=find_split_regions(fluor->fl,xmax,ymax,&bright->fret_label_array); //using FL[] array
     if (status!=CELLID_OK) return status;  // exit code 9 (M18)
     //fret_labels() calculates top and bottom regions using fl[] array.
     load_global_arrays(images,map,4,NULL,bright->fret_label_array,xmax,ymax);
  }else{
     load_global_arrays(images,map,4,NULL,NULL,xmax,ymax);//just in case to
     //force a crash if there's something weird going on.
  }

  //Make sure call load_global_arrays() first:
  cellid_status found=find_cells(parameters,images,shape,map,cells,bright->max_d_over_s_cut,bright->max_split_d_over_minor,&bright->found_boundary_points,&bright->found_interior_points,&bright->n_found_cells);
  if (found!=CELLID_OK){
    printf("Not enough memory to find the cells.\n");
    return found;  // exit code 9 (B54)
  }
  //We now have a list of interior and boundary points as well as the
  //mean x and mean y of the interior points. (These are saved in
  //global variables in find_cells().)

  //Free pixels, keeping only the latest that were recently put
  //in the cell lists (the cells just found in find_cells() haven't
  //been added to the list yet).

  if(cl->out_mask!=1){                           // mask_mod: this must be messing up the TSV output
    free_pixels_from_earlier_time_points(tracked);  // mask_mod: disabled on mask output option
  }
  return 0;
}

/**
 * @brief Writes the bright field with the cells drawn (BF.tif.out.tif): the
 *        contours and numbers, or with a mask option (-l, -i, -m) the cells
 *        encoded with their cellID (add_cell_mask_data()).
 *
 * Called once per bright field, after its first fluorescence image, so that
 * the numbers come from the updated list of cells. Until 1.6.0 this was part
 * of the loop over images in main().
 *
 * @param i          The fluorescence image of this turn (the time point of
 *                   the cells drawn).
 * @param parameters The parameters.
 * @param options    The run options (output_individual_cells).
 * @param cl         The command line (-l, -i, -m, -w: how the cells are drawn).
 * @param lists      The image lists (the name of the bright field).
 * @param bright     The bright field in use (its pixels and labels).
 * @param images     The arrays of the images (load_global_arrays()).
 * @param map        The map of marked pixels.
 * @param cells      The cells found in the current bright field.
 * @param tracked    The cells followed over time.
 * @param xmax       The width of the images.
 * @param ymax       Their height.
 * @ingroup core
 */
static void write_labeled_bright_field(int i,const struct parameters *parameters,const struct run_options *options,const struct command_line *cl,const struct image_lists *lists,const struct current_bright_field *bright,struct images *images,struct overlap_map *map,const struct found_cells *cells,const struct cell_history *tracked,int xmax,int ymax){
  load_global_arrays(images,map,3,NULL,bright->bf_fl_labels,xmax,ymax);  //just in case
                                                      // con type==3, bf_fl_labels se _asocia_ con el array "d"

  memset(bright->bf_fl_labels,0,(xmax*ymax*sizeof(int)));


  // mask_mod:
  if(cl->mask_output>0){
    add_cell_mask_data(parameters, images, tracked, NULL, i, cl->fill_interior, cl->label_cells, cl->interior_offset);
  }
  else{
    add_cell_number_to_the_data(parameters,images,tracked,i);  // its argument is "int i_t"
    add_boundary_points_to_data(images,cells,NULL);
  }

  //Write out the files
  write_output_images(tracked,i,lists->phase_files[bright->j_cur],bright->bf,bright->bf_fl_labels,0,xmax,ymax,options->output_individual_cells,cl->mask_output);
}

/**
 * @brief Cell-ID's main program: reads the options, the parameters and the
 *        image lists, pairs the images, and runs the segmentation and the
 *        measurements over every fluorescence image.
 *
 * Steps, in order:
 * 1. Options (`getopt`: -p, -b, -f, -g, -o, -D, -F, -l, -i, -m, -t, -w, -z)
 *    and parameters file, read strictly: every line must be a known name with
 *    the values it takes, or Cell-ID lists the errors and stops with exit
 *    code 2; a missing file stops it with exit code 7 (P11).
 * 2. Image lists, dark and flat lists (B06, B07, B15, C05).
 * 3. Pairing (C01): by list position with `bf_fl_mapping list`, otherwise by
 *    acquisition time (get_date_and_time(), B10, B11).
 * 4. Channel numbers (`flag`) from the first three letters of each file name
 *    (C02, B02).
 * 5. For each fluorescence image: load and correct it (dark, flat, alignment),
 *    segment the bright field when it changes (find_cells()), measure
 *    (internal_structure(), calculate_fluorescence_with_r_info(),
 *    background_level()), track (update_list_of_found_cells()) and, if asked,
 *    recombine (recombination_check()).
 * 6. Write the outputs (output_cells_single_file() or output_cells()).
 *
 * Exit codes of clean failures are listed in C06.
 *
 * @par Columns of out_all
 * Computed here: t.frame (time_index[], how many images of the channel came
 * before), time (seconds since the first fluorescence image, from
 * get_date_and_time()) and flag (step 4). Where every other column comes from:
 * docs/developer/lineage.md.
 *
 * @ingroup core
 */
int main(int argc, char *argv[]){

  //The first argument should point to a file that contains a list of
  //phase contrast files.
  //The second argument should point to a file that contains a list of
  //fluorescence files.

  //The first list should be a series of phase contrast pictures,
  //and the second list should be a series of fluorescent images of
  //the _same_ pictures.  Ie, a 1-1 correspondence, the first picture in
  //the first list corresponds to the first pictures in the second list.

  //We're going to search the phase contrast picture for the cells and
  //their boundaries and then calculate how much fluorescence is in each
  //one with the second picture.

  //We'll loop over all of them, tracking the cells through the frames.

  // Welcome message
  printf("\n\n*** Cell_ID Version 1.6.0 ***");
  printf("** 2022 redistribution. Now with awesome identified masks, and tailored to rcell2's workflow. **\n\n");

  int bf_index[max_files]; //V1.2a Index of the BF file used to find cells,
                           //for each fluorescent file

  struct image_lists lists; //The images to read (-b, -f, -g, -D, -F)
  int flag[max_files];

  int time_flag[max_files];
  int time_index[max_files];

  int list_status; //What read_image_list() returned
  int i;

  struct acquisition_times times; //When each image was taken
  int dt,j_min;

  //Images
  struct current_bright_field bright; //The bright field in use and its cells
  bright.bf=NULL;  //The same initial values as before 1.6.0; the others have none
  bright.j_cur=0;
  bright.first=0;
  bright.bf_fl_labels=NULL;
  bright.fret_label_array=NULL;
  bright.i_last_find_cell_call=0;
  bright.found_boundary_points=NULL;
  bright.found_interior_points=NULL;
  struct current_fluorescence fluor; //The fluorescence image of this turn of the loop
  fluor.fl=NULL;  //The same initial value as before 1.6.0; the others have none
  struct current_third third={NULL,-999,NULL,0}; //The third image in use (-g)
  int xmax=-999;
  int ymax=-999;


  char append[2];
  int do_append;

  struct corrections corrections; //The dark image and the flat in use
  corrections.dark=NULL;   //The same initial values as before 1.6.0; t_exposure has none
  corrections.flat_cur=-1;


  struct parameters parameters; //Set from parameters.txt, then read only (core/parameters.h)
  struct run_options options;   //Set from parameters.txt; only main() uses it (core/parameters.h)
  struct images images={0};     //Filled by load_global_arrays() (core/images.h)
  struct overlap_map map={NULL,0}; //Marked pixels for overlaps (geometry/geometry.h)




  third.third_image=NULL;                //Default in case don't have third image type
  bright.recalculate_internal=1;          //First time through always do

  lists.n_third=-1;
  strcpy(append,"w");
  do_append=0;



  //Command line parsing variables
  struct command_line cl; //What the command line says (parse_command_line())



  if(parse_command_line(argc,argv,&cl)!=0){
    return 3;  // Exit code for bad parameters argument.
  }

  //Check if there is a file with certain parameters to load: its defaults,
  //then parameters.txt (core/parameters.c)
  if(cl.help_flag==0){
    cellid_status status=read_parameters_file(cl.param_file,&parameters,&options);
    if(status!=CELLID_OK){
      return status;  // Exit code 7 (no file) or 2 (an invalid file), as before.
    }
  }
  bright.max_d_over_s_cut=options.max_d_over_s_cut;
  bright.max_split_d_over_minor=options.max_split_d_over_minor;


  // Cell-ID help message
  // Params: p:b:f:o:D:F:limtwzh
  if(cl.help_flag==1){
    print_help();
    return 0;
  }

  //Note (B28, docs/behavior.md): cells/ is created in the current folder and
  //the images are written to "cells/" + the image path, so nothing is
  //written when the lists name images with a folder.
  if(options.output_individual_cells==1){
      system("mkdir -p cells");
  }

  settle_configuration(&parameters,&options,&cl,append,&do_append);


  //Read in the files
  if ((cl.output_basename!=NULL)&&(strlen(cl.output_basename)>max_name_length)){
    printf("Error: the output name given with -o is longer than %i characters.\n",
           max_name_length);
    return 8;  // Exit code for a list or name beyond Cell-ID's limits (B15).
  }

  if ((options.n_recomb_cuts>0)&&(options.do_recombination==0)){
    printf("***** Recombination cuts were set but NOT doing the");
    printf("***** recombination check.");
  }

  printf("Using parameters:\n");
  printf("    max_dist_over_minor_axis=%le\n",bright.max_split_d_over_minor);
  printf("    max_dist_over_waist=%le\n",bright.max_d_over_s_cut);
  printf("    background_reject_factor=%le\n",parameters.background_reject_factor);
  printf("    max_pixels_per_cell=%i\n",parameters.max_pixels_per_cell);
  printf("    min_pixels_per_cell=%i\n",parameters.min_pixels_per_cell);
  printf("    I_over_U_for_match (tracking_comparison parameter)=%le\n",parameters.I_over_U_for_match);
  if (options.max_d_over_s_cut_t0>-10.0){
    printf("   For first image: max_dist_over_waist=%e\n",
       options.max_d_over_s_cut_t0);
  }
  if (options.max_split_d_over_minor_t0>-10.0){
    printf("   For first image: max_dist_over_minor_axis=%e\n",
       options.max_split_d_over_minor_t0);
  }

  printf("\nEnd checking of arguments.\n");
  //End checking of arguments

  list_status=read_image_lists(&cl,&options,&lists);
  if(list_status!=0){
    return list_status;  // Exit code 3, 7 or 8, as before.
  }

  //We're going to keep track of the ordinal number of
  //each flag. E.g., the first time flag=1 appears we'll
  //increment time_flag[1], etc.
  for(i=0;i<max_files;i++){
    time_flag[i]=0;
    time_index[i]=0;
  }

  list_status=read_acquisition_times(&cl,&options,&lists,&times);
  if(list_status!=0){
    return list_status;  // Exit code 3 or 5, as before.
  }

  assign_channel_flags(&lists,flag);

  //Write out the absolute time of the first file.  This is so later
  //we can correct for the differences in t0 from position to position.
  //To enable this function, pass "-z" flag argument to the CellID command-line call.
  if(cl.time_of_t0_flag == 1){
    write_time_of_t0(&times);
  }

  //Loop over each of the fluorescence files to calculate the
  //fluorescence.  We'll search for cells using the phase file that
  //is closest in time to the fluorescence file
  for(i=0;i<lists.n_fluor;i++){

    printf("----------------------------------------------------\n");
    printf("New Fluorescence image: %s.\n",lists.fluor_files[i]);
    printf("----------------------------------------------------\n");
    fflush(stdout);  // https://stackoverflow.com/a/9469827
    
    list_status=load_fluorescence(i,&options,&lists,&times,&fluor,&corrections,&xmax,&ymax);
    if(list_status!=0){
      return list_status;  // Exit code 4 or 6, as before.
    }

    list_status=apply_flat(i,&cl,&lists,&times,&fluor,&corrections,xmax,ymax);
    if(list_status!=0){
      return list_status;  // Exit code 4 or 6 (B46).
    }

    //Add new fl image to
    //global arrays (won't use FL until after find_cells() unless we're
    //doing a FRET image since we use the fl array to do the alignment)
    //so add it here also (also do it below in case we re-align the
    //FL image) below.
    //--->Actually, load_global_arrays() just copies the pointer, so
    //it doesn't really matter if you do it again or not....
    if(load_global_arrays(&images,&map,1,fluor.fl,NULL,xmax,ymax)!=CELLID_OK){
      printf("Not enough memory for the map of marked pixels.\n");
      return CELLID_ERR_INTERNAL;  // The first call reserves the map (exit code 9).
    }


    //The third image (-g), if there is one
    list_status=load_third_image(&parameters,&lists,&times,&fluor,&third,&corrections,&bright.recalculate_internal,&images,&map,xmax,ymax);
    if(list_status!=0){
      return list_status;  // Exit code 4 or 6, as before.
    }

    j_min=choose_bright_field(i,&parameters,&options,&lists,&times,&fluor);

    bf_index[i]=j_min; //keeping track of the bright field image use to detect
                       //the cells of the current fluorescent file.

    new_phase=0;//Whether have a new file or are using the previous
    if((bright.first==0)||(strcmp(lists.phase_files[j_min],lists.phase_files[bright.j_cur])!=0)){ //new file
      //Set the split-cell cuts differently for first image if so
      //requested
      if (bright.first==0){
        if (options.max_d_over_s_cut_t0>-10.0){
          bright.max_d_over_s_cut=options.max_d_over_s_cut_t0;
        }
        if (options.max_split_d_over_minor_t0>-10.0){
          bright.max_split_d_over_minor=options.max_split_d_over_minor_t0;
        }
      }else{
        bright.max_d_over_s_cut=options.max_d_over_s_cut;
        bright.max_split_d_over_minor=options.max_split_d_over_minor;
      }

      //If "do_recombination" is enabled (default 0, disabled)
      //try doing recombination of previously found cells
      //based on the fluorescence images that we read in since the last
      //call to find_cells(). (If this is the first call it won't do
      //anything since it loops over n_known, which starts at 0).
      if (options.do_recombination==1){
        printf("Doing recombination check.\n");
        recombine_cells(i,bright.first!=0,&parameters,&options,&cl,&lists,&bright,&images,&map,&cells,&background,&tracked,xmax,ymax);
      }

      new_phase=1;            // flag a "new brightfield image"
      bright.recalculate_internal=1; //New cells so must re-do internal calculations
      bright.j_cur=j_min;

      bright.first=1;
      bright.i_last_find_cell_call=i;//How far back to alter cell list with
      //recombination_check_cuts.  i is the loop over the fluorescence
      //images, and each i shows up in update_list_of_found_cells() below

      list_status=load_bright_field(&options,&lists,&times,&bright,&fluor,&images,&map,xmax,ymax);
      if(list_status!=0){
        return list_status;  // Exit code 4 or 6, as before.
      }

      list_status=segment_bright_field(&parameters,&options,&cl,&fluor,&bright,&images,&shape,&map,&cells,&tracked,xmax,ymax);
      if(list_status!=0){
        return list_status;  // Exit code 6 (B44) or 9, as before (M18).
      }
    }

    align_to_fluorescence(&options,&images,&map,&cells,fluor.fl,xmax,ymax,i);

    memset(bright.bf_fl_labels,0,(xmax*ymax*sizeof(int)));  // mask_mod: reset bf_fl_labels to 0

    add_boundary_points_to_data(&images,&cells,NULL); // mask_mod: this is the key call to add boundaries to FL.out images

    find_internal_structure(&parameters,&options,&images,&map,&cell_fl,&shape,&cells,&third,&bright.recalculate_internal,xmax,ymax);

    //Calculate how much fluorescence is within each cell.  (This will
    //fill an array in segment.c.)
    //Do this after internal_structure() since, for the vacuole-third-image
    //types, we use the third_labels[] array to remove pixels associated
    //with the vacuole.
    //Note that the third_labels[] arrays gets sent to calculate_flu...
    //through the load_global_arrays() subroutine.

    calculate_fluorescence_with_r_info(&images,&cell_fl,&map,&cells);

    background_level(&images,&map,&cells,&background,i);  //Calculate mode of fl[] array of pixels not
                          //included in any found cell

    next_prev_fl_comparison(&images,&shape,&cells);  //Collect information by comparing
                                //pixel-by-pixel the found cells and the same
                                //pixel locations in the previous image.

    //Add the cells from the latest file to the list of known cells using time
    //index i, and also the number of seconds since the first image
    //Note (B25, docs/behavior.md): with align_individual_cells the contours
    //are still moved here (they are reset after the outputs, below), so
    //tracking compares the moved contours and cells can lose their number.
    dt=(fluor.d_cur-times.fl_d[0])*seconds_per_day+(fluor.t_cur-times.fl_t[0]);
    update_list_of_found_cells(&parameters,&cell_fl,&shape,&map,&cells,&tracked,i,dt,flag[i],new_phase);

    //time_index[i] is the time-integer for this flag value.
    //E.g. if this is the 2nd time we've seen this flag value,
    //then time_index[i] will be set to 1 (it starts at 0).
    time_index[i]=time_flag[flag[i]];
    time_flag[flag[i]]++;

    //Only output fluor_files[] if it isn't actually the brightfield image.
    if ((options.treat_brightfield_as_fluorescence==0)||(lists.flag_bf[i]==0)){
      //Write out the files
      write_output_images(&tracked,i,lists.fluor_files[i],fluor.fl,bright.bf_fl_labels,1,xmax,ymax,options.output_individual_cells,cl.mask_output);
  }

  if (third.output_third_image==1){
    third.output_third_image=0;
    write_output_images(&tracked,i,lists.third_files[third.third_cur],third.third_image,third.third_labels,2,xmax,ymax,options.output_individual_cells,cl.mask_output);
  }

  if (options.align_individual_cells==1){
    align_found_cells_to_fl(&images,&map,&cells,1); //Re-set the BF boundaries, etc
  }

  if(new_phase==1){ //Haven't written out yet
    //We do it down here so we can write it out after we've added
    //the numbers labelling the cells.  We use the updated list of
    //known cells for the numbers, so we need to have run over the
    //fluorescence stuff already.
    //Label each cell in the tiff file with a number

    write_labeled_bright_field(i,&parameters,&options,&cl,&lists,&bright,&images,&map,&cells,&tracked,xmax,ymax);

  }

  }//end loop over the number of fluorescence files

  //We're done the loop over the fluorescence image. We've been calling
  //the recombinatino_check_cuts() before each find_cell() call to account
  //for the previous call+fluorescence images. So we have to do it one
  //more time for these last images.
  if (options.do_recombination==1){

    recombine_cells(i,1,&parameters,&options,&cl,&lists,&bright,&images,&map,&cells,&background,&tracked,xmax,ymax);
  }

  //Now write out the list of cells
  if(cl.output_basename==NULL){
    //The basename of the output file was passed in as an
    //argument.  It should contain the directory path of where to put
    //the output files.
    cl.output_basename="Output";
  }

  printf("Writing output to files to directory %s.\n",cl.output_basename);

  if(options.paw_output==1){
    printf("Output file in PAW format.\n");
    if(output_cells(&cells,&background,&tracked,cl.output_basename,append,time_index)==0){
      printf("Couldn't open the output files %s_*.\n",cl.output_basename);
      fflush(stdout);
      return 7;  // Exit code for problems opening a file (B40).
    }
  } else {
    printf("Output file in R format.\n");
    if(output_cells_single_file(&images,&cells,&background,&tracked,cl.output_basename,append,time_index, cl.out_mask)==0){
      printf("Couldn't open the output files %s_*.\n",cl.output_basename);
      fflush(stdout);
      return 7;  // Exit code for problems opening a file (B40).
    }
  }

  //V1.2a Creating brightfield - fluorescent mapping file
  if(write_bf_fl_mapping(cl.output_basename,&lists,flag,time_index,bf_index)!=0){
    return 7;  // Exit code for problems opening a file.
  }

  printf("\n\n******** CellID is done! enjoy your single cell datasets :) ********\n");
  fflush(stdout);
  return 0;
}
