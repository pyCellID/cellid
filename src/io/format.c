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
 * Numbers and dates written as text (module io). Moved verbatim from nums.c
 * (docs/developer/reorganization.md).
 */

#include <stdio.h>
#include <string.h>
#include "io.h"

/****************************************************/
/**
 * @brief Writes a number into a string, zero-padded so that all numbers up to a
 * maximum have the same width (7 becomes 007 when the maximum is 102).
 *
 * It replaces what the string had, although the comment below says it
 * appends.
 *
 * @ingroup io
 */
void digits_to_string(char *s, int n, int max){
  //Change a number n to a string.  Do it so that all the numbers from
  //0 to max contain the same number of digits.  Ie, if max is 102, then
  //the number 7 would become 007, etc.
  //append the result to s

  int i,j;
  int ten;
  char s2[]=" "; //Initialize like this so it has a '\0' at the end

  *s='\0';
  i=max;
  ten=10;
  while((i/ten)>0){
    ten=ten*10;
  }
  ten=ten/10;

  for(j=ten;j>0;j=j/10){
    s2[0]=(n/j)+'0';
    strcat(s,s2);
    n=(n%j);
  }

return;
}

/*************************************************************/
/**
 * @brief Formats a date as year/month/day text for the log.
 *
 * @ingroup io
 */
void date_stamp(int year, int month, int day){
  //just printf() a year/month/day format.  Do it so using
  //digits_to_string() so that say 1 appears as 01 for the month, etc.

  char stamp[10];

  stamp[0]='\0'; //digits_to_string() appends digits to the passed string
  //so be sure to clear it by setting first element to '\0'
  digits_to_string(stamp,year,9999);
  printf("%s/",stamp);
  stamp[0]='\0';
  digits_to_string(stamp,month,12);
  printf("%s/",stamp);
  stamp[0]='\0';
  digits_to_string(stamp,day,31);
  printf("%s",stamp);

return;
}

/*************************************************************/
/**
 * @brief Formats a time as hh:mm:ss text for the log.
 *
 * @ingroup io
 */
void time_stamp(int hours, int minutes, int seconds){
  //just printf() a hh:mm:ss format.  Do it so using
  //digits_to_string() so that say 1 appears as 01, etc.

  char stamp[10];

  stamp[0]='\0'; //digits_to_string() appends digits to the passed string
  //so be sure to clear it by setting first element to '\0'
  digits_to_string(stamp,hours,24);
  printf("%s:",stamp);
  stamp[0]='\0';
  digits_to_string(stamp,minutes,60);
  printf("%s:",stamp);
  stamp[0]='\0';
  digits_to_string(stamp,seconds,60);
  printf("%s",stamp);

return;
}
