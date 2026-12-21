/* Sizes of the arrays of Cell-ID (module core), formerly in core/state.h:
 * headers that define structures with arrays include this one alone. */

#ifndef CELLID_CORE_LIMITS_H
#define CELLID_CORE_LIMITS_H

#define max_cells 200000
#define nucleus_distribution_types 6
#define max_time 50000
#define max_strlen 500  //Longest name, with its final '\0' (cell.c says more)

#endif
