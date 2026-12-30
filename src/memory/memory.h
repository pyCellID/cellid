#ifndef CELLID_MEMORY_H
#define CELLID_MEMORY_H

#include <stddef.h>

/**
 * @file memory.h
 * @brief The one function through which Cell-ID reserves memory.
 * @ingroup memory
 */

void *cellid_malloc(size_t size);

#endif
