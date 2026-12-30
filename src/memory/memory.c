#include <stdlib.h>

#include "memory/memory.h"

/**
 * @brief Reserves `size` bytes, as malloc(); NULL when there is no memory.
 *
 * Every reservation of Cell-ID goes through this function, so that a test can
 * make one of them fail: the C test programs link tests/c/memory_for_tests.c
 * instead of this file, a version that returns NULL at the reservation it is
 * told to (a link seam, Feathers 2004). The program `cell` links this one,
 * which only calls malloc(). Whoever calls it checks for NULL and, if so, frees
 * what it had reserved and returns CELLID_ERR_INTERNAL (SEI CERT C, ERR00-C and
 * MEM12-C; docs/developer/reorganization.md, "Errors and memory").
 *
 * @param size Bytes to reserve.
 * @return The memory, or NULL if it could not be reserved.
 * @ingroup memory
 */
void *cellid_malloc(size_t size)
{
    return malloc(size);
}
