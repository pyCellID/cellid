/*
 * The cellid_malloc() of the C test programs, linked instead of
 * src/memory/memory.c (tests/test_modules.py). It works as malloc() except at
 * the reservation a test chooses with fail_reservation(), where it returns
 * NULL as if there were no memory. By default no reservation fails, so a test
 * that does not call fail_reservation() sees the plain behaviour.
 *
 * It is the seam of the block of allocation checks
 * (docs/developer/reorganization.md, "Errors and memory"): the program and
 * the tests choose a different file, and the program has no test flag inside.
 * ejercicios/03_memoria shows the technique on a small example.
 */

#include <stdlib.h>

#include "memory/memory.h"
#include "memory_for_tests.h"

static int reservation_that_fails = 0;
static int reservations = 0;

void fail_reservation(int n)
{
    reservation_that_fails = n;
    reservations = 0;
}

int reservations_made(void)
{
    return reservations;
}

void *cellid_malloc(size_t size)
{
    reservations++;
    if (reservations == reservation_that_fails) {
        return NULL;
    }
    return malloc(size);
}
