#ifndef CELLID_MEMORY_FOR_TESTS_H
#define CELLID_MEMORY_FOR_TESTS_H

/*
 * The cellid_malloc() of the C test programs (tests/c/memory_for_tests.c),
 * linked instead of src/memory/memory.c (tests/test_modules.py).
 */

/* Makes reservation number `n` fail (1 is the first) and restarts the count;
   0 makes none fail, which is the default. */
void fail_reservation(int n);

/* How many reservations were made since the last fail_reservation(). */
int reservations_made(void);

#endif
