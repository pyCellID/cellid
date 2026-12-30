/*
 * Tests of module memory (src/memory/) and of the version of cellid_malloc()
 * that the C test programs link instead (tests/c/memory_for_tests.c).
 *
 * memory.c only calls malloc(), so what is tested here is the seam: that by
 * default every reservation works, that fail_reservation(n) makes exactly the
 * n-th fail, and that fail_reservation(0) restores the plain behaviour. Each
 * module whose reservations are checked later uses it to make each of them
 * fail in turn. tests/test_modules.py compiles and runs this program; it
 * prints one line per check and exits with 1 if any fails.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "memory/memory.h"
#include "memory_for_tests.h"

static int failures = 0;

static void check(int condition, const char *test, const char *what)
{
    printf("%s  %s: %s\n", condition ? "ok  " : "FAIL", test, what);
    if (!condition) {
        failures++;
    }
}

static void by_default_none_fails(void)
{
    int *a = cellid_malloc(100 * sizeof(int));
    int *b = cellid_malloc(100 * sizeof(int));

    check(a != NULL && b != NULL, "default", "two reservations work");
    if (a != NULL && b != NULL) {
        memset(a, 0, 100 * sizeof(int));
        b[99] = 7;
        check(a[99] == 0 && b[99] == 7, "default", "the memory can be written and read");
    }
    free(a);
    free(b);
}

static void the_chosen_one_fails(int n)
{
    char test[40];
    void *got[4];
    int i;

    snprintf(test, sizeof test, "fail_reservation(%d)", n);
    fail_reservation(n);
    for (i = 0; i < 4; i++) {
        got[i] = cellid_malloc(16);
    }
    for (i = 0; i < 4; i++) {
        char what[60];
        snprintf(what, sizeof what, "reservation %d %s", i + 1, i + 1 == n ? "fails" : "works");
        check((i + 1 == n) == (got[i] == NULL), test, what);
        free(got[i]); /* free(NULL) does nothing */
    }
    check(reservations_made() == 4, test, "four reservations counted");
}

static void zero_restores_the_default(void)
{
    void *p;

    fail_reservation(1);
    p = cellid_malloc(16);
    check(p == NULL, "fail_reservation(0)", "first, the first one fails");
    fail_reservation(0);
    p = cellid_malloc(16);
    check(p != NULL, "fail_reservation(0)", "after it, the first one works again");
    free(p);
}

int main(void)
{
    by_default_none_fails();
    the_chosen_one_fails(1);
    the_chosen_one_fails(3);
    zero_restores_the_default();

    printf("\n%d failure(s)\n", failures);
    return failures == 0 ? 0 : 1;
}
