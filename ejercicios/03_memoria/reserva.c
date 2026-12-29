#include <stdlib.h>

#include "memoria.h"

/*
 * La cellid_malloc() de Cell-ID: solo llama a malloc(). Es el único lugar del
 * programa que reserva memoria, así que es el único lugar que un test tiene que
 * reemplazar. El programa `cell` se compila con este archivo; los tests, con
 * reserva_falla.c. Ninguna variable de prueba entra en el programa.
 */
void *cellid_malloc(size_t n)
{
    return malloc(n);
}
