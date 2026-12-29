#include <string.h>

#include "memoria.h"

/*
 * La reserva como está hoy en Cell-ID (por ejemplo, el arreglo de trabajo de
 * maximum_pixels_within_fixed_radius() en src/measurements/fl_dist.c):
 *
 *     work=(int *)malloc(xmax*ymax*sizeof(int));
 *     memset(work,0,(xmax*ymax)*sizeof(int));
 *
 * Nadie mira si malloc() devolvió NULL. Si no hubo memoria, memset() escribe en
 * la dirección NULL y el programa se cae (en Linux, "Segmentation fault"), sin
 * ningún mensaje que diga qué pasó. La única diferencia con el original es que
 * llama a cellid_malloc() en lugar de malloc(), para que el test pueda hacerla
 * fallar.
 */
void original_preparar_trabajo(int xmax, int ymax, struct trabajo *t)
{
    size_t n = (size_t)xmax * (size_t)ymax;

    t->xmax = xmax;
    t->ymax = ymax;
    t->etiquetas = cellid_malloc(n * sizeof(int));
    memset(t->etiquetas, 0, n * sizeof(int));
    t->distancias = cellid_malloc(n * sizeof(float));
}
