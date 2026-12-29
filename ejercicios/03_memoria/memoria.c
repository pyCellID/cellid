#include <stdlib.h>
#include <string.h>

#include "memoria.h"

/*
 * Versión con controles. Cada reserva se compara con NULL apenas se hace. Si la
 * segunda falla, se libera la primera: lo reservado se libera en orden inverso
 * (MEM12-C), y quien llama recibe un estado en lugar de un programa caído.
 *
 * En Python, la memoria la maneja el intérprete y una falta de memoria es una
 * excepción (MemoryError) que sube sola hasta quien la pueda atender. En C no hay
 * excepciones: cada función tiene que mirar el resultado y devolver el error a
 * quien la llamó.
 */
int preparar_trabajo(int xmax, int ymax, struct trabajo *t)
{
    size_t n = (size_t)xmax * (size_t)ymax;

    t->etiquetas = NULL;
    t->distancias = NULL;
    t->xmax = xmax;
    t->ymax = ymax;

    t->etiquetas = cellid_malloc(n * sizeof(int));
    if (t->etiquetas == NULL) {
        return ESTADO_ERROR_INTERNO;
    }
    memset(t->etiquetas, 0, n * sizeof(int));

    t->distancias = cellid_malloc(n * sizeof(float));
    if (t->distancias == NULL) {
        free(t->etiquetas); /* lo que ya estaba reservado, en orden inverso */
        t->etiquetas = NULL;
        return ESTADO_ERROR_INTERNO;
    }

    return ESTADO_OK;
}

void liberar_trabajo(struct trabajo *t)
{
    free(t->distancias);
    free(t->etiquetas);
    t->distancias = NULL;
    t->etiquetas = NULL;
}
