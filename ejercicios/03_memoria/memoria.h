#ifndef MEMORIA_H
#define MEMORIA_H

#include <stddef.h>

/**
 * @file memoria.h
 * @brief Ejercicio 3: controlar las reservas de memoria y probar qué pasa cuando fallan.
 *
 * Cell-ID reserva memoria con malloc() en 59 lugares y controla el resultado en 5.
 * Si malloc() devuelve NULL (no hay memoria), el programa escribe en NULL y se cae,
 * sin mensaje. El plan (docs/developer/reorganization.md, "Errors and memory") es:
 *
 *   1. Toda reserva pasa por una función propia, cellid_malloc().
 *   2. Toda reserva se controla. Si falla, la función libera lo que ya había
 *      reservado, en orden inverso, y devuelve un estado de error (SEI CERT C,
 *      ERR00-C y MEM12-C).
 *   3. Los tests enlazan una cellid_malloc() que falla cuando el test lo pide
 *      (reserva_falla.c), en lugar de la normal (reserva.c).
 *
 * En Python sería como reemplazar open() con unittest.mock.patch para probar
 * qué hace el código cuando no puede abrir un archivo.
 */

/** Estados que devuelven las funciones: los mismos códigos de salida de Cell-ID. */
#define ESTADO_OK 0
#define ESTADO_ERROR_INTERNO 9

/**
 * @brief Reserva n bytes; NULL si no hay memoria.
 *
 * Cell-ID tendría una sola definición (reserva.c). Los tests enlazan otra
 * (reserva_falla.c), que puede fallar en la reserva que el test elija.
 */
void *cellid_malloc(size_t n);

/** Arreglos de trabajo del tamaño de una imagen, como los de fl_dist.c. */
struct trabajo {
    int *etiquetas;    /**< Una etiqueta por píxel, empieza en 0. */
    float *distancias; /**< Una distancia por píxel. */
    int xmax;          /**< Ancho de la imagen. */
    int ymax;          /**< Alto de la imagen. */
};

/**
 * @brief Reserva los dos arreglos de trabajo, controlando cada reserva.
 *
 * Si la segunda reserva falla, libera la primera antes de volver: quien llama no
 * tiene que liberar nada cuando recibe un error. Con un error, los dos punteros
 * quedan en NULL.
 *
 * @param xmax  Ancho de la imagen.
 * @param ymax  Alto de la imagen.
 * @param t     Dónde se guardan los arreglos.
 * @return ESTADO_OK, o ESTADO_ERROR_INTERNO si no hubo memoria.
 */
int preparar_trabajo(int xmax, int ymax, struct trabajo *t);

/** @brief Libera los arreglos de trabajo y deja los punteros en NULL. */
void liberar_trabajo(struct trabajo *t);

/**
 * @brief La misma reserva escrita como en Cell-ID hoy (original.c): sin controles.
 *
 * Usa cellid_malloc() en lugar de malloc() solo para que el test pueda hacerla
 * fallar y mostrar qué pasa.
 */
void original_preparar_trabajo(int xmax, int ymax, struct trabajo *t);

#endif
