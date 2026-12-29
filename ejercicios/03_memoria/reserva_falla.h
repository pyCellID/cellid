#ifndef RESERVA_FALLA_H
#define RESERVA_FALLA_H

#include "memoria.h"

/** La reserva que va a fallar (1 es la primera); 0 para que ninguna falle. */
extern int reserva_que_falla;

/** Cuántas reservas se hicieron desde el último fallar_en(). */
extern int reservas_hechas;

/** @brief Hace que falle la reserva número `numero` y pone la cuenta en cero. */
void fallar_en(int numero);

#endif
