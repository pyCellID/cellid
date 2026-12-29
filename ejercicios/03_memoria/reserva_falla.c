#include <stdlib.h>

#include "reserva_falla.h"

/*
 * La cellid_malloc() de los tests: funciona como malloc(), salvo en la reserva
 * número `reserva_que_falla`, donde devuelve NULL como si no hubiera memoria.
 * Con 0 no falla nunca. Cuenta las reservas, para que el test sepa cuántas hizo
 * la función que prueba.
 *
 * Es la "costura" (seam) de Feathers (2004): el punto donde se cambia un
 * comportamiento sin tocar el código que se prueba. Acá el cambio se hace al
 * elegir qué archivo se compila: reserva.c o este.
 */
int reserva_que_falla = 0;
int reservas_hechas = 0;

void *cellid_malloc(size_t n)
{
    reservas_hechas++;
    if (reservas_hechas == reserva_que_falla) {
        return NULL;
    }
    return malloc(n);
}

void fallar_en(int numero)
{
    reserva_que_falla = numero;
    reservas_hechas = 0;
}
