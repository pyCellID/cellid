/*
 * Tests del ejercicio 3.
 *
 * El programa se enlaza con reserva_falla.c, así que puede elegir qué reserva
 * falla. Prueba preparar_trabajo() sin fallas, con la primera reserva fallando y
 * con la segunda fallando. Se compila con AddressSanitizer: si una prueba deja
 * memoria sin liberar (por ejemplo, si se borra el free() de memoria.c),
 * LeakSanitizer lo informa al terminar y el programa sale con error.
 *
 * Con el argumento "original" hace fallar la primera reserva de
 * original_preparar_trabajo(): el programa se cae, que es lo que pasa hoy en
 * Cell-ID. `make ejercicio3` comprueba las dos cosas.
 */
#include <stdio.h>
#include <string.h>

#include "memoria.h"
#include "reserva_falla.h"

static int fallas = 0;

static void comprobar(int condicion, const char *descripcion)
{
    printf("%s %s\n", condicion ? "ok   " : "FALLA", descripcion);
    if (!condicion) {
        fallas++;
    }
}

static void sin_fallas(void)
{
    struct trabajo t;

    fallar_en(0);
    int estado = preparar_trabajo(64, 48, &t);
    comprobar(estado == ESTADO_OK, "sin fallas: devuelve ESTADO_OK");
    comprobar(reservas_hechas == 2, "sin fallas: hace dos reservas");
    comprobar(t.etiquetas != NULL && t.distancias != NULL, "sin fallas: los dos arreglos existen");
    comprobar(t.etiquetas[64 * 48 - 1] == 0, "sin fallas: las etiquetas empiezan en 0");
    t.distancias[0] = 1.5f; /* se puede escribir en el arreglo */
    liberar_trabajo(&t);
    comprobar(t.etiquetas == NULL && t.distancias == NULL, "liberar_trabajo: deja todo en NULL");
}

static void falla_la_reserva(int numero)
{
    struct trabajo t;
    char texto[100];

    fallar_en(numero);
    int estado = preparar_trabajo(64, 48, &t);
    snprintf(texto, sizeof texto, "falla la reserva %d: devuelve ESTADO_ERROR_INTERNO", numero);
    comprobar(estado == ESTADO_ERROR_INTERNO, texto);
    snprintf(texto, sizeof texto, "falla la reserva %d: no intenta reservar más", numero);
    comprobar(reservas_hechas == numero, texto);
    snprintf(texto, sizeof texto, "falla la reserva %d: los dos punteros quedan en NULL", numero);
    comprobar(t.etiquetas == NULL && t.distancias == NULL, texto);
    /* No se llama a liberar_trabajo(): con un error, no hay nada que liberar.
       Si quedara algo, LeakSanitizer lo informaría al terminar. */
}

int main(int argc, char *argv[])
{
    if (argc > 1 && strcmp(argv[1], "original") == 0) {
        struct trabajo t;
        fallar_en(1);
        printf("original_preparar_trabajo() con la primera reserva fallando...\n");
        fflush(stdout);
        original_preparar_trabajo(64, 48, &t);
        printf("no se cayó (no debería llegar acá)\n");
        return 0;
    }

    sin_fallas();
    falla_la_reserva(1);
    falla_la_reserva(2);

    printf("\n%s: %d falla(s)\n", fallas == 0 ? "Todo bien" : "Hay errores", fallas);
    return fallas == 0 ? 0 : 1;
}
