# cellid

[![CI](https://github.com/pyCellID/cellid/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/pyCellID/cellid/actions/workflows/ci.yml)
[![Documentation](https://readthedocs.org/projects/cellid/badge/?version=latest)](https://cellid.readthedocs.io/en/latest/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24765091.svg)](https://doi.org/10.5281/zenodo.24765091)
[![Paper](https://img.shields.io/badge/paper-10.1038%2Fnmeth1008-blue.svg)](https://doi.org/10.1038/nmeth1008)
[![License: LGPL v2.1](https://img.shields.io/badge/License-LGPL_v2.1-blue.svg)](LICENSE)

Código fuente de **Cell-ID**, el programa de segmentación y cuantificación de células
en imágenes de microscopía (Gordon et al., *Nature Methods* 4:175-181, 2007), con
compilación, tests y CI. Es la fuente común para
[pyCellID](https://github.com/pyCellID/pyCellID) y
[rcell2-cellid](https://github.com/darksideoftheshmoo/rcell2-cellid).

## Primeros pasos

**[Tutorial: tu primer experimento](https://cellid.readthedocs.io/en/latest/user/tutorial.html)** (en inglés):
de las imágenes a una tabla de mediciones, con imágenes reales incluidas en el repositorio.
Explica cómo compilar en Linux, macOS y Windows, y lleva unos 15 minutos.

Para compilar rápido en Linux (Ubuntu o Debian):

```bash
sudo apt install build-essential libtiff-dev zlib1g-dev
make
./tests/smoke.sh      # OK: 25 cells found
```

La documentación completa está en **[cellid.readthedocs.io](https://cellid.readthedocs.io)**.

## Origen

`src/` partió de una copia de Cell-ID 1.5.0 tal como está en `rcell2-cellid`
(`src/cellID`, commit `93e7f09`, 26/06/2025). La 1.5.1 corrige choques y errores sin
cambiar los resultados. La 1.6.0 reorganiza el código en módulos y funciones cortas; con
imágenes de campo claro da los mismos resultados, y las pocas salidas que cambian son errores
corregidos. Cada cambio está en `CHANGELOG.md`.

## Compilar y testear

Dependencias (Debian/Ubuntu): `sudo apt install build-essential libtiff-dev zlib1g-dev`

```bash
make          # compila ./cell
make test     # corre los tests
./cell -h     # ayuda del programa
```

## Tests

```bash
pip install --group test   # una vez (pip >= 25.1)
make test                  # compila y corre la suite con pytest
make coverage              # cobertura de src/ (build-cov/coverage.html)
make sanitize              # la suite con AddressSanitizer y UBSan
```

La suite ejecuta `cell` desde afuera sobre imágenes sintéticas con verdad conocida y
sobre imágenes de referencia. Incluye los errores conocidos como tests marcados
`xfail` (fallos esperados). La organización y cómo escribir tests nuevos están en
`CONTRIBUTING.md`.

`make check-unchanged` verifica que `src/` compile al mismo código que `main`: sirve para
comprobar que un cambio solo agrega documentación. `make check-moved` hace lo mismo función
por función, para cuando se mueven funciones de un archivo a otro.

## Documentación

El sitio de documentación está publicado en **[cellid.readthedocs.io](https://cellid.readthedocs.io)**. Se construye con
Sphinx en cada cambio de `main`, y tiene dos partes:

- **Guía de usuario**: tipos de imagen, parámetros, cómo leer los resultados y una lista de
  verificación antes de correr Cell-ID.
- **Guía para desarrolladores**: el catálogo de comportamiento (`docs/behavior.md`), cómo
  contribuir, la referencia de las funciones en C y el manual completo de Doxygen (con el
  código navegable y los gráficos de llamadas).

Para construirlo localmente: `pip install -r docs/requirements.txt` y `make site`
(resultado en `docs/_build/html/index.html`). `make docs` genera solo el manual de Doxygen.

## Versiones

Las versiones siguen el versionado semántico aplicado a **los resultados de Cell-ID**: una
versión que cambia las salidas por defecto es una versión mayor (corregir un error catalogado
no cuenta como cambio). La versión actual es la **1.6.0**: con imágenes de campo claro, los
mismos resultados que Cell-ID 1.5.0 de rcell2. Los cambios de cada versión están en
`CHANGELOG.md`, y la política completa en `CONTRIBUTING.md`.

## Cómo contribuir

Ver `CONTRIBUTING.md`: estilo de código, documentación y tests.

## Ejercicios de C

`ejercicios/` contiene ejercicios para aprender C con el propio código de Cell-ID.
No forman parte del CI.

- `01_vecinos`: reescribir `neighboring_points()` (`make ejercicio1`).
- `02_umbral`: media y desvío de `calculate_cut()` en `float`, `double` y con el algoritmo de Welford (`make ejercicio2`).

## Comportamiento y problemas conocidos

`docs/behavior.md` reúne todo lo que se sabe del comportamiento de Cell-ID: errores, comportamientos
sorprendentes, preguntas abiertas y mejoras propuestas, cada uno con la evidencia o el test que lo respalda.
También aparece en el manual (`make docs`).

### Error principal

- `neighboring_points()` (`src/segmentation/segmentation.c`) no cuenta los vecinos diagonales de la fila
  de abajo y cuenta tres veces el de abajo. Está presente desde la versión 1.0 y afecta el
  trazado de contornos. Se mantiene sin corregir porque es el comportamiento de referencia.

## Licencia

GNU LGPL 2.1 (ver `LICENSE`), como el código original de Cell-ID.

## Cómo citar

Si usás Cell-ID en un trabajo publicado, citá el artículo original:

> Gordon A, Colman-Lerner A, Chin TE, Benjamin KR, Yu RC, Brent R. Single-cell
> quantification of molecules and rates using open-source microscope-based cytometry.
> *Nature Methods* 4:175-181 (2007). https://doi.org/10.1038/nmeth1008

El código de este repositorio es la versión de Cell-ID incluida en rcell2, descripta en:

> Méndez N, Beldorati G, Constantinou A, Colman-Lerner A. rcell2: Microscopy-based
> cytometry in R. *Current Protocols* 3(4):e726 (2023). https://doi.org/10.1002/cpz1.726

Para la versión 1.4 y el paquete Rcell original:

> Bush A, Chernomoretz A, Yu R, Gordon A, Colman-Lerner A. Using Cell-ID 1.4 with R for
> microscope-based cytometry. *Current Protocols in Molecular Biology* 100:14.18.1-14.18.26
> (2012). https://doi.org/10.1002/0471142727.mb1418s100

### Autores de este repositorio

Andrew Gordon (código original de Cell-ID), Nicolás Agustín Méndez, Alan Bush, Germán
Beldorati Stark y Andreas Constantinou (Cell-ID 1.5.0 en rcell2), y José A. Clemente
(`cellid`). Alejandro Colman-Lerner dirige el proyecto. Para citar este repositorio, usá su DOI
([10.5281/zenodo.24765091](https://doi.org/10.5281/zenodo.24765091), que apunta siempre a la
última versión; cada versión tiene además el suyo, por ejemplo
[10.5281/zenodo.25770297](https://doi.org/10.5281/zenodo.25770297) para la 1.6.0) o
`CITATION.cff`; los criterios de autoría y el uso de herramientas de IA en
su desarrollo están en `CONTRIBUTING.md`.
