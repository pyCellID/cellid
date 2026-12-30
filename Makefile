# Makefile de cellid
#
#   make                  build ./cell
#   make test             build and run the tests (pytest)
#   make coverage         line coverage of src/ by the tests (build-cov/coverage.html)
#   make sanitize         the tests with AddressSanitizer and UBSan
#   make bench            time and peak memory on three workloads
#   make docs             build the Doxygen manual (docs/build/html/index.html)
#   make site             build the documentation site (docs/_build/html/index.html)
#   make translations     update the Spanish translation files (docs/locale/es)
#   make site-es          build the Spanish site (docs/_build/html-es/index.html)
#   make check-unchanged  check that src/ compiles to the same code as main
#   make check-moved      the same, function by function, for functions moved between files
#   make format-check     check the formatting of new code (clang-format)
#   make clean            remove build outputs
#
# Libraries in a non-standard place (e.g. Homebrew on macOS):
#   make CPPFLAGS="-I$(brew --prefix)/include" LDFLAGS="-L$(brew --prefix)/lib"
#
CC      ?= gcc
CFLAGS  ?= -O2 -Wall -Wno-unused-variable -Wno-unused-but-set-variable
LDLIBS   = -ltiff -lz -lm

# Always on, whatever CFLAGS says: fused multiply-add (FMA) instructions round
# differently and change Cell-ID's results (C81 in docs/behavior.md). With this
# flag, every platform reproduces the reference results.
FP_FLAGS = -ffp-contract=off
BASE    ?= origin/main

SRC  = $(wildcard src/*.c src/*/*.c)
OBJ  = $(SRC:.c=.o)

cell: $(OBJ)
	$(CC) $(CFLAGS) $(FP_FLAGS) $(LDFLAGS) -o $@ $(OBJ) $(LDLIBS)

src/%.o: src/%.c
	$(CC) -Iinclude -Isrc $(CPPFLAGS) $(CFLAGS) $(FP_FLAGS) -c -o $@ $<

PYTHON ?= python3

test: cell
	$(PYTHON) -m pytest

# Line coverage of src/ by the test suite (needs gcovr: pip install --group coverage)
coverage:
	mkdir -p build-cov
	$(CC) -O0 -g --coverage -w -Iinclude -Isrc $(FP_FLAGS) -o build-cov/cell $(SRC) $(LDLIBS)
	find build-cov -name '*.gcda' -delete
	CELLID_BIN=build-cov/cell $(PYTHON) -m pytest -q
	gcovr --root . --filter src/ --object-directory build-cov \
	    --html-details build-cov/coverage.html --markdown build-cov/coverage.md \
	    --txt-summary --txt build-cov/coverage.txt
	@echo "Report: build-cov/coverage.html"

# The test suite with AddressSanitizer and UndefinedBehaviorSanitizer: a memory
# error or undefined behaviour stops Cell-ID and fails the test that ran it.
sanitize:
	mkdir -p build-asan
	$(CC) -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -w -Iinclude -Isrc $(FP_FLAGS) \
	    -o build-asan/cell $(SRC) $(LDLIBS)
	CELLID_BIN=build-asan/cell ASAN_OPTIONS=detect_leaks=0 \
	    CELLID_TEST_CFLAGS="-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer" \
	    UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 $(PYTHON) -m pytest -q

# Time and peak memory of Cell-ID on three workloads (benchmarks/run.py).
# Compare results from the same machine, before and after a change.
bench: cell
	$(PYTHON) benchmarks/run.py

docs:
	mkdir -p docs/build
	doxygen Doxyfile
	@echo "Manual: docs/build/html/index.html"

# Documentation site (Sphinx + Breathe), as Read the Docs builds it:
# docs/_build/html/index.html, with the Doxygen manual under doxygen/.
site: docs
	rm -rf docs/_extra && mkdir -p docs/_extra
	cp -r docs/build/html docs/_extra/doxygen
	$(PYTHON) -m sphinx -b html docs docs/_build/html
	@echo "Site: docs/_build/html/index.html"

# Spanish translation of the home page and the user guide. After changing
# the English pages, `make translations` updates the .po files: new or
# changed paragraphs appear with an empty or "fuzzy" msgstr and stay in
# English until translated. Babel comes with Sphinx.
POT = docs/_build/gettext
translations: docs
	$(PYTHON) -m sphinx -q -b gettext docs $(POT)
	@for pot in $(POT)/index.pot $(POT)/user/*.pot; do \
	  po=docs/locale/es/LC_MESSAGES/$${pot#$(POT)/}; po=$${po%.pot}.po; \
	  mkdir -p $$(dirname $$po); \
	  if [ -f $$po ]; then \
	    $(PYTHON) -m babel.messages.frontend -q update --ignore-obsolete --previous -l es -i $$pot -o $$po; \
	  else \
	    $(PYTHON) -m babel.messages.frontend -q init -l es -i $$pot -o $$po; \
	  fi; \
	done
	@echo "Translations: docs/locale/es/LC_MESSAGES"

site-es: docs
	rm -rf docs/_extra && mkdir -p docs/_extra
	cp -r docs/build/html docs/_extra/doxygen
	$(PYTHON) -m sphinx -b html -D language=es docs docs/_build/html-es
	@echo "Site: docs/_build/html-es/index.html"

check-unchanged:
	./tests/check_code_unchanged.sh $(BASE)

check-moved:
	$(PYTHON) tests/check_functions_unchanged.py $(BASE)

# New code only: src/ is the original Cell-ID code and keeps its own format;
# src/memory/ is new code
FORMAT_FILES = $(wildcard ejercicios/*/*.c ejercicios/*/*.h tests/*.c tests/c/*.c tests/c/*.h include/*.h src/memory/*.c src/memory/*.h)
format-check:
	clang-format --dry-run --Werror $(FORMAT_FILES)

# C exercises (not part of the CI tests)
ejercicio1:
	$(CC) -Wall -Wextra -g -o ejercicios/01_vecinos/test_vecinos \
	    ejercicios/01_vecinos/test_vecinos.c ejercicios/01_vecinos/vecinos.c \
	    ejercicios/01_vecinos/original.c
	./ejercicios/01_vecinos/test_vecinos

ejercicio2:
	$(CC) -Wall -Wextra -g -o ejercicios/02_umbral/test_umbral \
	    ejercicios/02_umbral/test_umbral.c ejercicios/02_umbral/umbral.c \
	    ejercicios/02_umbral/original.c -lm
	./ejercicios/02_umbral/test_umbral

# Tests with the cellid_malloc() that fails (reserva_falla.c), not reserva.c;
# AddressSanitizer reports anything left unfreed. Then the original must crash.
ejercicio3:
	$(CC) -Wall -Wextra -g -fsanitize=address,undefined -o ejercicios/03_memoria/test_memoria \
	    ejercicios/03_memoria/test_memoria.c ejercicios/03_memoria/memoria.c \
	    ejercicios/03_memoria/original.c ejercicios/03_memoria/reserva_falla.c
	./ejercicios/03_memoria/test_memoria
	@if ./ejercicios/03_memoria/test_memoria original >/dev/null 2>&1; then \
	    echo "The original did not crash"; exit 1; \
	else echo "The original crashes, as expected"; fi
	$(CC) -Wall -Wextra -c -o /dev/null ejercicios/03_memoria/reserva.c

clean:
	rm -f cell src/*.o src/*/*.o ejercicios/*/test_vecinos ejercicios/*/test_umbral ejercicios/*/test_memoria
	rm -rf tests/salida tests/salida_golden docs/build docs/_build docs/_extra build-cov build-asan .pytest_cache

.PHONY: test coverage sanitize bench docs site translations site-es check-unchanged check-moved format-check clean ejercicio1 ejercicio2 ejercicio3
