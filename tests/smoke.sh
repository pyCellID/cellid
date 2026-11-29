#!/usr/bin/env bash
# Minimal run of Cell-ID without Python, for platforms where the pytest suite
# does not run yet: the 25 synthetic cells of tests/data must be found.
# Usage: tests/smoke.sh [path to the cell executable]   (default: ./cell)
set -euo pipefail

CELL="${1:-./cell}"
WORK="$(mktemp -d)"
cp tests/data/BF_Position01_time01.tif tests/data/YFP_Position01_time01.tif "$WORK/"
cp tests/data/parameters.txt "$WORK/"
cd "$WORK"
echo "BF_Position01_time01.tif" > bf.txt
echo "YFP_Position01_time01.tif" > fl.txt

"$OLDPWD/$CELL" -p parameters.txt -b bf.txt -f fl.txt -o out > log.txt 2>&1 || {
    echo "FAIL: cell exited with code $?"; tail -20 log.txt; exit 1; }

rows=$(($(wc -l < out_all) - 1))
if [ "$rows" -eq 25 ]; then
    echo "OK: 25 cells found"
else
    echo "FAIL: expected 25 cells, found $rows"; exit 1
fi
