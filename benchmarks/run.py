"""Benchmarks of the Cell-ID executable: time and peak memory per workload.

Usage (from the repository root, after `make`):

    python benchmarks/run.py                 # all workloads, prints a table
    python benchmarks/run.py --json out.json # also saves the results

Each workload is prepared once in a temporary directory and run several times;
the table shows the median time. Each run happens in its own child process, so
its peak memory (maximum resident set size) is measured alone.

Times depend on the machine: compare results from the same computer, before and
after a change, not against numbers measured elsewhere.
"""

import argparse
import json
import os
import platform
import resource
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import tifffile

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tests"))
from cellid_testing import runner, synth  # noqa: E402

REAL = ROOT / "tests" / "data" / "real"


def workload_real(workdir):
    """The real time course: 3 time points, bright field + YFP + CFP, 512x512."""
    bf, fl = [], []
    for t in ("01", "02", "03"):
        for ch in ("YFP", "CFP"):
            bf.append(f"BF_Position01_time{t}.tif")
            fl.append(f"{ch}_Position01_time{t}.tif")
    images = {name: tifffile.imread(REAL / name) for name in set(bf + fl)}
    return images, bf, fl


def workload_large(workdir):
    """One large image: the real crop tiled to 1024x1536 (about a camera frame)."""
    bf = np.tile(tifffile.imread(REAL / "BF_Position01_time01.tif"), (2, 3))
    fl = np.tile(tifffile.imread(REAL / "YFP_Position01_time01.tif"), (2, 3))
    return {"BF_large.tif": bf, "YFP_large.tif": fl}, ["BF_large.tif"], ["YFP_large.tif"]


def workload_series(workdir, frames=30):
    """A long series: 25 synthetic cells followed through 30 time points."""
    cells, shape = synth.grid("circle", 5, 56, seed=1)
    images, bf, fl = {}, [], []
    for t in range(frames):
        images[f"BF_t{t:02d}.tif"] = synth.brightfield(shape, cells, seed=100 + t)
        images[f"YFP_t{t:02d}.tif"] = synth.flat(shape, 1000)
        bf.append(f"BF_t{t:02d}.tif")
        fl.append(f"YFP_t{t:02d}.tif")
    return images, bf, fl


WORKLOADS = {
    "real time course (3 x 2 images, 512x512)": workload_real,
    "large image (1024x1536)": workload_large,
    "series (30 time points, 280x280)": workload_series,
}

MEASURE = """
import resource, subprocess, sys, time, json
start = time.perf_counter()
code = subprocess.run(sys.argv[1:], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode
elapsed = time.perf_counter() - start
rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
print(json.dumps({"seconds": elapsed, "maxrss": rss, "code": code}))
"""


def peak_mb(maxrss):
    # ru_maxrss is in kilobytes on Linux and in bytes on macOS
    return maxrss / (1024 * 1024) if sys.platform == "darwin" else maxrss / 1024


def measure(binary, workdir, repeats):
    cmd = [str(binary), "-p", "parameters.txt", "-b", "bf.txt", "-f", "fl.txt", "-o", "out"]
    runs = []
    for _ in range(repeats):
        out = subprocess.run([sys.executable, "-c", MEASURE, *cmd], cwd=workdir,
                             capture_output=True, text=True, check=True)
        runs.append(json.loads(out.stdout))
    if any(r["code"] != 0 for r in runs):
        raise RuntimeError(f"Cell-ID failed in {workdir}")
    return statistics.median(r["seconds"] for r in runs), max(peak_mb(r["maxrss"]) for r in runs)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--binary", default=os.environ.get("CELLID_BIN", ROOT / "cell"))
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--json", help="also write the results to this file")
    args = parser.parse_args()

    results = []
    with tempfile.TemporaryDirectory() as tmp:
        for name, prepare in WORKLOADS.items():
            workdir = Path(tmp) / str(len(results))
            images, bf, fl = prepare(workdir)
            runner.run_cellid(Path(args.binary).resolve(), workdir, images, bf, fl)  # writes inputs, warms up
            seconds, mb = measure(Path(args.binary).resolve(), workdir, args.repeats)
            results.append({"workload": name, "images": len(fl), "seconds": seconds,
                            "seconds_per_image": seconds / len(fl), "peak_mb": mb})

    print(f"Cell-ID benchmarks on {platform.system()} {platform.machine()}, "
          f"median of {args.repeats} runs\n")
    print(f"| {'Workload':44} | Time (s) | Per image (s) | Peak memory (MB) |")
    print(f"| {'-' * 44} | -------- | ------------- | ---------------- |")
    for r in results:
        print(f"| {r['workload']:44} | {r['seconds']:8.2f} | {r['seconds_per_image']:13.3f} "
              f"| {r['peak_mb']:16.1f} |")
    if args.json:
        Path(args.json).write_text(json.dumps({"platform": platform.platform(),
                                               "results": results}, indent=2))


if __name__ == "__main__":
    main()
