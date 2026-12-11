"""Run all thesis analyses in order (RQ1 -> RQ5, then figures), unattended.

Start (Command Prompt or Positron terminal):
    python 02_analysis\\run_all_analyses.py

- Old result folders are MOVED (not deleted) to <folder>_before_<timestamp>.
- Every step writes its own log file to 02_analysis\\run_logs_<timestamp>\\.
- If a step fails, the following steps still run; failures are listed at the end.
- Windows is kept awake while the script runs (the screen may still turn off).
"""
from __future__ import annotations

import ctypes
import glob
import os
import shutil
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parent   # Folder 02_analysis
STAMP = datetime.now().strftime("%Y%m%d_%H%M")
LOGDIR = ROOT / f"run_logs_{STAMP}"


def find_rscript() -> str:
    found = shutil.which("Rscript")
    if found:
        return found
    hits = sorted(glob.glob(r"C:\Program Files\R\R-*\bin\Rscript.exe"))
    if hits:
        return hits[-1]          # newest installed R version
    sys.exit("Rscript not found. Set RSCRIPT below to the full path of Rscript.exe.")


RSCRIPT = find_rscript()   # or e.g. r"C:\Program Files\R\R-4.6.1\bin\Rscript.exe"

# (name, working directory, script, arguments, environment variables, result folders to move first)
STEPS = [
    ("01_RQ1", "RQ1", "RQ1_EBSA_representation.R", [], {}, ["RQ1/results/RQ1"]),
    ("02_RQ2_H2", "RQ2", "RQ2_H2_Benthic_Differentiation.R", [], {}, ["RQ2/results/RQ2_H2"]),
    ("03_RQ2_iNEXT", "RQ2", "RQ2_iNEXT_estimateD.R", [], {}, ["RQ2/results/RQ2_iNEXT_SC80"]),
    ("04_RQ2_sensitivity_min1", "RQ2/data", "../RQ2_SBA_sensitivity_MIN1.R", [], {},
     ["RQ2/data/RQ2_SBA_outputs_sensitivity_min1"]),
    ("05_RQ3_gap500", "RQ3", "RQ3_environment_biodiversity.R", ["data", "results/RQ3"],
     {"MAX_BOTTOM_GAP_M": "500"}, ["RQ3/results/RQ3"]),
    ("06_RQ3_gap1000", "RQ3", "RQ3_environment_biodiversity.R", ["data", "results/RQ3_gap1000"],
     {"MAX_BOTTOM_GAP_M": "1000"}, ["RQ3/results/RQ3_gap1000"]),
    ("07_RQ4_gap500", "RQ4", "RQ4_regions_validation.R", ["data", "results/RQ4"],
     {"MAX_BOTTOM_GAP_M": "500"}, ["RQ4/results/RQ4"]),
    ("08_RQ4_gap1000", "RQ4", "RQ4_regions_validation.R", ["data", "results/RQ4_gap1000"],
     {"MAX_BOTTOM_GAP_M": "1000"}, ["RQ4/results/RQ4_gap1000"]),
    ("09_RQ5_geomorph_gap500", "RQ5_geomorphology", "RQ5_Geomorphology.R", [str(ROOT), "500"], {},
     ["RQ5_geomorphology/results"]),
    ("10_RQ5_geomorph_gap1000", "RQ5_geomorphology", "RQ5_Geomorphology.R", [str(ROOT), "1000"], {},
     ["RQ5_geomorphology/results_gap1000"]),
    ("11_export_for_GIS", "RQ5_geomorphology", "RQ_export_for_GIS.R", [str(ROOT)], {}, []),
    ("12_final_figures", "Rscripts", "RQ_final_figures.R", [str(ROOT)], {}, []),
    ("13_extra_figures", "Rscripts", "RQ_extra_figures.R", [str(ROOT)], {}, []),
]


def keep_awake(on: bool) -> None:
    """Prevent Windows from going to sleep while the analyses run."""
    if os.name != "nt":
        return
    ES_CONTINUOUS, ES_SYSTEM_REQUIRED = 0x80000000, 0x00000001
    ctypes.windll.kernel32.SetThreadExecutionState(
        ES_CONTINUOUS | ES_SYSTEM_REQUIRED if on else ES_CONTINUOUS)


def move_old(folder: str) -> None:
    p = ROOT / folder
    if p.exists():
        target = p.with_name(f"{p.name}_before_{STAMP}")
        shutil.move(str(p), str(target))
        print(f"   old results moved: {folder} -> {target.name}")


def check_inputs() -> None:
    """Make sure every analysis reads the cleaned dataset (472,626 records)."""
    sizes = {rq: (ROOT / rq / "data" / "atlantic_benthos.csv").stat().st_size
             for rq in ("RQ1", "RQ2", "RQ3", "RQ4")}
    if len(set(sizes.values())) != 1:
        sys.exit(f"atlantic_benthos.csv differs between RQ folders: {sizes}. Stopping.")
    with open(ROOT / "RQ1" / "data" / "atlantic_benthos.csv", "rb") as f:
        n = sum(1 for _ in f) - 1
    print(f"Input check: {n:,} records in atlantic_benthos.csv (expected 472,626)")
    if n != 472626:
        print("WARNING: unexpected number of lines - check the input file before using the results.")


def main() -> None:
    LOGDIR.mkdir()
    print(f"Rscript: {RSCRIPT}\nLogs:    {LOGDIR}\n")
    check_inputs()
    keep_awake(True)
    summary = []
    t_all = time.time()
    try:
        for name, wd, script, args, env_extra, old in STEPS:
            print(f"\n[{datetime.now():%H:%M}] {name}: {script} {' '.join(args)}")
            for folder in old:
                move_old(folder)
            env = os.environ.copy()
            env.update(env_extra)
            t0 = time.time()
            with open(LOGDIR / f"{name}.log", "w", encoding="utf-8", errors="replace") as log:
                proc = subprocess.run([RSCRIPT, script, *args], check=False, cwd=ROOT / wd,
                                      env=env, stdout=log, stderr=subprocess.STDOUT)
            minutes = (time.time() - t0) / 60
            status = "OK" if proc.returncode == 0 else f"FAILED (code {proc.returncode})"
            print(f"   -> {status} after {minutes:.1f} min")
            summary.append((name, status, minutes))
    finally:
        keep_awake(False)

    lines = [f"Total runtime: {(time.time() - t_all) / 3600:.1f} h", ""]
    lines += [f"{n:28s} {s:22s} {m:7.1f} min" for n, s, m in summary]
    failed = [n for n, s, _ in summary if s != "OK"]
    lines += ["", "All steps OK." if not failed else
              "Failed: " + ", ".join(failed) + "  -> see the .log files in " + str(LOGDIR)]
    (LOGDIR / "00_SUMMARY.txt").write_text("\n".join(lines), encoding="utf-8")
    print("\n" + "\n".join(lines))


if __name__ == "__main__":
    main()
