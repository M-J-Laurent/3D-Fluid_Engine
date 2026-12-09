#!/usr/bin/env python3
"""Calibration study driver: runs the benchmark matrix that pins down the
accuracy framework's error models (CLAUDE.md, roadmap item "Calibration study").

Each benchmark is a list of jobs (one sph_study or sph_run invocation each).

  python study/study.py --list                     show the matrix
  python study/study.py --local [--only NAME]      run the SMALL version here, one job at a time
  python study/study.py --slurm DIR [--only NAME]  write one SLURM script per job (+ submit_all.sh) for HPC
  python study/study.py --fit                      fit the error models from runs/study/*.csv (fit.py)

Sizes: --local uses coarse dials (minutes on a laptop). The HPC matrix extends
every sweep to finer dials (hours to days); fit.py uses whatever has finished.

Outputs: runs/study/<benchmark>/<job>.csv (sph_study tables) or <job>/ (sph_run
folders with stats.csv per frame), and runs/study/<benchmark>/<job>.log.
"""
import argparse
import os
import shlex
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "runs", "study")


def exe(name):
    for sub in ("build/release/core", "build/hpc/core", "build/release", "build/hpc"):
        for ext in ("", ".exe"):
            p = os.path.join(ROOT, sub, name + ext)
            if os.path.exists(p):
                return p
    return name  # on PATH


def sweep(values):
    return ",".join(str(v) for v in values)


def benchmarks(hpc):
    """name -> list of (job, tool, args, minutes_estimate_hpc). Dials: lower = finer
    (1 dial step = 10x particle volume). The local matrix stops where a laptop
    run takes a few minutes; the HPC matrix goes ~1 step finer (~10x particles)."""
    fine = [26.0, 25.6, 25.2, 24.8] + ([24.4, 24.0] if hpc else [])
    tow_dials = [25.1, 24.8] + ([24.5, 24.2, 23.9] if hpc else [])
    b = {}
    # 1. Spatial convergence in still water (hydrostatic): the spatial error
    #    model e = C (spacing / L)^p of the accuracy budget.
    b["hydrostatic"] = [
        ("dial", "sph_study",
         ["--config", "configs/hydrostatic_column.cfg", "--vary", "order_of_inacuracy=" + sweep(fine),
          "--frames", "360"], 120),
    ]
    # 2. Viscous benchmark: towed sphere drag vs the standard curve (Re = 50),
    #    resolution sweep, plus the artificial-viscosity sweep that quantifies
    #    its effect on the effective Reynolds number.
    b["viscous"] = [
        ("dial", "sph_study",
         ["--config", "configs/body_tow.cfg", "--vary", "order_of_inacuracy=" + sweep(tow_dials), "--frames", "360"],
         600),
        ("alpha", "sph_study",
         ["--config", "configs/body_tow.cfg", "--vary", "artificial_viscosity=0,0.02,0.05,0.1", "--frames", "360"]
         + (["--set", "order_of_inacuracy=24.5"] if hpc else []), 300),
        ("reynolds", "sph_study",
         ["--config", "configs/body_tow.cfg", "--vary", "dynamic_viscosity=10,2,0.5", "--frames", "360"]
         + (["--set", "order_of_inacuracy=24.5"] if hpc else []), 300),
    ]
    # 3. Dynamic benchmark: dam break, surge-front position vs time (stats.csv
    #    front_x), compared by compare_dam_break.py with the Ritter solution
    #    (upper bound) and with experimental data if study/data has it.
    b["dam_break"] = [
        (f"dial_{d}", "sph_run",
         ["--config", "configs/dam_break.cfg", "--set", f"order_of_inacuracy={d}", "--set",
          "calibrate_time_error=false", "--frames", "120", "--every", "0"], 60)
        for d in ([25.5, 25.0, 24.5] + ([24.0, 23.5] if hpc else []))
    ] + [
        (f"density_{m}", "sph_run",
         ["--config", "configs/dam_break.cfg", "--set", f"density_mode={m}", "--set", "calibrate_time_error=false",
          "--set", "order_of_inacuracy=" + ("24.0" if hpc else "25.0"), "--frames", "120", "--every", "0"], 120)
        for m in ("SUMMATION", "CONTINUITY")
    ]
    # 4. Time error per integrator (trajectory Richardson), for the dt model.
    b["time"] = [
        ("richardson", "sph_run",
         ["--config", "configs/dam_break.cfg", "--set", "calibrate_time_error=true", "--frames", "1", "--every", "0"]
         + (["--set", "order_of_inacuracy=24.5"] if hpc else []), 30),
    ]
    # 5. Adaptive resolution vs uniform at the same finest spacing.
    b["adaptive"] = [
        ("adaptive_dial", "sph_study",
         ["--config", "configs/adaptive_tank.cfg", "--vary", "order_of_inacuracy=" + sweep([26.0, 25.7, 25.4]),
          "--frames", "600"], 300),
        ("uniform_dial", "sph_study",
         ["--config", "configs/adaptive_tank.cfg", "--set", "max_refine_level=0", "--vary",
          "order_of_inacuracy=" + sweep([25.7, 25.4, 25.1, 24.8]), "--frames", "600"], 300),
    ]
    # 6. Hydrostatic body forces (buoyancy) vs resolution.
    b["bodies"] = [
        ("buoyancy_dial", "sph_study",
         ["--config", "configs/body_buoyancy.cfg", "--vary", "order_of_inacuracy=" + sweep([25.7, 25.4, 25.1]),
          "--frames", "240"], 120),
    ]
    return b


def job_command(bench, job, tool, args, threads=None, priority="low"):
    d = os.path.join(OUT, bench)
    if tool == "sph_study":
        out = ["--out", os.path.join(d, job + ".csv")]
    else:
        out = ["--out", os.path.join(d, job)]
    cmd = [exe(tool)] + args + out + ["--priority", priority]
    if threads:
        cmd += ["--threads", str(threads)]
    return cmd


def run_local(matrix, only, timeout_min):
    for bench, jobs in matrix.items():
        if only and bench != only:
            continue
        os.makedirs(os.path.join(OUT, bench), exist_ok=True)
        for job, tool, args, _ in jobs:
            cmd = job_command(bench, job, tool, args)
            log = os.path.join(OUT, bench, job + ".log")
            print(f"[{bench}/{job}] {' '.join(shlex.quote(c) for c in cmd)}", flush=True)
            t0 = time.time()
            with open(log, "w") as f:
                try:  # one job at a time, low priority, with a time limit (laptop safety)
                    r = subprocess.run(cmd, cwd=ROOT, stdout=f, stderr=subprocess.STDOUT, timeout=timeout_min * 60)
                    status = f"exit {r.returncode}"
                except subprocess.TimeoutExpired:
                    status = f"TIMEOUT after {timeout_min} min"
            print(f"    {status}, {time.time() - t0:.0f} s, log {log}", flush=True)


SLURM = """#!/bin/bash
#SBATCH --job-name=sph_{bench}_{job}
#SBATCH --time={hours:02d}:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={cpus}
#SBATCH --output={log}
# Calibration study job (generated by study/study.py). Edit partition/account here
# or pass them to sbatch, e.g. sbatch -p compute -A myproject {script}.
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OMP_PROC_BIND=close OMP_PLACES=cores
cd {root}
{cmd}
"""


def write_slurm(matrix, only, outdir, cpus):
    os.makedirs(outdir, exist_ok=True)
    scripts = []
    for bench, jobs in matrix.items():
        if only and bench != only:
            continue
        os.makedirs(os.path.join(OUT, bench), exist_ok=True)
        for job, tool, args, minutes in jobs:
            cmd = job_command(bench, job, tool, args, priority="normal")
            script = os.path.join(outdir, f"{bench}_{job}.sbatch")
            hours = max(1, int(minutes * 2 / 60) + 1)  # 2x margin over the estimate
            with open(script, "w", newline="\n") as f:
                f.write(SLURM.format(bench=bench, job=job, hours=hours, cpus=cpus,
                                     log=os.path.join(OUT, bench, job + ".log"), root=ROOT, script=script,
                                     cmd=" ".join(shlex.quote(c) for c in cmd)))
            scripts.append(script)
    with open(os.path.join(outdir, "submit_all.sh"), "w", newline="\n") as f:
        f.write("#!/bin/bash\n# Submit every study job. Add -p/-A options as your cluster needs.\n")
        for s in scripts:
            f.write(f"sbatch {shlex.quote(s)}\n")
    print(f"wrote {len(scripts)} job scripts and submit_all.sh to {outdir}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--local", action="store_true")
    ap.add_argument("--slurm", metavar="DIR")
    ap.add_argument("--fit", action="store_true")
    ap.add_argument("--only", metavar="BENCHMARK")
    ap.add_argument("--timeout", type=int, default=30, help="local: minutes per job (default 30)")
    ap.add_argument("--cpus", type=int, default=32, help="slurm: cores per job (default 32)")
    a = ap.parse_args()
    if a.list:
        for hpc in (False, True):
            print("== " + ("HPC" if hpc else "local") + " matrix")
            for bench, jobs in benchmarks(hpc).items():
                for job, tool, args, minutes in jobs:
                    print(f"  {bench:12s} {job:22s} {tool:9s} ~{minutes} min (HPC)  {' '.join(args)}")
    elif a.local:
        run_local(benchmarks(False), a.only, a.timeout)
    elif a.slurm:
        write_slurm(benchmarks(True), a.only, a.slurm, a.cpus)
    elif a.fit:
        sys.exit(subprocess.call([sys.executable, os.path.join(ROOT, "study", "fit.py")]))
    else:
        ap.print_help()


if __name__ == "__main__":
    main()
