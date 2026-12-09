#!/usr/bin/env python3
"""Fit a vehicle's hydrodynamic coefficients (Fossen model, core/include/sph/vehicle.hpp)
from towed SPH runs of its hull.

  python study/fit_vehicle.py --run   [options]   # tow runs (one at a time, time-limited) + fit
  python study/fit_vehicle.py         [options]   # fit only, from runs/vehicle/
  python study/fit_vehicle.py --slurm DIR         # write SLURM scripts for the tow runs (HPC sizes)

Hull: a cylinder along x (the tube design), --radius and --half-length [m].
For each axis in --axes (x = surge, z = sway, y = heave) and each speed in --speeds,
the hull is towed (PRESCRIBED, smooth ramp) through configs/vehicle_tow_tank.cfg:
  - steady phase:  F = -(d_l U + d_q U |U|)            -> linear / quadratic damping
  - ramp phase:    F = -(m_a a + d_l v + d_q v |v|)    -> added mass m_a
Rotational DOFs: with --spins (roll, yaw, pitch) the hull is spun in place
(PRESCRIBED angular_velocity) at each rate in --rates [rad/s]; the torque gives
the rotational damping and added inertia the same way. DOFs not run are
estimated from slender-body theory and marked as such.

Output: vehicle config lines to paste into a vehicle file (see vehicle.hpp).
Limits: at real water viscosity the boundary layer is far below SPH resolution,
so friction drag is not resolved (form drag is); see CLAUDE.md "Solid bodies".
"""
import argparse
import csv
import math
import os
import shlex
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "runs", "vehicle")
TANK = "configs/vehicle_tow_tank.cfg"
AXIS = {"x": (1, 0, 0), "y": (0, 1, 0), "z": (0, 0, 1)}
DOF = {"x": 0, "y": 1, "z": 2}  # body frame: x surge, y heave, z sway
SPIN = {"roll": (0, 3), "yaw": (1, 4), "pitch": (2, 5)}  # world axis index, DOF index


def exe(name):
    for sub in ("build/release/core", "build/hpc/core"):
        for ext in ("", ".exe"):
            p = os.path.join(ROOT, sub, name + ext)
            if os.path.exists(p):
                return p
    return name


def run_cmd(a, axis, U):
    d = AXIS[axis]
    v = ",".join(str(U * c) for c in d)
    # Start 0.8 m from the upstream end for x tows, centred otherwise.
    start = -1.2 if axis == "x" else 0.0
    body = (f"hull cylinder {start} 0 0 {a.radius} {a.half_length} axis=x motion=PRESCRIBED "
            f"velocity={v} ramp={a.ramp}")
    travel = 2.2 if axis == "x" else 0.25
    frames = int(60 * min(a.duration, a.ramp + travel / max(U, 1e-6)))
    out = os.path.join(OUT, f"{axis}_{U:g}")
    cmd = [exe("sph_run"), "--config", TANK, "--set", "body=" + body, "--set", f"body_stats_start={a.ramp + 0.3}",
           "--frames", str(frames), "--every", "0", "--out", out, "--priority", "low"]
    if a.dial:
        cmd += ["--set", f"order_of_inacuracy={a.dial}"]
    return cmd, out


def spin_cmd(a, name, rate):
    ax, _ = SPIN[name]
    w = [0.0, 0.0, 0.0]
    w[ax] = rate
    body = (f"hull cylinder 0 0 0 {a.radius} {a.half_length} axis=x motion=PRESCRIBED velocity=0,0,0 "
            f"angular_velocity={w[0]},{w[1]},{w[2]} ramp={a.ramp}")
    # Up to a quarter turn after the ramp (the hull must stay inside the tank).
    frames = int(60 * min(a.duration, a.ramp + 1.2 / max(rate, 1e-6)))
    out = os.path.join(OUT, f"{name}_{rate:g}")
    cmd = [exe("sph_run"), "--config", TANK, "--set", "body=" + body, "--set", f"body_stats_start={a.ramp + 0.3}",
           "--frames", str(frames), "--every", "0", "--out", out, "--priority", "low"]
    if a.dial:
        cmd += ["--set", f"order_of_inacuracy={a.dial}"]
    return cmd, out


def fit_spin(a, name):
    ax, _ = SPIN[name]
    c = "xyz"[ax]
    steady, ramp = [], []
    for rate in a.rates:
        path = os.path.join(OUT, f"{name}_{rate:g}", "bodies.csv")
        if not os.path.exists(path):
            continue
        rows = read_bodies(path)
        for r0, r1 in zip(rows, rows[1:]):
            w = r1["w" + c]
            alpha = (r1["w" + c] - r0["w" + c]) / max(r1["time"] - r0["time"], 1e-12)
            T = r1["t" + c]
            if r1["time"] > a.ramp + 0.3:
                steady.append((w, T))
            elif 0.15 * a.ramp < r1["time"] < 0.85 * a.ramp:
                ramp.append((w, alpha, T))
    if len(steady) < 2:
        return None
    sol = lsq([[w, w * abs(w)] for w, _ in steady], [-T for _, T in steady])
    if not sol:
        return None
    dl, dq = max(sol[0], 0.0), max(sol[1], 0.0)
    ia = None
    if len(ramp) >= 3:
        num = sum(al * (-T - dl * w - dq * w * abs(w)) for w, al, T in ramp)
        den = sum(al * al for _, al, _ in ramp)
        if den > 0:
            ia = max(num / den, 0.0)
    return dl, dq, ia, len(steady), len(ramp)


def read_bodies(path):
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f):
            rows.append({k: (float(v) if k != "body" else v) for k, v in r.items()})
    return rows


def lsq(A, b):
    """Least squares for a tiny system (normal equations)."""
    n = len(A[0])
    M = [[sum(r[i] * r[j] for r in A) for j in range(n)] for i in range(n)]
    y = [sum(r[i] * bb for r, bb in zip(A, b)) for i in range(n)]
    for i in range(n):  # Gauss-Jordan
        p = max(range(i, n), key=lambda k: abs(M[k][i]))
        M[i], M[p] = M[p], M[i]
        y[i], y[p] = y[p], y[i]
        if abs(M[i][i]) < 1e-300:
            return None
        for k in range(n):
            if k != i:
                f = M[k][i] / M[i][i]
                M[k] = [mk - f * mi for mk, mi in zip(M[k], M[i])]
                y[k] -= f * y[i]
    return [y[i] / M[i][i] for i in range(n)]


def fit_axis(a, axis):
    k = DOF[axis]
    comp = "xyz"[k]
    steady, ramp = [], []
    for U in a.speeds:
        path = os.path.join(OUT, f"{axis}_{U:g}", "bodies.csv")
        if not os.path.exists(path):
            continue
        rows = read_bodies(path)
        for r in rows:
            F = r["fp" + comp] + r["fv" + comp]
            v = r["v" + comp]
            acc = r["a" + comp]
            if r["time"] > a.ramp + 0.3:
                steady.append((v, F))
            elif 0.15 * a.ramp < r["time"] < 0.85 * a.ramp:
                ramp.append((v, acc, F))
    if len(steady) < 2:
        return None
    # Steady: -F = d_l v + d_q v|v|
    sol = lsq([[v, v * abs(v)] for v, _ in steady], [-F for _, F in steady])
    if not sol:
        return None
    dl, dq = max(sol[0], 0.0), max(sol[1], 0.0)
    ma = None
    if len(ramp) >= 3:
        num = sum(acc * (-F - dl * v - dq * v * abs(v)) for v, acc, F in ramp)
        den = sum(acc * acc for _, acc, _ in ramp)
        if den > 0:
            ma = max(num / den, 0.0)
    return dl, dq, ma, len(steady), len(ramp)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--radius", type=float, default=0.1)
    ap.add_argument("--half-length", type=float, default=0.6)
    ap.add_argument("--speeds", type=lambda s: [float(x) for x in s.split(",")], default=[0.1, 0.2, 0.4])
    ap.add_argument("--axes", default="x,z")
    ap.add_argument("--spins", default="yaw,pitch", help="rotational tests: roll,yaw,pitch (empty = none)")
    ap.add_argument("--rates", type=lambda s: [float(x) for x in s.split(",")], default=[0.3, 0.6, 1.2])
    ap.add_argument("--ramp", type=float, default=1.0)
    ap.add_argument("--duration", type=float, default=8.0)
    ap.add_argument("--dial", type=float, default=None, help="override order_of_inacuracy")
    ap.add_argument("--ittc", type=float, default=None, metavar="U",
                    help="add ITTC-1957 skin friction (evaluated at speed U m/s) to the surge quadratic damping")
    ap.add_argument("--nu", type=float, default=1.0e-6, help="kinematic viscosity for --ittc (fresh water 20 C: 1.0e-6)")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--timeout", type=int, default=40, help="minutes per local run")
    ap.add_argument("--slurm", metavar="DIR")
    a = ap.parse_args()
    axes = [x for x in a.axes.split(",") if x]
    spins = [x for x in a.spins.split(",") if x]
    jobs = [(f"{ax}", U, run_cmd(a, ax, U)) for ax in axes for U in a.speeds] + \
           [(f"{sp}", w, spin_cmd(a, sp, w)) for sp in spins for w in a.rates]

    if a.slurm:
        os.makedirs(a.slurm, exist_ok=True)
        with open(os.path.join(a.slurm, "submit_vehicle.sh"), "w", newline="\n") as sub:
            for axis, U, (cmd, out) in jobs:
                if True:
                    cmd[cmd.index("low")] = "normal"
                    s = os.path.join(a.slurm, f"vehicle_{axis}_{U:g}.sbatch")
                    with open(s, "w", newline="\n") as f:
                        f.write("#!/bin/bash\n#SBATCH --job-name=vehicle_tow\n#SBATCH --time=08:00:00\n"
                                "#SBATCH --cpus-per-task=32\n#SBATCH --output=" + out + ".log\n"
                                "export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK\ncd " + ROOT + "\n"
                                + " ".join(shlex.quote(c) for c in cmd) + "\n")
                    sub.write(f"sbatch {shlex.quote(s)}\n")
        print(f"wrote tow jobs to {a.slurm} (submit_vehicle.sh)")
        return

    if a.run:
        os.makedirs(OUT, exist_ok=True)
        for axis, U, (cmd, out) in jobs:
            if True:
                print(f"[{axis} {U}] " + " ".join(shlex.quote(c) for c in cmd), flush=True)
                try:
                    with open(out + ".log", "w") as log:
                        subprocess.run(cmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, timeout=a.timeout * 60)
                except subprocess.TimeoutExpired:
                    print("    TIMEOUT", flush=True)

    L = 2 * a.half_length
    r = a.radius
    vol = math.pi * r * r * L
    rho = 1000.0
    added = [0.0] * 6
    lin = [0.0] * 6
    quad = [0.0] * 6
    measured = set()
    for axis in axes:
        res = fit_axis(a, axis)
        if not res:
            print(f"# {axis}: no tow data in {OUT}")
            continue
        dl, dq, ma, ns, nr = res
        k = DOF[axis]
        lin[k], quad[k] = dl, dq
        if ma is not None:
            added[k] = ma
        measured.add(k)
        print(f"# {axis}: d_l {dl:.4g}, d_q {dq:.4g}, added mass {ma if ma is not None else float('nan'):.4g} kg"
              f"  ({ns} steady / {nr} ramp samples)")
    for sp in spins:
        res = fit_spin(a, sp)
        if not res:
            print(f"# {sp}: no spin data in {OUT}")
            continue
        dl, dq, ia, ns, nr = res
        k = SPIN[sp][1]
        lin[k], quad[k] = dl, dq
        if ia is not None:
            added[k] = ia
        measured.add(k)
        print(f"# {sp}: d_l {dl:.4g}, d_q {dq:.4g}, added inertia {ia if ia is not None else float('nan'):.4g} kg m^2"
              f"  ({ns} steady / {nr} ramp samples)")
    # Slender-body estimates for what was not towed or spun.
    est = {1: rho * vol, 2: rho * vol, 0: 0.1 * rho * vol}  # heave/sway ~ displaced mass, surge ~10%
    for k, v in est.items():
        if k not in measured:
            added[k] = v
    # Rotational: pitch/yaw added inertia ~ rho pi r^2 L^3 / 12 (slender body), roll ~ 0;
    # damping from the sway coefficients integrated over the length (strip theory).
    if not lin[1] and lin[2]:
        lin[1], quad[1] = lin[2], quad[2]  # axisymmetric hull: heave = sway
    if not lin[2] and lin[1]:
        lin[2], quad[2] = lin[1], quad[1]
    for kr, kt in ((4, 2), (5, 1)):  # yaw (about y) <- sway (z); pitch (about z) <- heave (y)
        if kr not in measured:
            added[kr] = rho * math.pi * r * r * L ** 3 / 12
            lin[kr] = lin[kt] * L * L / 12 if lin[kt] else 0.0
            quad[kr] = quad[kt] * L ** 3 / 32 if quad[kt] else 0.0
    if not lin[4] and lin[5]:
        lin[4], quad[4], added[4] = lin[5], quad[5], added[5]  # axisymmetric: yaw = pitch
    if not lin[5] and lin[4]:
        lin[5], quad[5], added[5] = lin[4], quad[4], added[4]
    if 3 not in measured:
        lin[3] = 0.1 * lin[4]
        quad[3] = 0.1 * quad[4]
    if a.ittc:
        # SPH can't resolve the boundary layer at vehicle Reynolds numbers, so the
        # towed surge drag is form drag only. ITTC-1957 friction line:
        # Cf = 0.075 / (log10 Re - 2)^2, F = 1/2 rho U^2 S Cf  ->  d_q += 1/2 rho S Cf.
        re_l = a.ittc * L / a.nu
        cf = 0.075 / (math.log10(re_l) - 2) ** 2
        S = 2 * math.pi * r * L + 2 * math.pi * r * r  # wetted area of the cylinder
        extra = 0.5 * rho * S * cf
        quad[0] += extra
        print(f"# ITTC-1957 skin friction at {a.ittc} m/s: Re {re_l:.3g}, Cf {cf:.4g}, wetted area {S:.4g} m^2"
              f" -> surge d_q += {extra:.4g}")
    names = ["surge", "heave", "sway", "roll", "yaw", "pitch"]
    print(f"# vehicle coefficients (hull r {r} m, L {L} m). Measured: "
          + ", ".join(names[k] for k in sorted(measured)) + "; the rest are slender-body ESTIMATES")
    print(f"volume = {vol:.6g}")
    print("added_mass = " + " ".join(f"{v:.5g}" for v in added))
    print("linear_damping = " + " ".join(f"{v:.5g}" for v in lin))
    print("quadratic_damping = " + " ".join(f"{v:.5g}" for v in quad))


if __name__ == "__main__":
    main()
