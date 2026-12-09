#!/usr/bin/env python3
"""Fit the accuracy framework's error models from the study results in
runs/study/ (written by study.py), and print config lines to paste into the
configs (or a shared calibration.cfg).

  python study/fit.py

Uses whatever has finished; missing benchmarks are skipped.
"""
import csv
import glob
import math
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "runs", "study")
DATA = os.path.join(ROOT, "study", "data")


def read_cfg(path):
    vals = {}
    with open(os.path.join(ROOT, path)) as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if "=" in line:
                k, v = line.split("=", 1)
                vals.setdefault(k.strip(), v.strip())
    return vals


def vec(s):
    return [float(x) for x in s.replace(",", " ").split()]


def read_study(path):
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f):
            rows.append(r)
    return rows


def lsq_loglog(xs, ys):
    """Fit log y = log C + p log x. Returns (C, p) or None."""
    pts = [(math.log(x), math.log(abs(y))) for x, y in zip(xs, ys) if x > 0 and y != 0]
    if len(pts) < 2:
        return None
    n = len(pts)
    mx = sum(p[0] for p in pts) / n
    my = sum(p[1] for p in pts) / n
    sxx = sum((p[0] - mx) ** 2 for p in pts)
    if sxx == 0:
        return None
    p = sum((a - mx) * (b - my) for a, b in pts) / sxx
    return math.exp(my - p * mx), p


def clift_gauvin(re):
    """Standard sphere drag curve (Clift & Gauvin 1970), valid Re < 3e5."""
    return 24 / re * (1 + 0.15 * re ** 0.687) + 0.42 / (1 + 42500 * re ** -1.16)


def hydrostatic():
    path = os.path.join(OUT, "hydrostatic", "dial.csv")
    if not os.path.exists(path):
        return
    cfg = read_cfg("configs/hydrostatic_column.cfg")
    L = min(vec(cfg["fluid_dim"])[1], vec(cfg["boundary_dim"])[1])
    rows = [r for r in read_study(path) if r["relative_error"] not in ("", "nan")]
    by_run = {}
    for r in rows:
        by_run.setdefault(float(r["spacing"]), []).append(float(r["relative_error"]))
    xs, ys = [], []
    print("== hydrostatic: spatial error (RMS of probe relative errors) vs spacing / L")
    for s in sorted(by_run, reverse=True):
        e = math.sqrt(sum(v * v for v in by_run[s]) / len(by_run[s]))
        xs.append(s / L)
        ys.append(e)
        print(f"   spacing {s:.4g} m  (s/L {s / L:.4f})  error {100 * e:.3f}%")
    fit = lsq_loglog(xs, ys)
    if fit:
        C, p = fit
        print(f"   fit e = {C:.4g} (s/L)^{p:.3f}")
        print(f"   config: error_spatial_coeff = {C:.6g}\n           error_spatial_order = {p:.4g}")


def viscous():
    d = os.path.join(OUT, "viscous")
    for name in ("dial", "alpha", "reynolds"):
        path = os.path.join(d, name + ".csv")
        if not os.path.exists(path):
            continue
        rows = [r for r in read_study(path) if r["probe"].startswith("Cd:")]
        print(f"== viscous/{name}: towed-sphere drag coefficient")
        cds = []
        for r in rows:
            cd = float(r["mean"])
            ref = float(r["reference"]) if r["reference"] not in ("", "nan") else None
            line = f"   {name}={r['value']:<8} spacing {float(r['spacing']):.4g} m  Cd {cd:.4g}"
            if name == "reynolds":
                re_num = 1000 * 0.2 * 0.5 / float(r["value"])  # body_tow.cfg: rho 1000, U 0.2, D 0.5
                line += f"  Re {re_num:.4g}  standard curve {clift_gauvin(re_num):.4g}"
            elif ref:
                line += f"  ref {ref:.4g}  error {100 * (cd / ref - 1):+.1f}%"
            print(line)
            cds.append((float(r["spacing"]), cd))
        if name == "dial" and len(cds) >= 3:
            (s1, c1), (s2, c2), (s3, c3) = cds[-3:]
            if (c1 - c2) * (c2 - c3) > 0 and s1 / s2 > 1:
                r = s1 / s2
                p = math.log(abs(c1 - c2) / abs(c2 - c3)) / math.log(r)
                ext = c3 + (c3 - c2) / (r ** p - 1)
                print(f"   observed order {p:.2f}, Richardson-extrapolated Cd {ext:.4g}"
                      f" (blockage 10% still included)")


def dam_break():
    runs = sorted(glob.glob(os.path.join(OUT, "dam_break", "*", "stats.csv")))
    if not runs:
        return
    cfg = read_cfg("configs/dam_break.cfg")
    fd, fp = vec(cfg["fluid_dim"]), vec(cfg["fluid_pos"])
    g = float(cfg.get("gravConstant", 9.81))
    a, H = fd[0], fd[1]
    x_wall = fp[0] - a / 2  # column against the left wall
    exp = None
    n2 = H / a  # Martin & Moyce's aspect ratio n^2 = height / width
    exp_path = os.path.join(DATA, f"martin_moyce_1952_n{n2:g}.csv")
    if os.path.exists(exp_path):
        with open(exp_path) as f:
            exp = [(float(r["T"]), float(r["Z"])) for r in csv.DictReader(f)]
    print(f"== dam break: surge front Z = (x_front - wall)/a vs T = t sqrt(2 g / a)  (a {a} m, H {H} m)")
    print("   Ritter (inviscid shallow water, upper bound): Z = 1 + 2 sqrt(g H) t / a")
    if not exp:
        print(f"   no experimental data: put digitized Martin & Moyce (1952) n^2={n2:g} data in {exp_path} (columns T,Z)")
    Ts = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
    print("   run" + "".join(f"  T={t:<5}" for t in Ts))
    rt = "".join(f"  {1 + 2 * math.sqrt(g * H) * (t / math.sqrt(2 * g / a)) / a:<7.3f}" for t in Ts)
    print(f"   {'Ritter':<20}{rt}")
    if exp:
        def interp(T):
            for (t0, z0), (t1, z1) in zip(exp, exp[1:]):
                if t0 <= T <= t1:
                    return z0 + (z1 - z0) * (T - t0) / (t1 - t0)
            return float("nan")
        print(f"   {'experiment':<20}" + "".join(f"  {interp(t):<7.3f}" for t in Ts))
    for path in runs:
        name = os.path.basename(os.path.dirname(path))
        with open(path) as f:
            rows = [(float(r["time"]), float(r["front_x"])) for r in csv.DictReader(f) if r.get("front_x")]
        if not rows:
            continue

        def z_at(T):
            t = T / math.sqrt(2 * g / a)
            for (t0, x0), (t1, x1) in zip(rows, rows[1:]):
                if t0 <= t <= t1:
                    return (x0 + (x1 - x0) * (t - t0) / (t1 - t0) - x_wall) / a
            return float("nan")
        print(f"   {name:<20}" + "".join(f"  {z_at(t):<7.3f}" for t in Ts))


def time_error():
    log = os.path.join(OUT, "time", "richardson.log")
    if not os.path.exists(log):
        return
    print("== time error (trajectory Richardson)")
    with open(log) as f:
        for line in f:
            if "observed order" in line or "unresolved" in line:
                print("   " + line.strip())
            m = re.search(r"config: (.*)", line)
            if m:
                print("   config: " + m.group(1).replace("  ", "\n           "))


def summaries(bench):
    for path in sorted(glob.glob(os.path.join(OUT, bench, "*.csv"))):
        rows = read_study(path)
        print(f"== {bench}/{os.path.basename(path)}")
        for r in rows:
            rel = r["relative_error"]
            rel = f"{100 * float(rel):+.2f}%" if rel not in ("", "nan") else ""
            print(f"   {r['probe']:<18} value {r['value']:<8} spacing {float(r['spacing']):.4g}  mean {float(r['mean']):.6g} {rel}"
                  f"  order {r['observed_order']}")


if __name__ == "__main__":
    if not os.path.isdir(OUT):
        print(f"no results in {OUT}: run study.py --local or the HPC jobs first")
    hydrostatic()
    viscous()
    dam_break()
    time_error()
    summaries("adaptive")
    summaries("bodies")
