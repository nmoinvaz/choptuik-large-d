#!/usr/bin/env python3
"""#1153: step down in D at one M with the quadratic predictor, one pilot.py solve per D (the M 384 track).

    python3 chain_q.py RAW_REPO OUT_FOLDER Z1.npz Z2.npz Z3.npz D [D ...] [--threads 8] [--k3 7.54e5] [--tag q384]
                       [--feeder_tol 1e-12] [--A_last 2.5e-3] [--refs DIR] [--dry]

RAW_REPO is a checkout of the raw-data repository and OUT_FOLDER a task folder in it (I1153-<machine>/...), where everything is
written. Z1, Z2, Z3 are converged states of the same M, the nearest D first; each D in the ladder starts at the parabola through
the last three states (pilot.py --prev --prev2), with Delta0 from the M 512 series (series_at.py, whose control must pass). Per D:

- the predicted start |F| is K3 |(D - D1)(D - D2)(D - D3)|, written to OUT_FOLDER/p5q_predictions.csv before the run, with K3
  the last measured one (--k3 for the first step); the measured start |F| and its K3 are written beside it afterwards;
- the solve runs the stop rules of the M 320 track: --start_max 0.4 (a start in 0.1-0.4 is logged as such), at most 3 calls to
  |F| < 1e-3 with every call cutting |F| by 2x, and --tol (--feeder_tol, 1e-12) on every D but the last (a feeder state: it
  only feeds the next predictor, no replan);
- the last D converges to 1e-28 and is replanned once (pilot.py --replan, tag <tag>r);
- --A_last gives the last D a chart of another A: Z1 is first replanned onto it (--replan --it_max 0, no Newton call, tag <tag>a),
  and the solve and the final replan take --A too (pilot.py takes A from its command line, not from the state). The A of each
  result is read back from its json and the chain stops if it is not A_last;
- --refs is the checkout that holds the series and its predictions file (default RAW_REPO).
The chain stops at the first solve that does not end converged (OUT_FOLDER/chain_stopped.txt) and is restarted by running the
same command again: a finished D is skipped and an interrupted solve resumes from its checkpoint. --dry prints each step's
prediction and commands and runs nothing.
"""
import csv
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HP)
import lowD_dd  # noqa: E402
from hpkernel.driver import load  # noqa: E402

COLS = ["D", "nodes", "K3", "P3", "predicted_F", "measured_F", "note"]
SERIES = "I1067-dh610/series_D3.0475_M512_N12.npz"
PRED = "I1153-mac/p3/pilot_predictions.csv"


def log(msg):
    print(f"{time.strftime('%H:%M:%S', time.gmtime())} UTC {msg}", flush=True)


def p3(D, nodes):
    r = 1.0
    for n in nodes:
        r *= D - n
    return abs(r)


def read_rows(path):
    return list(csv.DictReader(open(path))) if os.path.exists(path) else []


def write_rows(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, COLS)
        w.writeheader()
        w.writerows(rows)


def run(cmd, dry):
    log("$ " + " ".join(cmd))
    return 0 if dry else subprocess.run(cmd, cwd=HP).returncode


def main():
    argv = sys.argv[1:]
    dry = "--dry" in argv
    opt = {"--threads": "8", "--k3": "7.54e5", "--tag": "q384", "--feeder_tol": "1e-12", "--A_last": "", "--refs": ""}
    args = []
    i = 0
    while i < len(argv):
        if argv[i] in opt:
            opt[argv[i]] = argv[i + 1]
            i += 2
        else:
            if argv[i] != "--dry":
                args.append(argv[i])
            i += 1
    raw = os.path.abspath(args[0])
    out = os.path.join(raw, args[1])
    refs = os.path.abspath(opt["--refs"] or raw)
    states, ladder = [os.path.abspath(a) for a in args[2:5]], args[5:]
    if not ladder:
        raise SystemExit(__doc__)
    tag, threads, k3, A_last = opt["--tag"], opt["--threads"], float(opt["--k3"]), opt["--A_last"]
    if not dry:
        os.makedirs(out, exist_ok=True)
    csv_path = os.path.join(out, "p5q_predictions.csv")
    Ds = [float(load(s)[2]["D"]) for s in states]
    M = int(load(states[0])[2]["M"])
    py = sys.executable
    for n, D in enumerate(ladder):
        last = n == len(ladder) - 1
        dn = lowD_dd.dname(float(D))
        nodes = ";".join(f"{x:g}" for x in Ds[:3])
        P = p3(float(D), Ds[:3])
        rows = read_rows(csv_path)
        row = next((r for r in rows if r["D"] == D and r["nodes"] == nodes), None)
        if row is None:  # the prediction is on disk before the solve starts
            row = dict(D=D, nodes=nodes, K3=f"{k3:.3g}", P3=f"{P:.6e}", predicted_F=f"{k3 * P:.4g}", measured_F="",
                       note=f"written {time.strftime('%d %b %H:%M', time.gmtime())} UTC before the run"
                            + (f"; last step at A {A_last}" if last and A_last else ""))
            if not dry:
                write_rows(csv_path, rows + [row])
        log(f"D {D} from {nodes}: P3 {P:.4e}, predicted start |F| {row['predicted_F']} (K3 {row['K3']})")
        done = os.path.join(out, f"{tag}_done_D{D}.txt")
        z1, z2, z3 = states[:3]
        series = subprocess.run([py, "-I", os.path.join(HERE, "series_at.py"), os.path.join(refs, SERIES),
                                 os.path.join(refs, PRED), D], capture_output=True, text=True)
        if series.returncode:
            print(series.stdout + series.stderr)
            return stop(out, f"series_at control failed at D {D}", dry)
        D0 = next(ln.split()[5] for ln in series.stdout.splitlines() if ln.startswith("D "))
        chart_A = last and A_last
        if chart_A and not os.path.exists(done):  # Z1's plan onto the chart of the last step
            za = os.path.join(out, f"{tag}a_D{lowD_dd.dname(Ds[0])}_M{M}")
            if not os.path.exists(za + ".json"):
                run([py, os.path.join(HERE, "pilot.py"), z1, out, "--replan", "--it_max", "0", "--A", A_last, "--tag", tag + "a",
                     "--threads", threads], dry)  # rc 1: it_max, the state is not a solution of the new chart
            if not dry:
                if not os.path.exists(za + ".json") or abs(json.load(open(za + ".json"))["A"] - float(A_last)) > 1e-15:
                    return stop(out, f"D {D}: the replan of Z1 onto A {A_last} did not write {za}.json at that A", dry)
                z1 = za + ".npz" if os.path.exists(za + ".npz") else za + "_fail.npz"
            else:
                z1 = za + "_fail.npz"
        cmd = [py, os.path.join(HERE, "pilot.py"), z1, out, "--D", D, "--Delta0", D0, "--prev", z2, "--prev2", z3, "--it_max", "12",
               "--tag", tag, "--threads", threads, "--start_max", "0.4", "--min_cut", "2", "--gate_calls", "3", "--gate_F", "1e-3"]
        if not last:
            cmd += ["--tol", opt["--feeder_tol"]]
        if chart_A:
            cmd += ["--A", A_last]
        if not os.path.exists(done):
            rc = run(cmd, dry)
        else:
            log(f"D {D} was finished ({done}), skipped")
            rc = 0
        res = {}
        base = os.path.join(out, f"{tag}_D{dn}_M{M}")
        if not dry:
            res = json.load(open(base + ".json"))
        if rc or (not dry and not res.get("converged")):
            return stop(out, f"D {D}: pilot.py rc {rc}, reason {res.get('reason')}", dry)
        if chart_A and not dry and abs(res["A"] - float(A_last)) > 1e-15:
            return stop(out, f"D {D}: the solve ran at A {res['A']}, not {A_last}", dry)
        if not dry and not os.path.exists(done):
            F0 = res["F_start"]
            kmeas = F0 / P
            note = f"measured {F0:.4g}, K3 {kmeas:.3g} (predicted {row['predicted_F']}, ratio {F0 / float(row['predicted_F']):.2f})"
            if 0.1 <= F0 < 0.4:
                note += "; in 0.1-0.4, so start_max 0.4 was used"
            row.update(measured_F=f"{F0:.4g}", note=f"{row['note']}; {note}")
            write_rows(csv_path, [r if not (r["D"] == D and r["nodes"] == nodes) else row for r in read_rows(csv_path)])
            log(note)
            k3 = kmeas
            open(done, "w").write(f"D {D} converged at M {res['M']}, reason {res['reason']}, Delta {res['Delta_str']}\n")
        new = base + ".npz"
        if last:
            rc = run([py, os.path.join(HERE, "pilot.py"), new, out, "--replan", "--tag", tag + "r", "--threads", threads]
                     + (["--A", A_last] if chart_A else []), dry)
            if rc:
                return stop(out, f"D {D}: the replan ended rc {rc}", dry)
            new = os.path.join(out, f"{tag}r_D{dn}_M{M}.npz")
            if chart_A and not dry:
                A_rep = json.load(open(new[:-4] + ".json"))["A"]
                if abs(A_rep - float(A_last)) > 1e-15:
                    return stop(out, f"D {D}: the final replan ran at A {A_rep}, not {A_last}", dry)
        states, Ds = [new] + states[:2], [float(D)] + Ds[:2]
    log(f"ladder {' '.join(ladder)} converged")
    return 0


def stop(out, why, dry):
    log("STOP: " + why)
    if not dry:
        open(os.path.join(out, "chain_stopped.txt"), "w").write(f"{why} ({time.strftime('%Y-%m-%d %H:%M', time.gmtime())} UTC)\n")
    return 1


if __name__ == "__main__":
    sys.exit(main())
