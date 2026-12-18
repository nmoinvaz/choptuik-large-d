"""The predicted end that form_s.py release_ls prints at each outer's start (release_ls_eta, release_ls_eta_note),
replayed over stored release_ls logs.

    python3 rls_eta_check.py RAW [--mutate=old|flip|eager] [--verbose]

RAW is a clone of the raw-data repository (git clone https://github.com/nmoinvaz/choptuik-large-d-raw) with the folders
of the two logs below. Each log is read as the run printed it: an outer starts at its "starts" line, its target step ends
at the "(T s)" of the "target |F|, harmonic-k step" line, and a full outer step at the "(S s)" of the "->" line; an outer
with no "->" line ended after its target step (released, or stopped at a Delta floor). The replay keeps the last target
and full step seconds by Jacobian mode, and each harmonic's last residual, as release_ls does.

Pass, fixed before the first run (--tol is the run's own):
  - the replayed old price (the last full step of the mode) is the "predicted end" seconds each log printed, at every
    outer that has one;
  - I1098-mm5/ladder/D50000/kstar_r (--tol 1e-62, tools/kstar_stage.sh), h15 outer 1, which follows an outer that left
    |F| 2.62e-78: rule "target", seconds within 10% of the 9105 s it took;
  - I1098-mm5/ladder/D3214/tail (--tol 1e-48, which its "is below --tol" lines bracket between 3.64e-49 and 4.63e-43),
    h13 outer 1, which follows an outer that left |F| 4.63e-43, above --tol: rule "above", within 10% of the 2005 s it
    took; h13 outer 2 and h15 outer 1, which follow outers within --tol and were released after their target steps:
    rule "target", within 10% of the 647 s and 648 s they took;
  - the printed line of each of these four has the end to the minute, the seconds, and the rule's words;
  - at every outer with no previous residual (a harmonic's first) that has a price, the line forms and names the first
    outer of the harmonic (the note once formed every rule's text and failed there on a later harmonic).
Controls, each of which must fail those criteria: --mutate=old prices every outer as the last full step (the rule the logs
were printed with), --mutate=flip takes the other rule where the previous residual is within --tol and where it is above.
--mutate=eager forms every rule's text before choosing one, as the note did before (must fail at a later harmonic's
first outer). The run with no option runs the check and the three controls, and exits 1 unless the check passes and
each control fires."""
import os
import re
import sys
import time

import form_s

TOL = {"I1098-mm5/ladder/D50000/kstar_r": 1e-62, "I1098-mm5/ladder/D3214/tail": 1e-48}
# (log, harmonic, outer, rule): the outers whose price is checked, each against the seconds it took
CASES = [("I1098-mm5/ladder/D50000/kstar_r", 15, 1, "target"), ("I1098-mm5/ladder/D3214/tail", 13, 1, "above"),
         ("I1098-mm5/ladder/D3214/tail", 13, 2, "target"), ("I1098-mm5/ladder/D3214/tail", 15, 1, "target")]
REL = 0.10


def replay(path):
    """The outers of a release_ls log, each with the pricing state it started in."""
    outs, tgt_s, step_s, prev_F, cur, day = [], {}, {}, None, None, 0
    for ln in open(path):
        m = re.match(r"\s+h(\d+) outer (\d+) \((\w+) Jacobian\) starts (\d+):(\d+):(\d+) UTC"
                     r"(?:, predicted end \S+ UTC \((\d+) s)?", ln)
        if m:
            k, o, jac = int(m[1]), int(m[2]), m[3]
            t = 3600 * int(m[4]) + 60 * int(m[5]) + int(m[6])
            if outs and t + 86400 * day < outs[-1]["t0"]:
                day += 1
            cur = dict(k=k, o=o, jac=jac, t0=t + 86400 * day, prev_F=prev_F if o else None, tgt_s=tgt_s.get(jac),
                       full_s=step_s.get(jac), logged=int(m[7]) if m[7] else None, T=None, S=None)
            outs.append(cur)
            continue
        m = re.match(r"\s+h(\d+) outer (\d+): target \|F\| [\d.e+-]+, harmonic-\d+ step [\d.e+-]+ \((\d+) s\)$", ln)
        if m and cur and (int(m[1]), int(m[2])) == (cur["k"], cur["o"]):
            cur["T"] = tgt_s[cur["jac"]] = int(m[3])
            continue
        m = re.match(r"\s+h(\d+) outer (\d+): target \|F\| [\d.e+-]+ -> ([\d.e+-]+), .*\(([\d.]+) s\)$", ln)
        if m and cur and (int(m[1]), int(m[2])) == (cur["k"], cur["o"]):
            cur["S"] = step_s[cur["jac"]] = float(m[4])
            prev_F = float(m[3])
    return outs


def run(raw, mutate=None, verbose=False):
    """The failed criteria, with the pricing rule of form_s replaced when mutate names one."""
    real = form_s.release_ls_eta

    def old(prev_F, tol, tgt_s, full_s):
        return full_s, "first" if prev_F is None else "above"

    def flip(prev_F, tol, tgt_s, full_s):
        return real(prev_F, tol if prev_F is None else 0.0 if prev_F <= tol else float("inf"), tgt_s, full_s)

    real_note = form_s.release_ls_eta_note

    def eager(t0, jac, prev_F, tol, tgt_s, full_s):  # the note as it was before: every rule's text formed first
        est, rule = form_s.release_ls_eta(prev_F, tol, tgt_s, full_s)
        if not est:
            return ""

        def end(sec):
            return time.strftime("%H:%M", time.gmtime(t0 + sec))

        why = {"first": f"the last {jac} full step; first outer of the harmonic",
               "above": f"the last {jac} full step; the last outer left |F| {prev_F:.2e}, above --tol {tol:g}",
               "untimed": f"the last {jac} full step; no {jac} target step timed yet",
               "target": f"the last {jac} target step; the last outer left |F| {prev_F:.2e}, within --tol {tol:g}"
                         + (f"; {end(full_s)} UTC if the full step runs" if full_s else "")}[rule]
        return f", predicted end {end(est)} UTC ({est:.0f} s, {why})"

    fails = []
    form_s.release_ls_eta = {"old": old, "flip": flip}.get(mutate, real)
    form_s.release_ls_eta_note = eager if mutate == "eager" else real_note
    try:
        for log, tol in TOL.items():
            outs = replay(os.path.join(raw, log, "rls.log"))
            fails += [f"{log} h{r['k']} o{r['o']}: replayed old price {r['full_s']} s, logged {r['logged']} s"
                      for r in outs if r["logged"] is not None and round(r["full_s"]) != r["logged"]]
            for r in outs:
                case = next((c for c in CASES if c[:3] == (log, r["k"], r["o"])), None)
                if r["prev_F"] is None:
                    est, rule = form_s.release_ls_eta(None, tol, r["tgt_s"], r["full_s"])
                    if est:
                        try:
                            txt = form_s.release_ls_eta_note(r["t0"], r["jac"], None, tol, r["tgt_s"], r["full_s"])
                        except Exception as e:  # noqa: BLE001
                            txt = f"raised {type(e).__name__}: {e}"
                        if "first outer of the harmonic" not in txt:
                            fails.append(f"{log} h{r['k']} o{r['o']}: first outer's line: {txt}")
                if r["prev_F"] is None or r["T"] is None:
                    continue
                took = r["S"] if r["S"] is not None else r["T"]
                est, rule = form_s.release_ls_eta(r["prev_F"], tol, r["tgt_s"], r["full_s"])
                if verbose:
                    print(f"  {log} h{r['k']} o{r['o']} {r['jac']}: previous |F| {r['prev_F']:.2e}, rule {rule}, "
                          f"{est} s against {took} s ({100 * (est - took) / took:+.0f}%)")
                if not case:
                    continue
                if rule != case[3] or abs(est - took) > REL * took:
                    fails.append(f"{log} h{r['k']} o{r['o']}: rule {rule} (wanted {case[3]}), {est} s against {took} s")
                txt = form_s.release_ls_eta_note(r["t0"], r["jac"], r["prev_F"], tol, r["tgt_s"], r["full_s"])
                end = time.strftime("%H:%M", time.gmtime(r["t0"] + est))
                for want in (f"predicted end {end} UTC ({est:.0f} s, ", {"target": "target step", "above": "full step"}[case[3]],
                             {"target": "within --tol", "above": "above --tol"}[case[3]]):
                    if want not in txt:
                        fails.append(f"{log} h{r['k']} o{r['o']}: line lacks {want!r}: {txt}")
                if verbose:
                    print(f"    {txt}")
    finally:
        form_s.release_ls_eta = real
        form_s.release_ls_eta_note = real_note
    return fails


def main(argv):
    raw = next(a for a in argv if not a.startswith("--"))
    verbose = "--verbose" in argv
    mutate = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), None)
    if mutate:
        fails = run(raw, mutate, verbose)
        print(*(f"FAIL {f}" for f in fails), sep="\n")
        print(f"mutation {mutate}: {len(fails)} failed criteria")
        return 1 if fails else 0
    fails = run(raw, None, verbose)
    print(*(f"FAIL {f}" for f in fails), sep="\n")
    ctl = {m: run(raw, m) for m in ("old", "flip", "eager")}
    for m, fl in ctl.items():
        print(f"control --mutate={m}: {'fires' if fl else 'DOES NOT FIRE'} ({len(fl)} failed criteria)")
    ok = not fails and all(ctl.values())
    print("RLS_ETA " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
