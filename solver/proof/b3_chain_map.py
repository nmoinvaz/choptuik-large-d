#!/usr/bin/env python3
"""The map of records of Theorem B(3) at u* = 0.00855 (proof/B3_chain.md, #364): one row per record that a link reads or writes.

The links, their programs, arguments, reads and writes are those of `b3_chain.sh` (run with B3_DRY=1, so that nothing runs and the
shell expands every argument); B3_TODAY=1 gives the complex links the records the stored run read (the real J-arc and (H8) records).
The columns that describe a record (ln n0, box, tube factor, u*, lemma S's r_p, the rays) are read from the JSON file itself; a column the
file does not hold is read from the arguments of the link that wrote it and marked "args" (a program's default is in the source: PROG_DEFAULT).

    python3 b3_chain_map.py --raw=RAWDIR [--csv=b3_chain_map.csv]       today's records: solver/proof/ and RAWDIR/I364-b7m3-cx-sprite/ ...
    python3 b3_chain_map.py --run=OUT/run --csv=f.csv                    the chain's own records (b3_chain.sh OUT), same columns
RAWDIR: a checkout of github.com/nmoinvaz/choptuik-large-d-raw (or `git archive origin/main I364-*` of it). The record of the rows is
written by `python3 b3_chain_map.py --raw=$RAW --csv=b3_chain_map.csv` (data/csv_makers.csv). No 80-bit longdouble.
"""
import csv
import glob
import json
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TREE = os.path.dirname(os.path.realpath(__file__))        # solver/proof, also when this script is run through the symlink of a chain run's folder
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}

THEOREM = dict(lnn=102.5, ustar=0.00855, rp="0.110")     # B7_M3.md 1: n >= e^102.5; lemma S(3)'s r_p
REAL_BOX, CX_BOX = "1e-9", "2e-9"
# what a program does when the argument is not given (read from the source: `check_defaults` finds each literal there)
# key: program, then the sub-commands that use the argument (an empty tuple: all of them); the literal is looked for in the file named last (default: the program)
PROG_DEFAULT = {
    "j1_h2_path_M3.py": dict(rp=("0.110", 'RP = OPTS.get("rp"'), L0=("82", 'OPTS.get("L0", "82")'), box=("1e-9", 'OPTS.get("box", "1e-9"'),
                             tubefac=("5781", 'OPTS.get("tubefac", "5781"')),
    "j1_close_M3.py": dict(rp=("0.110", '"0.110" if M == 3', ("flows",)), box=("1e-9", 'OPTS.get("box", "1e-9"', ("seg", "peak", "flows", "inputs", "start", "region")),
                           tubefac=("5781", 'OPTS.get("tubefac", "5781"', ("seg", "peak", "flows", "inputs", "start", "region")),
                           L0=("82", 'OPTS.get("L0", "82")', ("seg", "peak", "inputs", "start", "region"), "j1_h2_path_M3.py")),
    "j1_labelflow_M3_rev.py": dict(rp=("0.110", 'OPTS.get("rp", "0.110" if M == 3')),
    "lemma6_tube_box.py": dict(rp=("0.110", 'opts.get("rp", "0.110" if M == 3')),
    "b7_M3.py": dict(box=("1e-9", 'H.Inner(H.RP, "1e-9", "5781")', ("ell",)), tubefac=("5781", 'H.Inner(H.RP, "1e-9", "5781")', ("ell",)),
                     rp=("0.110", "H.RP", ("ell", "b7", "chainrec"))),
}
INHERIT = {"close", "chainrec", "h2", "b7", "mkwork", "chainreccx", "h2cx"}     # their records say no box or tube: that of the records they read
KINDS = [  # (regex of the record name, kind)
    (r"data/A_M_box_M3", "A(3) box run"), (r"A_M_refine", "A(3) centre"), (r"tube_real|j1_tube_box|tube_cx", "lemma S tube"), (r"b7_M3_box_M3", "Lemma P box run"),
    (r"b7_M3_adj", "Lemma P adjoint"), (r"lc_arc|lc_lip|lc_scan|lip8|/lip_", "LC(3) record"), (r"b8m3_lcj|lcj_arc", "Lemma J (arc) record"), (r"h8", "(H8)(ii) record"),
    (r"jarc_check", "J-arc check"), (r"jarc_mono", "J-arc monotone"), (r"jarc_M3", "J-arc certificate"), (r"seg_", "H5 segment sups"), (r"eps", "lemma L tail"),
    (r"flow_", "label flow"), (r"path_far|_path", "H2 path"), (r"path_cx", "H2 path"), (r"peak", "bootstrap peak"), (r"h2chain|h2_chain", "H2 chain"), (r"_h2", "H2 anchors"),
    (r"inputs", "H1 data term"), (r"start", "B5(1)(3) start"), (r"region", "region (M)"), (r"close", "J1 closing"), (r"b7cx", "B7 over the polydisc"),
    (r"b7_M3_result", "B7(3) result"), (r"chi_M3|kframe", "second reader's input"), (r"b7_check", "B7(3) second reader"), (r"work_", "work folder"),
]


def kind_of(name):
    for rx, k in KINDS:
        if re.search(rx, name):
            return k
    return "record"


def parse_links(today=False):
    """[(id, reads, writes, want, cmd)] from `B3_DRY=1 bash b3_chain.sh`"""
    env = dict(os.environ, B3_DRY="1", PYTHON="python3")
    if today:
        env["B3_TODAY"] = "1"
    else:
        env.pop("B3_TODAY", None)
    out = subprocess.run(["bash", os.path.join(HERE, "b3_chain.sh"), os.path.join("/tmp", f"b3dry_{os.getpid()}")], env=env, capture_output=True, text=True, check=True).stdout
    links = []
    for ln in out.splitlines():
        p = ln.split("\t")
        if len(p) != 5:
            continue
        if p[0].startswith("V"):                                  # the check's own links (map, check, trace, compare, controls)
            continue
        links.append(dict(id=p[0], reads=p[1].split(), writes=p[2].split(), want=int(p[3]), cmd=p[4]))
    return links


def program_of(cmd):
    """(program, args): the script after `nice -n 10 python3` (and after `exec` for b7_M3_complex.py)"""
    t = cmd.split()
    while t and t[0] in ("nice", "-n", "10", "python3"):
        t = t[1:]
    prog = t[0]
    if prog == "b7_M3_complex.py" and len(t) > 2 and t[1] == "exec":
        return t[2], t[3:], "b7_M3_complex.py exec"
    return prog, t[1:], prog


def arg_of(args, key):
    for a in args:
        if a.startswith(f"--{key}="):
            return a.split("=", 1)[1]
    return None


# ---------------------------------------------------------------- where a record is, today
RAW_CX = "I364-b7m3-cx-sprite"
STORED_RAW = {   # slot -> (folder, name) in the raw-data repository when the tree has no such file
    "lc_arc82.jsonl": ("I364-j1close3-sprite/jarc", "lc_arc82.jsonl"), "lip82.json": ("I364-j1close3-sprite/jarc", "lip82.json"),
    "chi_M3_u0.00855.json": ("I364-b7m3-rev-sprite", "chi_M3_u0.00855.json"), "kframe_V_ref_M3.json": ("I364-b7m3-rev-sprite", "kframe_V_ref_M3.json"),
    "cx/b8/lc_lip_2e-9_L82.jsonl": ("I364-jarc-sprite", "lc_M3_L82_2e-9.jsonl"), "cx/b8/lip_2e-9_L82.json": ("I364-jarc-sprite", "lip_M3_L82_2e-9.json"),
}


def stored_file(slot, raw):
    """(path, note) of the stored record of a slot: the tree first, then the raw-data repository"""
    s = slot.lstrip("@")
    if s.startswith("RAW/"):                                     # a stored record of the raw-data repository that a program finds by its own path
        return (os.path.join(raw, s[4:]) if raw else None), ("" if raw else "needs --raw")
    if s == "tube_real_1e-9.csv":
        return os.path.join(TREE, "data/j1_tube_box_M3.csv"), "row box = 1e-9"
    if s == "b7_check_Tustar_repaired.json":
        return None, "the stored run used its own ell~ (2.701e-6, 6.912e-6) and kappa 1"
    if s.startswith("tube_real_") and s.endswith(".json"):
        return None, "no stored file (the csv row of data/j1_tube_box_M3.csv)"
    if s in STORED_RAW and raw:
        d, n = STORED_RAW[s]
        return os.path.join(raw, d, n), ""
    if s.startswith("cx/"):
        n = s[3:]
        if raw is None:
            return None, "needs --raw"
        n2 = re.sub(r"_U[12]\.json$", "_U.json", n)
        n2 = n2.replace("peak_cx_2e-9_U.json", "peak_cx_2e-9.json")
        if n.startswith("work_"):
            return os.path.join(raw, RAW_CX, n), ""
        if n.startswith("b8/"):
            return os.path.join(raw, RAW_CX, "b8", n[3:].replace("2e-9", "1.5e-9")), "stored at b = 1.5e-9 only"
        for cand in (n, n2):
            p = os.path.join(raw, RAW_CX, cand)
            if os.path.exists(p):
                return p, "" if cand == n else f"stored as {cand} (U1 + U2 in one file)"
        return os.path.join(raw, RAW_CX, n), "missing"
    if s in STORED_RAW and raw:
        d, n = STORED_RAW[s]
        return os.path.join(raw, d, n), ""
    p = os.path.join(TREE, s)
    return p, ("" if os.path.exists(p) else "missing")


# ---------------------------------------------------------------- what a record says
def num(x):
    try:
        return float(x)
    except Exception:
        return None


def ball_hi(s):
    """upper end of "[m +/- r]" """
    m = re.match(r"\[\s*([-+0-9.eE]+)\s*\+/-\s*([-+0-9.eE]+)\s*\]", str(s))
    return float(m.group(1)) + float(m.group(2)) if m else num(s)


def load_json(p):
    with open(p) as fh:
        txt = fh.read()
    try:
        return json.loads(txt)
    except ValueError:
        return [json.loads(ln) for ln in txt.splitlines() if ln.strip().startswith("{")]      # a .jsonl


def rays_of(rows):
    out = []
    for r in rows or []:
        if isinstance(r, dict) and "t" in r and "c" in r:
            out.append(f"{r['t']:g}:{r['c']:.6g}")
    return ";".join(out)


def meta(path, slot):
    """what the file says: ln n0 (L0, or lnn rows), box, tube factor, u*, lemma S's r_p, rays, and the fields a rule reads"""
    m = dict(lnn="", box="", tubefac="", rho_tube="", ustar="", rp="", rays="", extra="")
    if path is None or not os.path.exists(path) or os.path.isdir(path):
        return m
    if path.endswith(".csv"):
        with open(path) as fh:
            rows = list(csv.DictReader(fh))
        mm = re.search(r"_([0-9.]+e-[0-9]+)\.csv$", slot)
        pick = [r for r in rows if mm and num(r.get("box")) == num(mm.group(1))] or (rows if len(rows) == 1 else [])
        if pick:
            r = pick[0]
            m.update(box=r["box"], rp=r.get("rp", ""), extra=f"rho_box {r['rho_box']}; rho_box/centre {r['rho_box_over_centre']}")
        else:
            m["extra"] = f"{len(rows)} rows"
        return m
    try:
        d = load_json(path)
    except Exception as e:                                         # a log or a binary
        m["extra"] = f"unreadable ({type(e).__name__})"
        return m
    recs = d if isinstance(d, list) else [d]
    r0 = recs[0] if recs and isinstance(recs[0], dict) else {}
    dd = d if isinstance(d, dict) else r0
    if "L0" in dd:
        L = sorted({float(r["L0"]) for r in recs if isinstance(r, dict) and "L0" in r})
        m["lnn"] = ",".join(f"{v:g}" for v in L)
    elif isinstance(dd.get("rows"), list) and dd["rows"] and isinstance(dd["rows"][0], dict) and "lnn" in dd["rows"][0]:
        m["lnn"] = ",".join(f"{v:g}" for v in sorted({float(r["lnn"]) for r in dd["rows"]}))
    elif "lnn" in dd:
        m["lnn"] = f"{float(dd['lnn']):g}"
    if "meta" in dd and isinstance(dd["meta"], dict):
        pass
    tube = dd.get("tube") if isinstance(dd.get("tube"), dict) else {}
    m["box"] = str(dd.get("box", tube.get("box", r0.get("box", ""))))
    if isinstance(dd.get("box_radii"), list):
        m["box"] += "" if not dd["box"] in ("uniq", "zero") else ""
    m["tubefac"] = str(dd.get("tubefac", tube.get("tubefac", "")))
    rt = dd.get("rho_tube", tube.get("rho", ""))
    m["rho_tube"] = f"{float(rt):.6g}" if rt != "" else ""
    for k in ("ustar", "u"):
        if k in dd and not isinstance(dd[k], (dict, list)) and not (k == "ustar" and dd.get("what") is None and "Z_B" in dd):
            m["ustar"] = str(dd[k])
            break
    if "xil" in dd:
        m["ustar"] = str(dd["ustar"]) if "ustar" in dd else f"{float(dd['xil']) * float(dd['xil']):.8g}"          # a chi record names xi_L = sqrt(u*)
    if "rp" in dd:
        m["rp"] = str(dd["rp"])
    m["rays"] = rays_of(dd.get("rows")) if isinstance(dd.get("rows"), list) else ""
    ex = []
    if isinstance(dd.get("rows"), list) and dd["rows"] and isinstance(dd["rows"][0], dict) and "rho" in dd["rows"][0]:
        ex.append("rho " + ",".join(f"{r.get('lnn', '')}:{r['rho']:.4g}" for r in dd["rows"]))
    for k in ("theta", "d0_bound", "ln_n0", "lnC7", "lnCE", "kappa", "ok"):
        if k in dd and not isinstance(dd[k], (dict, list)):
            ex.append(f"{k} {dd[k]}")
    if isinstance(dd.get("kappa"), dict):
        ex.append("kappa " + ",".join(f"{k}:{v:.8g}" for k, v in dd["kappa"].items()))
    if isinstance(dd.get("anchors"), list):
        ex.append("anchors " + ",".join(f"{a['Z']:g}" for a in dd["anchors"]))
    if isinstance(dd.get("rows"), list) and dd["rows"] and isinstance(dd["rows"][0], dict) and "targets" in dd["rows"][0]:
        ex.append("chain " + ";".join(",".join(f"{t:g}" for t in r["targets"]) + f"@{r.get('lnn', '')}" for r in dd["rows"]))
    if isinstance(d, list) and recs and isinstance(recs[0], dict) and "delta" in recs[0]:
        ex.append("d0 " + str(recs[0].get("d0", "")) + " deltaPhi " + ",".join(f"{r['L0']:g}:{r['delta']['Phi']:.4g}" for r in recs if "delta" in r))
    m["extra"] = "; ".join(ex)[:240]
    if isinstance(dd.get("sets"), dict) or "path" in dd and "start" in dd and "steps" in dd:
        m["box"] = m["box"] or str(dd.get("h", ""))
        m["extra"] = f"h {dd.get('h')} w {dd.get('w')}"
    if os.path.basename(path).startswith("b7_M3_box_M3"):
        m["box"] = "widths " + ",".join(f"{float(w):.3g}" for w in dd["widths"])
    return m


def program_value(prog, key, sub=""):
    if prog in PROG_DEFAULT and key in PROG_DEFAULT[prog]:
        e = PROG_DEFAULT[prog][key]
        if len(e) > 2 and e[2] and sub not in e[2]:
            return ""
        return e[0]
    return ""


def subcmd(cmd_args):
    return next((a for a in cmd_args if not a.startswith("-")), "")


def file_label(path, raw, base):
    """a path that the CSV can hold: relative to solver/proof, or RAW/... (the raw-data repository), or RUN/... (a chain run's folder)"""
    if path is None:
        return ""
    if path.startswith(TREE + os.sep):
        return os.path.relpath(path, TREE)
    if raw and path.startswith(raw.rstrip("/") + os.sep):
        return "RAW/" + os.path.relpath(path, raw)
    if base != "stored" and path.startswith(base.rstrip("/") + os.sep):
        return "RUN/" + os.path.relpath(path, base)
    return path


def build(links, base, raw, today=False):
    """rows of the map: base = 'stored' (tree + raw) or a run folder"""
    writer = {}
    for lk in links:
        for w in lk["writes"]:
            writer[w] = lk["id"]
    rows = []
    for order, lk in enumerate(links, 1):
        prog, args, progname = program_of(lk["cmd"])
        argstr = " ".join(args)
        for role, names in (("read", lk["reads"]), ("write", lk["writes"])):
            for slot in names:
                stored = slot.startswith("@")
                s = slot.lstrip("@")
                use = ""
                if s.endswith("#real"):
                    s, use = s[:-5], "real half"
                if base == "stored":
                    path, note = stored_file(s, raw)
                else:
                    path, note = os.path.join(base, s), ""
                m = meta(path, s)
                src = dict(lnn="record", box="record", tubefac="record", ustar="record", rp="record")
                # a record that does not say it: the arguments of the link that wrote it
                wlk = next((x for x in links if s in x["writes"]), None)
                wprog, wargs, _ = program_of(wlk["cmd"]) if wlk else (prog, args, "")
                wsub = subcmd(wargs)
                for key, akey in (("box", "box"), ("tubefac", "tubefac"), ("lnn", "L0")):
                    if m[key] == "" and wsub not in INHERIT:
                        v = arg_of(wargs, akey)
                        if v and key == "box" and not re.fullmatch(r"[0-9.]+e-[0-9]+|uniq|zero", v):
                            v = None
                        v = v or program_value(wprog, akey, wsub)
                        if v:
                            m[key], src[key] = v, "args"
                    elif m[key] == "" and wsub in INHERIT and role == "write" and key != "lnn":
                        for rd in (x for x in rows if x["link"] == lk["id"] and x["role"] == "read"):
                            if rd[key] and not rd["record"].startswith("data/") and rd[key] not in ("uniq", "zero") and not rd[key].startswith("widths"):
                                m[key], src[key] = rd[key], "inherit"
                                break
                if m["rp"] == "":
                    v = arg_of(wargs, "rp") or program_value(wprog, "rp", wsub)
                    if v:
                        m["rp"], src["rp"] = v, "args"
                if m["ustar"] == "" and wlk:
                    v = arg_of(wargs, "ustar") or arg_of(wargs, "u")
                    if v:
                        m["ustar"], src["ustar"] = v, "args"
                rows.append(dict(order=order, link=lk["id"], program=progname, script=prog, args=argstr, role=role, record=s, stored_input="yes" if stored else "",
                                 writer=("stored input" if stored or (not writer.get(s) and role == "read" and s.startswith(("data/A_M_refine",))) else writer.get(s, "")),
                                 file=file_label(path, raw, base), note=note,
                                 kind=kind_of(s), ln_n0=m["lnn"], ln_n0_src=src["lnn"], box=m["box"], box_src=src["box"], tubefac=m["tubefac"],
                                 tubefac_src=src["tubefac"], rho_tube=m["rho_tube"], ustar=m["ustar"], ustar_src=src["ustar"], rp=m["rp"], rp_src=src["rp"],
                                 rays=m["rays"], extra=m["extra"], want_exit=lk["want"], use=use))
    wr = {r["record"]: r for r in rows if r["role"] == "write"}
    for r in rows:
        w = wr.get(r["record"])
        if r["role"] == "read" and w:
            for k in ("box", "tubefac", "ln_n0", "ustar", "rp"):
                if r[k] == "" and w[k] != "":
                    r[k], r[k + "_src"] = w[k], "writer"
    return rows


COLUMNS = ["order", "link", "program", "script", "args", "role", "record", "kind", "stored_input", "writer", "file", "note", "ln_n0", "ln_n0_src", "box", "box_src",
           "tubefac", "tubefac_src", "rho_tube", "ustar", "ustar_src", "rp", "rp_src", "rays", "extra", "want_exit", "use"]


def write_csv(rows, path):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def check_defaults():
    """each literal PROG_DEFAULT names is in the program's source (exit 1 if not): the table is the code's"""
    bad = 0
    for prog, d in PROG_DEFAULT.items():
        for key, e in d.items():
            lit = e[1]
            f = e[3] if len(e) > 3 else prog
            if lit not in open(os.path.join(TREE, f)).read():
                print(f"PROG_DEFAULT {prog} {key}: {lit!r} not in {f}")
                bad += 1
    return bad


def main():
    if check_defaults():
        return 1
    today = "run" not in OPTS
    links = parse_links(today=today)
    raw = OPTS.get("raw")
    rows = build(links, "stored" if today else OPTS["run"], raw, today)
    out = OPTS.get("csv", os.path.join(HERE, "b3_chain_map.csv"))
    write_csv(rows, out)
    nm = sum(1 for r in rows if r["note"] == "missing")
    print(f"wrote {out}: {len(links)} links, {len(rows)} rows ({'today' if today else 'chain run ' + OPTS['run']}); {nm} records missing")
    return 0


if __name__ == "__main__":
    sys.exit(main())
