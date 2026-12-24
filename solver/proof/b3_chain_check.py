#!/usr/bin/env python3
"""The consistency check of the chain of Theorem B(3) at u* = 0.00855 (proof/B3_chain.md, #364). Exit 1 on a mismatch that no waiver covers.

    python3 b3_chain_check.py check   [--map=b3_chain_map.csv] [--swap=SLOT=FILE ...] [--add_read=LINK:NAME] [--nowaiver] [--raw=RAW]
        reads the map (b3_chain_map.py) and tests every record a link reads against what the theorem needs (rules R1 to R9 below).
        A mismatch is a row "FAIL"; a mismatch that a stored justification covers is "WAIVED" with the reason and the number that was
        recomputed from the records; --nowaiver turns the waivers off. --swap=SLOT=FILE replaces the record of SLOT by FILE (same slot,
        so the writer stays the same: the control for one rule); --add_read=LINK:NAME makes LINK read NAME (a record no link writes).
    python3 b3_chain_check.py trace   --run=OUT/run [--map=...]     every data file a link of a run opened (OUT/trace) is in its reads and writes
    python3 b3_chain_check.py compare --run=OUT/run --raw=RAW [--tol=1e-12] [--mutate=bump]       every record of the run against the stored one
    python3 b3_chain_check.py kappa   --rec=b7cx.json --kappa=K      the measured product kappa of the polydisc is at most the K that B7 takes
Rules (each row of the output names its rule):
  R1 ln n0   a record made at a ln n0 above the theorem's (102.5) is refused; one below it is listed with the monotonicity that carries it
  R2 box     a record over the real box must hold the zero (x^ +- 4.7e-10, or `uniq`/`zero`); over the complex box, the polydisc (1.369e-9 by discs);
             a real record read by a complex link is a scope mismatch
  R3 tube    the record's tube factor is at least ceil(rho_box / rho_centre) of the tube record of its box (real: data/j1_tube_box_M3.csv; complex: the run's)
  R4 u*      a record that names its u* names 0.00855
  R5 r_p     a record that names lemma S's r_p names 0.110 (a constant copied from a lemma S run is tested in R9)
  R6 writer  every record a link reads is written by a link of the map, or is a stored input named with @
  R7 rays    the ray constant c of every path target is one number in every record that names it
  R8 limits  LC(3)'s d0 is at most (H8)'s; B7's polydisc is Lemma P's box; the measured kappa is at most B7's; (H8)'s delta at most the paths'
  R9 copies  a constant copied into a program from a record equals the record
No 80-bit longdouble.
"""
import csv
import glob
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TREE = os.path.dirname(os.path.realpath(__file__))        # solver/proof: the stored records, also when run through the symlink of a chain run's folder
sys.path.insert(0, HERE)
import b3_chain_map as MAP                     # noqa: E402

OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--") and not a.startswith(("--swap=", "--add_read="))}
SWAPS = [a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--swap=")]
ADDS = [a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--add_read=")]
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
CMD = POS[0] if POS else "check"

LNN, USTAR, RP = 102.5, 0.00855, "0.110"
NEED_REAL = 4.7e-10          # A(3)'s zero is within 4.7e-10 of x^ (J1_tube_box.md 1); `lemma6_tube_box.py zero` exits 0 at 1e-9, 1 at 3e-10
NEED_CX_DISC = 1.3691199627165777e-09     # b7_M3_complex_cover.json: the discs of X_C about x^; squares need 1.783e-9 (set again from the map's own cover record)
TUBE_CENTRE = 339.11231


def fnum(s):
    try:
        return float(s)
    except Exception:
        return None


def fpath(row, run=None):
    """the file of a map row: RAW/... is in --raw, RUN/... in --run, the rest is relative to solver/proof"""
    p = row["file"]
    if p.startswith("RAW/"):
        return os.path.join(OPTS.get("raw", ""), p[4:])
    if p.startswith("RUN/"):
        return os.path.join(OPTS.get("run", ""), p[4:])
    return p if os.path.isabs(p) else os.path.join(TREE, p)


# ---------------------------------------------------------------- the waivers: a mismatch that does not weaken the theorem, with the test that says so
def jarc_numbers(path):
    d = MAP.load_json(path)
    if isinstance(d, list):
        d = d[0]
    th = d.get("theta", d.get("theta_perron"))
    return dict(theta=float(th), Linv=float(d["Linv"]), hH=float(d["hH"]))


def waiver_jarc(row, ctx):
    """close/start of the complex run read the J-arc of the real box `uniq`: the J-arc certificate over the complex box has the same numbers"""
    real = jarc_numbers(os.path.join(TREE, "b8m3_lcj_arc_M3_L82.json"))
    cert = jarc_numbers(os.path.join(TREE, "jarc_M3_L82_2e-9.json"))
    worst = max(cert[k] / real[k] for k in real)
    ok = all(cert[k] <= real[k] * (1 + 1e-7) for k in ("theta", "Linv")) and cert["hH"] <= real["hH"] * (1 + 1e-7)
    return ok, (f"J-arc over |Re|,|Im| <= 2e-9 (jarc_M3_L82_2e-9.json) / the record read: theta {cert['theta'] / real['theta']:.10f}, ||Lambda^-1|| "
                f"{cert['Linv'] / real['Linv']:.10f}, h_H {cert['hH'] / real['hH']:.10f}; the closing's rho moves by < 1e-6 (compare)")


def waiver_h8(row, ctx):
    """start of the complex run reads (H8)(ii) over `uniq`; the stored (H8)(ii) over b = 1.5e-9 has the same deltas"""
    raw = ctx.get("raw")
    real = {r["L0"]: r for r in MAP.load_json(os.path.join(TREE, "j1_close_M3_h8.json"))}
    if not raw:
        return None, "needs --raw"
    cx = {r["L0"]: r for r in h8_list(MAP.load_json(os.path.join(raw, MAP.RAW_CX, "b8", "h8_cx_1.5e-9.json")))}
    worst = max(cx[L]["delta"]["Phi"] / real[L]["delta"]["Phi"] for L in (66.0, 73.0, 82.0, 100.0) if L in cx and L in real)
    ok = all(cx[L]["delta"]["Phi"] <= 200.0 and all(cx[L]["delta"][f] <= v for f, v in (("P", 1.0), ("C", 10.0), ("th", 20.0))) for L in (82.0, 100.0))
    return ok, f"(H8)(ii) over b = 1.5e-9: delta_Phi / the record read at 66, 73, 82, 100: at most {worst:.6f}; all four deltas within (1, 200, 10, 20) at 82 and 100"


WAIVERS = {
    ("R2", "C12_close", "b8m3_lcj_arc_M3_L82.json"): waiver_jarc,
    ("R2", "C8_start", "j1_close_M3_h8.json"): waiver_h8,
}


# ---------------------------------------------------------------- loading
def load_map():
    with open(OPTS.get("map", os.path.join(TREE, "b3_chain_map.csv"))) as fh:
        return list(csv.DictReader(fh))


def link_scope(link):
    """the parameters a link runs over: complex (the polydisc: the C and CB links, Lemma P's box run and adjoint, S2) or real (x^ +- 1e-9 / `uniq`)"""
    return "complex" if (link.startswith("C") or link in ("P1_box", "P2_adjoint", "P3_check", "S2_tube_cx", "K1_kappa")) else "real"


def tube_need(box, scope, raw):
    """ceil(rho_box / rho_centre) of the tube record of this box, and where it is from"""
    if scope == "real":
        p = os.path.join(TREE, "data/j1_tube_box_M3.csv")
        for r in csv.DictReader(open(p)):
            if fnum(r["box"]) == fnum(box):
                return math.ceil(float(r["rho_box_over_centre"])), "data/j1_tube_box_M3.csv"
        return None, "no row"
    for p in [os.path.join(HERE, "cx", f"tube_cx_{box}.json")] + ([os.path.join(raw, MAP.RAW_CX, f"tube_cx_{box}.json")] if raw else []) + glob.glob(os.path.join(OPTS.get("run", "/nonexistent"), "cx", f"tube_cx_{box}.json")):
        if os.path.exists(p):
            return math.ceil(json.load(open(p))["factor"]), p
    return None, "no tube record"


def rows_to_check(rows):
    out = list(rows)
    for a in ADDS:
        link, name = a.split(":", 1)
        out.append(dict(link=link, role="read", record=name, writer="", stored_input="", kind=MAP.kind_of(name), file=name, ln_n0="", box="", tubefac="", ustar="", rp="", rays="",
                        extra="", note="added"))
    if OPTS.get("mutate") == "h2box":                     # control: the mistake of the first review, --box given to a `h2` that ignores it
        for r in out:
            if r["link"] == "J6_h2" and "--box=" not in r["args"]:
                r["args"] += " --box=2e-9 --tubefac=16080"
    for s in SWAPS:
        slot, f = s.split("=", 1)
        m = MAP.meta(f, slot)
        for r in out:
            if r["record"] == slot and r["role"] == "read":
                r.update(ln_n0=m["lnn"], box=m["box"], tubefac=m["tubefac"], ustar=m["ustar"], rp=m["rp"], rays=m["rays"], file=f, extra=m["extra"], note="swapped")
                for k in ("ln_n0", "box", "tubefac", "ustar", "rp"):
                    r[k + "_src"] = "record"
    return out


def cmd_check():
    global NEED_REAL, NEED_CX_DISC
    rows = rows_to_check(load_map())
    raw = OPTS.get("raw")
    cv = next((r for r in rows if r["record"] == "b7_M3_complex_cover.json" and r["role"] == "write"), None)
    if cv and os.path.exists(fpath(cv)):                      # the needs of the box, from the cover record of the map's own run
        cov = json.load(open(fpath(cv)))
        NEED_CX_DISC = cov["disc"]["b_max"]
        NEED_REAL = max(o + h / 10 for o, h in zip(cov["disc"]["offset"], cov["disc"]["half"]))     # X(3) is 1/10 of X_C
    res = []                                    # (rule, link, record, state, text)
    writers = {r["record"] for r in rows if r["role"] == "write"}
    stored_ok = {r["record"] for r in rows if r["stored_input"] == "yes"}
    ctx = dict(raw=raw)

    def add(rule, row, state, text):
        res.append((rule, row["link"], row["record"], state, text))

    wrow = {r["record"]: r for r in rows if r["role"] == "write"}
    for r in rows:
        if r["role"] != "read":
            continue
        rs = link_scope(r["link"]) if r.get("use") != "real half" else "real"      # the scope of this use
        w = wrow.get(r["record"])
        recs = link_scope(w["link"]) if w else "input"                               # the scope of the record
        # R6
        if r["record"] not in writers and r["record"] not in stored_ok and r["stored_input"] != "yes":
            add("R6", r, "FAIL", "no link of the map writes it")
        # R1
        if r["ln_n0"]:
            ls = [float(v) for v in r["ln_n0"].split(",") if v]
            if max(ls) > LNN + 1e-9:
                add("R1", r, "FAIL", f"made at ln n0 = {r['ln_n0']} (source {r.get('ln_n0_src', '')}), above the theorem's {LNN}")
        b = r["box"]
        skip = r["kind"] in ("Lemma P box run", "A(3) box run", "A(3) centre") or recs == "input"
        # R2: the box and the scope
        if rs == "complex" and recs == "real" and not skip:
            add("R2", r, "FAIL", f"a record over the real box ({b or 'no box'}, written by {w['link'] if w else '?'}) is read by a complex link: the polydisc is {MAP.CX_BOX}")
        elif b and not skip:
            if b in ("uniq", "zero"):
                if recs == "complex":
                    add("R2", r, "FAIL", f"box `{b}` is below the polydisc's {NEED_CX_DISC:.4g}")
            elif fnum(b) is not None:
                v = fnum(b)
                if recs == "complex" and v < NEED_CX_DISC:
                    add("R2", r, "FAIL", f"box {b} is below the polydisc's {NEED_CX_DISC:.4g}")
                elif recs == "real" and v < NEED_REAL:
                    add("R2", r, "FAIL", f"box {b} does not hold the zero ({NEED_REAL})")
        # R3: the tube
        if r["tubefac"] and r["kind"] != "lemma S tube":
            if fnum(b) is None:
                add("R3", r, "FAIL", f"a tube factor ({r['tubefac']}) and no numeric box in the record or in the arguments")
            else:
                need, src = tube_need(b, "complex" if recs == "complex" else "real", raw)
                if need is not None and int(float(r["tubefac"])) < need:
                    add("R3", r, "FAIL", f"tube factor {r['tubefac']} is below ceil(rho_box / rho_centre) = {need} of box {b} ({os.path.basename(src)})")
        # R4
        if r["ustar"] and fnum(r["ustar"]) is not None and abs(float(r["ustar"]) - USTAR) > 1e-12:
            add("R4", r, "FAIL", f"u* = {r['ustar']} (theorem {USTAR})")
        # R5
        if r["rp"] and fnum(r["rp"]) is not None and abs(float(r["rp"]) - float(RP)) > 1e-12:
            add("R5", r, "FAIL", f"lemma S's r_p = {r['rp']} (theorem {RP})")
    # R10: an argument the program ignores, and a program with a hard-coded box on a complex link
    seen = set()
    src = {}

    def block(prog, fn):
        if prog not in src:
            src[prog] = open(os.path.join(TREE, prog)).read()
        t = src[prog]
        i = t.find(f"def {fn}(")
        if i < 0:
            return None
        j = t.find("\ndef ", i + 5)
        return t[i:] if j < 0 else t[i:j]
    for r in rows:
        if r["role"] != "write" or r["link"] in seen:
            continue
        seen.add(r["link"])
        toks = r["args"].split()
        sub = next((a for a in toks if not a.startswith("-")), "")
        if r["script"] == "j1_close_M3.py":
            b = block("j1_close_M3.py", "cmd_" + sub)
            for a in ("box", "tubefac"):
                if any(t.startswith(f"--{a}=") for t in toks) and b is not None and f'"{a}"' not in b:
                    res.append(("R10", r["link"], r["script"] + " " + sub, "FAIL", f"--{a} is given and `{sub}` never reads it (cmd_{sub} has no OPTS {a}): the record is over the default box"))
        if r["script"] == "b7_M3.py" and sub in ("ell", "b7", "chainrec", "E") and link_scope(r["link"]) == "complex":
            why = ("ell_bound_M3 builds Inner(1e-9, 5781) (the real box) whatever the link's box is" if sub in ("ell", "b7")
                   else "xstar opens j1_close_M3_{seg,h2,path}.json by name from its own folder, the real records unless mkwork has put the complex ones there")
            res.append(("R10", r["link"], "b7_M3.py " + sub, "FAIL", why + ": use b7cx / chainreccx"))
    # R7: one c per target
    cs = {}
    for r in rows:
        if r["role"] == "read" and r["rays"]:
            for tc in r["rays"].split(";"):
                t, c = tc.split(":")
                cs.setdefault(float(t), {}).setdefault(float(c), set()).add(r["record"])
    for t, d in sorted(cs.items()):
        if len(d) > 1:
            res.append(("R7", "", ",".join(sorted({x for v in d.values() for x in v})), "FAIL", f"target {t}: c = {sorted(d)}"))
    # R8 / R9: limits and copies, from the records
    res += limits(rows, raw)
    # waivers
    out = []
    for rule, link, rec, state, text in res:
        if state == "FAIL" and not OPTS.get("nowaiver") and (rule, link, rec) in WAIVERS:
            ok, why = WAIVERS[(rule, link, rec)]({"link": link, "record": rec}, ctx)
            if ok:
                state, text = "WAIVED", text + " | valid anyway: " + why
            elif ok is False:
                text += " | waiver fails: " + why
            else:
                text += " | " + why
        out.append((rule, link, rec, state, text))
    for o in out:
        print(f"{o[3]:7s} {o[0]}  {o[1] or '-':11s} {o[2]:44s} {o[4]}")
    nf = sum(1 for o in out if o[3] == "FAIL")
    nw = sum(1 for o in out if o[3] == "WAIVED")
    nr = sum(1 for r in rows if r["role"] == "read")
    print(f"{nr} reads of {len({r['record'] for r in rows})} records by {len({r['link'] for r in rows})} links: {nf} mismatches, {nw} waived")
    return 1 if nf else 0


def limits(rows, raw):
    res = []
    root = OPTS.get("run") or TREE                       # a chain run's own records, or today's (solver/proof)
    base = lambda n: os.path.join(root, n) if not n.startswith(("lemmas_M_runs", "b7_M3_complex_b7")) else os.path.join(TREE, n)

    def jl(n):
        p = base(n)
        return MAP.load_json(p) if os.path.exists(p) else None
    # R8a: LC(3)'s d0 against (H8)'s d0
    lc = None
    for p in (base("lc_arc82.jsonl"), os.path.join(raw or "/nonexistent", "I364-j1close3-sprite/jarc/lc_arc82.jsonl")):
        if os.path.exists(p):
            lc = MAP.load_json(p)
            lc = [lc] if isinstance(lc, dict) else lc
            break
    h8 = jl("j1_close_M3_h8.json")
    if lc and h8:
        d0 = max(float(r["d0_bound"]) for r in lc)
        d0h = float(h8[0]["d0"])
        if d0 > d0h:
            res.append(("R8", "B3_h8", "j1_close_M3_h8.json", "FAIL", f"LC(3)'s d0 {d0:.4g} is above the d0 {d0h:.4g} that (H8) was run with"))
    # R8b: (H8)'s delta at the used L0 against the delta the paths start from
    pth = jl("j1_close_M3_path.json")
    if h8 and pth:
        dl = pth["delta"]
        for r in h8:
            if r["L0"] >= pth["L0"] and not (r["delta"]["Phi"] <= dl["F"] and r["delta"]["P"] <= dl["P"] and r["delta"]["C"] <= dl["C"] and r["delta"]["th"] <= dl["v"]):
                res.append(("R8", "J4_path_a", "j1_close_M3_path.json", "FAIL", f"(H8) at ln n0 = {r['L0']:g} is above the delta {dl} the path starts from"))
    # R8c: B7's polydisc is Lemma P's box
    b7 = jl("b7_M3_result_Tustar.json")
    box = jl("b7_M3_box_M3.json")
    if b7 and box:
        wl = [float(w) for w in box["widths"]]
        pr = [float(x) for x in b7["polyR"]]
        if any(abs(a - b) > 1e-30 + 1e-9 * b for a, b in zip(wl, pr)):
            res.append(("R8", "B7_final", "b7_M3_result_Tustar.json", "FAIL", f"B7's Cauchy polydisc {pr} is not Lemma P's box {wl}"))
    # R8e: the kappa of B7's final record is at least the measured one (b7_M3_complex_b7.json has the stored run's two)
    if b7 and "kappa" in b7:
        meas = 1.0000081
        if float(b7["kappa"]) < meas:
            ref = jl("b7_M3_complex_b7.json")
            same = ref and all(ref["kappa1.0001_Uchain"].get(k) == b7.get(k) for k in ("ln_n0", "ln_n0_krawczyk", "ln_n0_degree", "lnC7", "lnCE"))
            res.append(("R8", "B7_final", "b7_M3_result_Tustar.json", "WAIVED" if (same and not OPTS.get("nowaiver")) else "FAIL",
                        f"B7's result record was run with kappa = {b7['kappa']}, below the product B7_M3_complex.md measures ({meas})" +
                        (f" | valid anyway: the record of kappa = 1.0001 (b7_M3_complex_b7.json) has the same ln n0 {ref['kappa1.0001_Uchain']['ln_n0']} "
                         f"(Krawczyk {ref['kappa1.0001_Uchain']['ln_n0_krawczyk']}), ln C7 {ref['kappa1.0001_Uchain']['lnC7']:.6f} and ln C_E" if same else "")))
    # R8d: the kappa B7 takes against the measured one (the complex b7cx record of the stored run, or the run's)
    cxp = [os.path.join(root, "cx", "b7cx_2e-9_Uchain.json")] if OPTS.get("run") else [os.path.join(raw or "/nonexistent", MAP.RAW_CX, "b7cx_2e-9_Uchain.json")]
    for p in cxp:
        if os.path.exists(p):
            q = json.load(open(p))["kappa"]["Q"]
            if q > 1.0001:
                res.append(("R8", "K1_kappa", "b7cx_2e-9_Uchain.json", "FAIL", f"measured kappa {q} is above 1.0001"))
    # R9: constants copied into programs: b8m3_h8.py takes lemma S's remainder ball from a run at r_p = 0.1 over x^ +- 1e-6 (the chain's lemma S is at r_p = 0.110)
    sec = base("lemmas_M_runs/lemma6_sector_M3_rp0.1_1e-6.json")
    if os.path.exists(sec):
        d = json.load(open(sec))
        src = open(os.path.join(TREE, "b8m3_h8.py")).read()
        m1 = re.search(r'RHO_S, WMIN_S, K_S = arb\("([0-9.e+]+)"\), arb\("([0-9.]+)"\), (\d+)', src)
        rho_rec = MAP.ball_hi(d["rho_S"])
        wmin_rec = min(MAP.num(str(x).strip("[]").split("+/-")[0]) for x in (d["wts_S"].values() if isinstance(d["wts_S"], dict) else d["wts_S"]))
        ok = bool(m1) and float(m1.group(1)) >= rho_rec and float(m1.group(2)) <= wmin_rec * (1 + 1e-12) and int(m1.group(3)) == int(d["k"])
        res.append(("R9", "B3_h8", "lemmas_M_runs/lemma6_sector_M3_rp0.1_1e-6.json", "NOTE" if ok else "FAIL",
                    f"b8m3_h8.py copies rho_S = {m1.group(1)} (record {rho_rec:.6g}), w_min = {m1.group(2)} (record {wmin_rec:.6g}), k = {m1.group(3)} from lemma S at r_p = {d['rp']}, box {d['box']}; "
                    "the chain's lemma S is at r_p = 0.110. Valid anyway: the arc (arg z <= 1.87, |z| <= n^-0.4) lies in D(0.1) inside D(0.110), the analytic solution with the "
                    "expansion Y_N at 0 is one function, and the box 1e-6 holds the 1e-9 and 2e-9 boxes" if m1 else "constants not found"))
    return res


def cmd_kappa():
    r = json.load(open(OPTS["rec"]))
    q = r["kappa"]["Q"]
    ok = q <= float(OPTS["kappa"])
    print(f"measured kappa Q = {q:.9g} (E {r['kappa']['E']:.9g}, l {r['kappa']['l']:.9g}, inv {r['kappa']['inv']:.9g}); B7 takes {OPTS['kappa']}: {'ok' if ok else 'ABOVE'}")
    return 0 if ok else 1


SKIPK = {"sec", "time", "time_utc", "seconds", "lip_seconds", "utc", "argv", "python_flint", "flint", "mutate", "hostname", "sampled", "worst_sampled", "ratio_to_sampled", "sec_back", "sec_fwd"}
SKIPP = {"/start/start", "/start/fpm_sha256"}       # the A(3) box record names the sha256 of fixed_point_M.py that made it (the file was edited since; every number is equal)
KEYS = ("t", "Z", "L0", "lnn", "nu")
EXPECTED = {   # a difference to the stored record that is known and has a cause (tolerance, cause); any other difference fails
    "cx/close_cx_2e-9_U.json": (1e-6, "the chain's close reads the J-arc record over 2e-9; the stored one read the real one (`uniq`)"),
    "cx/start_cx_2e-9.json": (1e-6, "the chain's start reads (H8)(ii) over 2e-9; the stored one read the real one (`uniq`): delta_Phi 3e-7 higher, delta_P 1.7e-7 "
                                    "against 5.6e-9 (bound 1), compared separately", "/delta/P"),
    "cx/b7cx_2e-9_Uchain.json": (1e-5, "the stored record predates fcdec207 (b7cx's complex pass takes the last step over the complex box): N_l 8e-7 higher, "
                                       "kappa_l 1.0000026 (the note's figure) against 1.0000018"),
}
SLOT_TOL = {k: v[0] for k, v in EXPECTED.items()}
SLOT_SKIP = {k: v[2] for k, v in EXPECTED.items() if len(v) > 2}
SLOT_ONLY = {"j1_close_M3_h2.json": ("M", "u", "frame", "anchors"), "cx/h2_cx_2e-9.json": ("M", "u", "frame", "anchors"), "cx/work_2e-9/j1_close_M3_h2.json": ("M", "u", "frame", "anchors")}
BUMP = []
CUR = [""]


def walk(a, b, path, tol, st):
    """compare mine (a) to stored (b); st counts numbers, the largest relative difference and the differences"""
    if path in SKIPP or (CUR[0] in SLOT_SKIP and path.endswith(SLOT_SKIP[CUR[0]])):
        return
    if isinstance(a, dict) and isinstance(b, dict):
        for k, v in a.items():
            if k in SKIPK:
                continue
            if k not in b:
                st["new"].append(path + "/" + k)
                continue
            walk(v, b[k], path + "/" + k, tol, st)
    elif isinstance(a, list) and isinstance(b, list):
        key = next((k for k in KEYS if a and b and all(isinstance(x, dict) and k in x for x in a) and all(isinstance(x, dict) and k in x for x in b)), None)
        if key is not None or (a and b and all(isinstance(x, dict) and any(k in x for k in KEYS) for x in a + b)):
            def tag(x):
                k = next(k for k in KEYS if k in x)
                return (k, round(float(x[k]), 9))
            idx = {tag(x): x for x in b}
            for x in a:
                y = idx.get(tag(x))
                if y is None:
                    st["unmatched"] += 1
                else:
                    st["matched"] += 1
                    walk(x, y, f"{path}[{tag(x)[0]}={x[tag(x)[0]]:g}]", tol, st)
        elif len(a) == len(b):
            for i, (x, y) in enumerate(zip(a, b)):
                walk(x, y, f"{path}[{i}]", tol, st)
        else:
            st["diff"].append((path, f"length {len(a)} against {len(b)}"))
    elif isinstance(a, bool) or isinstance(b, bool) or a is None or b is None:
        if a != b:
            st["diff"].append((path, f"{a} against {b}"))
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if BUMP and not BUMP[0]["done"] and BUMP[0]["slot"] == CUR[0] and path == BUMP[0]["path"] and a != 0:
            a = a * (1 + 1e-6)                                    # control: one stored number moved by 1e-6 of itself
            BUMP[0].update(done=True, where=f"{CUR[0]} {path}: {a / (1 + 1e-6)!r}")
        st["n"] += 1
        rel = abs(a - b) / max(abs(b), 1e-300) if a != b else 0.0
        st["maxrel"] = max(st["maxrel"], rel)
        if rel > tol:
            st["diff"].append((path, f"{a!r} against {b!r} (relative {rel:.2e})"))
    elif isinstance(a, str) and isinstance(b, str):
        if a != b:
            st["diff"].append((path, f"{a[:60]!r} against {b[:60]!r}"))
    elif type(a) is not type(b):
        st["diff"].append((path, f"type {type(a).__name__} against {type(b).__name__}"))


def cmd_compare():
    run = OPTS["run"]
    raw = OPTS.get("raw")
    tol0 = float(OPTS.get("tol", "1e-12"))
    if OPTS.get("mutate") == "bump":
        BUMP.append(dict(done=False, slot=OPTS.get("slot", "j1_close_M3_flow_0.00855.json"), path=OPTS.get("path", "/norm_R")))
    links = MAP.parse_links(today=False)
    bad, nrec, ntot, worst = 0, 0, 0, 0.0
    for lk in links:
        for slot in lk["writes"]:
            mine = os.path.join(run, slot)
            if not os.path.exists(mine):
                print(f"MISSING {slot}: written by {lk['id']}, not in the run")
                bad += 1
                continue
            sp, note = MAP.stored_file(slot, raw)
            if slot.startswith("cx/b8/") and slot not in MAP.STORED_RAW:
                sp, note = None, "stored at b = 1.5e-9 only (another box)"
            if slot == "b8m3_h8_uniq_d0_2.43e7.json":
                sp, note = None, "the stored list j1_close_M3_h8.json is its `records` (compared there)"
            if sp is None or not os.path.exists(sp) or sp.endswith(".log"):
                print(f"NOSTORED {slot:50s} {note or 'no stored record'}")
                continue
            tol = SLOT_TOL.get(slot, tol0)
            CUR[0] = slot
            if slot.endswith(".csv"):
                a = [r for r in csv.DictReader(open(mine))]
                b = [r for r in csv.DictReader(open(sp)) if fnum(r["box"]) == fnum(a[0]["box"])]
                st = dict(n=0, maxrel=0.0, diff=[], new=[], unmatched=0, matched=0)
                for k, v in a[0].items():
                    st["n"] += 1
                    if b[0].get(k) != v:
                        st["diff"].append((k, f"{v} against {b[0].get(k)}"))
            else:
                A, Bd = MAP.load_json(mine), MAP.load_json(sp)
                if isinstance(Bd, dict) and slot.endswith("j1_close_M3_h8.json"):
                    Bd = Bd
                if isinstance(A, dict) and isinstance(Bd, list) and slot.endswith(".jsonl"):
                    Bd = Bd[0] if len(Bd) == 1 else Bd
                if slot in SLOT_ONLY:
                    A = {k: A[k] for k in SLOT_ONLY[slot] if k in A}
                if slot == "b7_M3_result_Tustar.json":                        # the stored record was run with kappa = 1; the 1.0001 one is in b7_M3_complex_b7.json
                    Bd = dict(MAP.load_json(os.path.join(TREE, "b7_M3_complex_b7.json"))["kappa1.0001_Uchain"], **{k: Bd[k] for k in ("Nl_rows", "nV", "nVi", "polyR", "relmar", "Ynorm", "x_F", "C7") if k in Bd})
                st = dict(n=0, maxrel=0.0, diff=[], new=[], unmatched=0, matched=0)
                walk(A, Bd, "", tol, st)
            nrec += 1
            ntot += st["n"]
            worst = max(worst, st["maxrel"])
            state = "DIFF" if st["diff"] else ("EXPECTED" if slot in EXPECTED and st["maxrel"] > 0 else "equal")
            bad += 1 if st["diff"] else 0
            ex = f"; rows matched {st['matched']}, not in the stored record {st['unmatched']}" if st["matched"] or st["unmatched"] else ""
            print(f"{state:7s} {slot:52s} {st['n']:6d} numbers, largest relative difference {st['maxrel']:.2e} (tol {tol:g}){ex}" + (f"; new keys {len(st['new'])}" if st["new"] else ""))
            for p, t in st["diff"][:4]:
                print(f"        {p}: {t}")
            if slot in EXPECTED and st["maxrel"] > 0:
                print(f"        cause: {EXPECTED[slot][1]}")
    if BUMP:
        print("MUTATION bump: one number x (1 + 1e-6): " + str(BUMP[0].get("where")) + (" (caught)" if bad and BUMP[0]["done"] else " (NOT caught)"))
        if not BUMP[0]["done"]:
            return 3
    od = os.path.join(os.path.dirname(os.path.abspath(run)), "done.txt")
    if os.path.exists(od):
        secs, t0, t1 = 0, None, None
        for ln in open(od):
            p = ln.split()
            if len(p) >= 5 and p[1] == "exit" and p[3] == "sec":
                secs += int(p[4])
            if p and p[0] in ("start", "end"):
                t = " ".join(p[1:3])
                t0 = t if p[0] == "start" and t0 is None else t0
                t1 = t if p[0] == "end" and t1 is None else t1                 # the first pass; a resumed pass adds its own start and end
        print(f"time: the links' own times add to {secs} s = {secs / 3600:.2f} h on one process each; the run's wall time from {t0} to {t1}")
    print(f"{nrec} records compared, {ntot} numbers, largest relative difference {worst:.2e}; {bad} differ")
    return 1 if bad else 0


def cmd_trace():
    """the data files each link opened (OUT/trace/<link>.trace) against its declared reads and writes: an undeclared one, or a declared one never opened, fails"""
    run = os.path.abspath(OPTS["run"])
    out = os.path.dirname(run)
    links = MAP.parse_links(today=False)
    bad = 0
    for lk in links:
        tf = os.path.join(out, "trace", lk["id"] + ".trace")
        if not os.path.exists(tf):                              # a link that opened no data file leaves no trace file
            decl = {x.lstrip("@").split("#")[0] for x in lk["reads"]} | set(lk["writes"])
            print(f"{'ok' if not decl else 'FAIL':5s} {lk['id']:15s} no data file opened" + (f"; declared: {sorted(decl)}" if decl else ""))
            bad += 1 if decl else 0
            continue
        rd, wr, outside = set(), set(), set()
        for ln in open(tf):
            m, p = ln.rstrip("\n").split("\t", 1)
            if not p.startswith(run + "/"):
                if "/choptuik-large-d-raw/" in p:                    # a stored record the program finds by a path of its own: declared as @RAW/...
                    rd.add("RAW/" + p.split("/choptuik-large-d-raw/", 1)[1])
                elif not p.startswith((out + "/", sys.prefix, "/proc", "/sys", "/usr")) and "site-packages" not in p:
                    outside.add(p)                                   # a data file outside the run folder: a read of the tree by an absolute path
                continue
            rel = os.path.relpath(p, run)
            if os.path.basename(rel).startswith(("A1_box",)) or rel.endswith(".log"):
                continue
            (wr if m == "W" else rd).add(rel)
        decl_r = {x.lstrip("@").split("#")[0] for x in lk["reads"]}
        opt = {x for x in decl_r if x.startswith("RAW/")}                              # optional: a run without the raw-data repository finds none
        if OPTS.get("mutate") == "undeclare" and lk["id"] == "J11_close":          # control: one read of `close` left out of the map
            decl_r.discard("j1_close_M3_seg_0.00855.json")
        decl_w = set(lk["writes"])
        rd -= wr
        und, unopened = sorted(rd - decl_r), sorted(decl_r - rd - opt)
        undw, unw = sorted(wr - decl_w), sorted(decl_w - wr)
        st = "ok" if not (und or unopened or undw or unw or outside) else "FAIL"
        bad += st == "FAIL"
        print(f"{st:5s} {lk['id']:15s} reads {len(rd)}, writes {len(wr)}" + (f"; opened, not declared: {und}" if und else "") + (f"; declared, never opened: {unopened}" if unopened else "") +
              (f"; written, not declared: {undw}" if undw else "") + (f"; declared, not written: {unw}" if unw else "") + (f"; opened outside the run: {sorted(outside)[:3]}" if outside else ""))
    return 1 if bad else 0


def h8_list(d):
    """the records of a b8m3_h8.py json: a list (older writer, the stored j1_close_M3_h8.json) or {meta, records} (the writer of this checkout)"""
    return d["records"] if isinstance(d, dict) else d


def cmd_h8list():
    """j1_close_M3.py start reads (H8)'s records as a list; b8m3_h8.py writes {meta, records}"""
    d = json.load(open(OPTS["rec"]))
    json.dump(h8_list(d), open(OPTS["out"], "w"), indent=1)
    print(f"{len(h8_list(d))} records of L0 = " + ",".join(f"{r['L0']:g}" for r in h8_list(d)))
    return 0


def cmd_rvb7():
    """the second reader's b7 (b7_M3_check.py) with its ell~ replaced by B7(3)'s (the sup rows of the record --rec): everything after `--` goes to it"""
    import subprocess
    rec = json.load(open(OPTS["rec"]))
    rest = sys.argv[sys.argv.index("--") + 1:]
    cmd = [sys.executable, os.path.join(HERE, "b7_M3_check.py"), "b7"] + rest + ["--L=" + ",".join(repr(x) for x in rec["Nl_rows"]), "--out=" + OPTS["out"]]
    r = subprocess.run(cmd)
    return r.returncode


def cmd_kframe():
    """the column phases of j1_labelflow_M3_rev.eigen_frame at lemma S(3)'s centre (b7_M3_check.py's --vref): the frame the stored I + R~ is in"""
    sys.argv = [sys.argv[0], "--M=3"]
    import j1_labelflow_M3_rev as R
    S = R.lemma_S(OPTS.get("rp", "0.110"), OPTS.get("box", "1e-9"), "centre", OPTS.get("tubefac", "5781"))
    G, _ = R.generator(S)
    lam, V, Vi, gap = R.eigen_frame(G)
    f = lambda x: [float(x.real.mid()), float(x.imag.mid())]
    json.dump(dict(lam=[f(x) for x in lam], V=[[f(V[i, j]) for j in range(V.ncols())] for i in range(V.nrows())]), open(OPTS["out"], "w"))
    print(f"frame of the generator of lemma S(3) (r_p {OPTS.get('rp', '0.110')}): eigenvalues " + ", ".join(f"{f(x)[0]:.7f}{f(x)[1]:+.7f}i" for x in lam))
    return 0


def main():
    return dict(rvb7=cmd_rvb7, kframe=cmd_kframe, check=cmd_check, kappa=cmd_kappa, h8list=cmd_h8list, compare=cmd_compare, trace=cmd_trace)[CMD]()


if __name__ == "__main__":
    sys.exit(main())
