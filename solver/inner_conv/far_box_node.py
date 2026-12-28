#!/usr/bin/env python3
"""far_box_node.py: one node of the box run at full size: the constants of the block by the FFT section and the float b_N product, timed by part (#89, proof/A_far_box.md section 5).

    far_box_node.py run --center=C --fields=F --fields_x=FX --J= --M= --M2= --Lm= --N1= --J0= --out=OUT.json [--enclose=1 --tmp=DIR] [--ref=blk_full3.json]
        enclose=1 first makes the two enclosures of the centre's fields (far_weighted_cert.py fields, X 1.02 SG 0.2 and X 1.2 SG 0.02) into DIR, in two processes at once, and uses them;
        otherwise F and FX are read. Parts, each timed with the peak resident memory after it: enclosure, section (FFT), float block (X', a_dag, a), b_N (float product with its bound),
        c, d_N, certified a_dag, certified a (exact product), the errors of the section and the FFT rounding bound, bQ, tails, defect of the centre.
    far_box_node.py check [--mutate=nobound|noround|norss]     small case against far_weighted_block.block_constants (the exact b_N): the node's certified constants are not below the
        reference's, and the float product's bound covers the actual difference; exit 1 when a check fails
The certified a and b_N carry a_dag times the FFT's rounding bound of the block rows, c and d_N the bound of all rows (far_box_fft.FFTMats.rounding). Python-flint 0.9.0, numpy."""
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
_argv = sys.argv; sys.argv = sys.argv[:1]
if KW.get("e"):
    import far_box_efix  # noqa: E402
    from fractions import Fraction  # noqa: E402
    far_box_efix.install(Fraction(KW["e"]))
import far_box_bn as bn  # noqa: E402
import far_box_fft as ff  # noqa: E402
import far_weighted_block as fb  # noqa: E402
import far_box_lean as lean  # noqa: E402
sys.argv = _argv
LEAN = KW.get("lean", "0") == "1"
SELF_HASH = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()


def versions():
    import flint
    import scipy
    return dict(python_flint=flint.__version__, flint=getattr(flint, "__FLINT_VERSION__", "?"), numpy=np.__version__, scipy=scipy.__version__, python=platform.python_version(),
                machine=platform.machine(), system=platform.system())


def source_hashes():
    """sha256 of every module loaded from this repository's solver tree (the patched far_weighted_block is hashed as its file plus e)"""
    root = os.path.abspath(os.path.join(HERE, ".."))
    return {n: hashlib.sha256(open(m.__file__, "rb").read()).hexdigest() for n, m in sorted(sys.modules.items())
            if getattr(m, "__file__", None) and os.path.abspath(m.__file__).startswith(root) and os.path.isfile(m.__file__)}


def rss_div(platform=sys.platform):
    """ru_maxrss is in bytes on macOS and in kB elsewhere"""
    return 2.0 ** 30 if platform == "darwin" and MUTATE != "norss" else 2.0 ** 20


def rss_gib():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / rss_div()


class Log:
    """parts with seconds and the process's peak resident GiB after each part"""
    def __init__(s, path): s.rows = []; s.path = path; s.t0 = time.time()

    def part(s, name, t0, **kw):
        row = dict(part=name, s=time.time() - t0, peak_gib=rss_gib(), **kw); s.rows.append(row)
        print(f"[{time.time() - s.t0:8.0f} s] {name}: {row['s']:.1f} s, peak {row['peak_gib']:.2f} GiB" + "".join(f", {k} {v}" for k, v in kw.items()), flush=True)
        if s.path: json.dump(s.rows, open(s.path + ".parts", "w"), indent=1, default=float)


def enclose(center, tmp, threads, py):
    """both enclosures at once; returns (path F, path FX, seconds, peak GiB of the larger process)"""
    env = dict(os.environ, OMP_NUM_THREADS=str(threads)); outs = []; ps = []; t0 = time.time()
    for tag, X, SG in (("f", 1.02, 0.2), ("fx", 1.2, 0.02)):
        out = os.path.join(tmp, f"{tag}.pkl"); outs.append(out)
        ps.append(subprocess.Popen([py, "-u", os.path.join(HERE, "far_weighted_cert.py"), "fields", f"--center={center}", "--N=200", "--L=160", f"--X={X}", f"--SG={SG}", f"--out={out}"],
                                   stdout=open(os.path.join(tmp, tag + ".log"), "w"), stderr=subprocess.STDOUT, env=env, cwd=HERE))
    rc = [p.wait() for p in ps]
    if any(rc): raise SystemExit(f"enclosure failed, exit codes {rc}")
    return outs[0], outs[1], time.time() - t0, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / rss_div()


def node_constants(mt, J, M, M2, Lm, J0, fl, log, sw=2.0, mutate=None, probe=None):
    """a, a_dag, b_N, c, d_N of the section mt (a far_box_fft.FFTMats): float64 and certified, the certified ones with the errors of far_weighted_block.errors, the FFT rounding bound
    and b_N's float product bound; as far_weighted_block.block_constants, with b_N by bn.product_float in place of the exact product"""
    fwh = fb.fwh; wf = fwh.wfun("H", sw, float(J0)); t0 = time.time(); W = fwh.Whole(mt, J, M, wf); dag_f, a_f = W.block(); n = W.n; X, wB = W.X, W.wB
    out = dict(J=J, M=M, M2=M2, Lm=Lm, J0=J0, n=n, nc=mt.nc, rows=len(mt.jr)); out["float"] = dict(a=a_f, a_dag=dag_f)
    log.part("float block (X', a_dag, a)", t0, n=n)
    t0 = time.time(); Xw = X * wB[:, None] / wB[None, :]; ub, _ = fb.op_upper(Xw); a_dag = ub + fb.wround(Xw); log.part("certified a_dag", t0, a_dag=a_dag)
    t0 = time.time(); a_hat = fb.residual_upper(X, W.Mx, wB); log.part("certified a (exact product)", t0, a_hat=a_hat)
    t0 = time.time(); idx = W.cx[W.cx < mt.nc - 1]; parts = []; extra = 0.0
    for sg in (1, -1):
        Vb = W.cols(idx, sg, W.rb); G, bd, _ = bn.product_float(X[:, :n], Vb, wB, W.wc[idx], mutate=("nobound" if mutate == "nobound" else None)); parts.append(G); extra += bd
    if mutate == "nobound": extra = 0.0
    if probe is not None: probe.update(W=W, idx=idx, bound=extra, G=np.concatenate(parts, axis=1))
    G = np.concatenate(parts, axis=1); out["float"]["bN"] = fwh.opnorm(G); log.part("b_N float product and its bound", t0, product_bound=extra)
    t0 = time.time(); ub, _ = fb.op_upper(G); bN_hat = ub + extra; log.part("b_N Gram test", t0, bN_hat=bN_hat)
    t0 = time.time(); out["float"]["c"] = W.c_norm(); Cm = fb.dense_sym(W, W.rf, W.cb[W.cb < mt.nc - 1], True)
    ub, _ = fb.op_upper(Cm); c_hat = ub + fb.wround(Cm); log.part("c", t0, c_hat=c_hat)
    t0 = time.time(); out["float"]["dN"] = W.d_norm()
    if LEAN: d_hat = lean.op_upper_lean(lambda: fb.dense_sym(W, W.rf, idx, False))[0]
    else: Dm = fb.dense_sym(W, W.rf, idx, False); ub, _ = fb.op_upper(Dm); d_hat = ub + fb.wround(Dm); del Dm
    log.part("d_N", t0, d_hat=d_hat, lean=LEAN)
    out["hat"] = dict(a=a_hat, a_dag=a_dag, bN=bN_hat, c=c_hat, dN=d_hat)
    t0 = time.time(); E = fb.errors(fl, mt, J, M, M2, Lm, J0, sw); out["err"] = E; log.part("errors of the section", t0)
    t0 = time.time(); wr = wf(mt.jr, mt.mr); wc = np.append(wf(*mt.cols), 1.0); keep = np.ones(mt.nc, bool)
    wrow = float(wr.max()); wrow_blk = float(wr[(mt.jr <= J) & (np.abs(mt.mr) <= M)].max())
    f_all, _ = mt.rounding(wrow, wc, keep); f_blk, _ = mt.rounding(wrow_blk, wc, keep)
    if mutate == "noround": f_all = f_blk = 0.0
    out["fft"] = dict(rounding_allrows=f_all, rounding_blockrows=f_blk, P=mt.P, Q=mt.Q, eps=mt.eps); log.part("FFT rounding bound", t0, blockrows=f_blk, allrows=f_all)
    core = E["round"] + E["iter"] + E["field"]; om = E["round_omega"] + E["iter_omega"] + E["field_omega"]
    e_bb = np.hypot(core + E["leave_bb"], om + E["leave_omega_b"]) + f_blk; e_N = core + E["leave_blk"] + f_blk
    e_c = np.hypot(core + E["leave_out_b"], om + E["leave_omega"]) + f_all; e_d = core + E["leave_out"] + f_all
    if probe is not None: probe.update(core=core, om=om, E=E, f_blk=f_blk, f_all=f_all, e_bb=e_bb)
    out["cert"] = dict(a=a_hat + a_dag * e_bb, a_dag=a_dag, bN=bN_hat + a_dag * e_N, c=c_hat + e_c, dN=d_hat + e_d)
    out["errs_used"] = dict(e_bb=float(e_bb), e_N=float(e_N), e_c=float(e_c), e_d=float(e_d)); return out


def run():
    J, M, M2, Lm, N1, J0 = (int(KW[k]) for k in ("J", "M", "M2", "Lm", "N1", "J0")); sw = float(KW.get("s", 2.0)); log = Log(KW.get("out")); T0 = time.time()
    center, fields, fields_x = KW["center"], KW.get("fields"), KW.get("fields_x"); threads = int(os.environ.get("OPENBLAS_NUM_THREADS", "1"))
    if KW.get("enclose") == "1":
        t0 = time.time(); fields, fields_x, sec, pk = enclose(center, KW["tmp"], threads, sys.executable); log.rows.append(dict(part="enclosure (two processes)", s=sec, peak_gib=pk)); print(f"enclosure: {sec:.1f} s, peak {pk:.2f} GiB of the larger process", flush=True)
    t0 = time.time(); fl = fb.load_fields(fields); res = fb._Unpickler(open(fields, "rb")).load(); resx = fb._Unpickler(open(fields_x, "rb")).load(); log.part("load the fields", t0)
    ff.FFTMats.fft = "own"; ff.FFTMats.cap = float(KW.get("cap", 3e-14)); ff.FFTMats.group = int(KW.get("group", 24))
    t0 = time.time(); mt = ff.FFTMats(fb.FloatFields(fl, N1), J, M2, Lm, N1, tol=1e-15); log.part("section (FFT)", t0, P=mt.P, Q=mt.Q, nc=mt.nc)
    out = node_constants(mt, J, M, M2, Lm, J0, fl, log, sw, MUTATE)
    t0 = time.time(); sig = tuple(float(v) for v in KW.get("sigmas", "0.05,0.1,0.15,0.19").split(","))
    bq = fb.d1_cut(res, out["hat"]["a_dag"], J0, M, M2, sig, int(sw)); out["bQ_cert"] = bq; out["bQ_float"] = fb.float_d1(center, J, M, M2, J0, out["float"]["a_dag"], sig, sw, N1=N1); log.part("bQ", t0)
    t0 = time.time(); out["tail"] = fb.tail_rows(res, resx, J, M, M2, Lm, N1, J0, sig, int(sw)); out["y0"] = {str(k): v for k, v in fb.y0_cert(res, [J0], int(sw)).items()}
    out["y0_float"] = fb.fwh.centre(center, J0s=(float(J0),))[f"H{float(J0):g}"]; log.part("tails and defect of the centre", t0)
    out["time"] = {r["part"]: r["s"] for r in log.rows}; out["time"]["total"] = time.time() - T0; out["parts"] = log.rows; out["rss_gib"] = rss_gib()
    out["meta"] = dict(code=SELF_HASH, center=hashlib.sha256(open(center, "rb").read()).hexdigest(), threads=threads, e=KW.get("e", "1/98"), omega=repr(float(fl.omega)), rho="1/25", sources=source_hashes(), versions=versions(), host=platform.node())
    if "ref" in KW:
        ref = json.load(open(KW["ref"]))["float"]; out["vs_ref"] = {k: (out["float"][k], ref[k], out["float"][k] - ref[k]) for k in ("a_dag", "bN", "c", "dN")}
        for k, v in out["vs_ref"].items(): print(f"vs blk_full3 float {k}: new {v[0]:.10g} old {v[1]:.10g} diff {v[2]:.3g}")
    if "out" in KW: json.dump(out, open(KW["out"], "w"), indent=1, default=float)
    print("certified", {k: float(v) for k, v in out["cert"].items()}); print(f"total {out['time']['total']:.1f} s, peak {out['rss_gib']:.2f} GiB"); return 0


def check():
    """the node's constants on the small case against the exact-product block constants, with the same section settings"""
    J, M, M2, Lm, N1, J0 = 8, 5, 11, 40, 20, 45; fields = KW["fields"]; fl = fb.load_fields(fields); bad = []
    def ok(name, cond, val):
        print(f"{'ok  ' if cond else 'FAIL'} {name}: {val}", flush=True)
        if not cond: bad.append(name)
    ff.FFTMats.fft = "own"; mt = ff.FFTMats(fb.FloatFields(fl, N1), J, M2, Lm, N1, tol=1e-15); ref = fb.block_constants(fb.section(fl, J, M, M2, Lm, N1), J, M, M2, Lm, J0, 2.0, fl)
    probe = {}; out = node_constants(mt, J, M, M2, Lm, J0, fl, Log(None), 2.0, MUTATE, probe)
    W = probe["W"]; Ge = np.concatenate([fb.exact_matmul(W.X[:, :W.n], W.cols(probe["idx"], sg, W.rb))[0] * W.wB[:, None] / W.wc[probe["idx"]][None, :] for sg in (1, -1)], axis=1)
    act = float(np.linalg.norm(probe["G"] - Ge, 2)); ok("b_N: the float product's bound covers its actual error", act <= probe["bound"], (act, probe["bound"]))
    f_blk_ref = mt.rounding(float(W.wr[W.rb].max()), np.append(W.wf(*mt.cols), 1.0), np.ones(mt.nc, bool))[0]
    E = probe["E"]; e0 = np.hypot(probe["core"] + E["leave_bb"], probe["om"] + E["leave_omega_b"])
    ok("a: the certified error includes the FFT rounding bound of the block rows", probe["e_bb"] - e0 >= f_blk_ref * (1 - 1e-9) > 0, (probe["e_bb"] - e0, f_blk_ref))
    for k in ("a_dag", "bN", "c", "dN"):
        ok(f"certified {k} not below the exact-product reference's float value", out["cert"][k] >= ref["float"][k] * (1 - 1e-12), (out["cert"][k], ref["float"][k]))
    ok("float b_N within the certified one", out["float"]["bN"] <= out["cert"]["bN"], (out["float"]["bN"], out["cert"]["bN"]))
    ok("the product bound is below 1e-6 of b_N", out["hat"]["bN"] - ref["hat"]["bN"] < 1e-6 * max(ref["hat"]["bN"], 1e-300), (out["hat"]["bN"], ref["hat"]["bN"]))
    ok("the peak memory is read in GiB on macOS (bytes) and on Linux (kB)", rss_div("darwin") == 2.0 ** 30 and rss_div("linux") == 2.0 ** 20, (rss_div("darwin"), rss_div("linux")))
    print("exit", 1 if bad else 0); return 1 if bad else 0


if __name__ == "__main__":
    cmd = POS[0] if POS else ""
    if cmd == "run": sys.exit(run())
    if cmd == "check": sys.exit(check())
    print(__doc__); sys.exit(2)
