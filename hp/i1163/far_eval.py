#!/usr/bin/env python3
"""#1163: F and one Newton step of the far points' target system (h13 outer 0, kmax 23) at a given state, run with the
far point's own code and kernel (choptuik-nk/hp 16166226, hpkernel site_A_d50k, HP_EXACT_RECIP=1 HP_EXACT_DMAT=1
HP_HORIZON_RELAXED=1, --inner nk --target nk), through the objects form_s.cmd_release_ls builds at its first outer step.

    python3 -I far_eval.py F    OUT.jsonl STATE [STATE ...] [--tag=a,b]
    python3 -I far_eval.py b3   OUT.jsonl BASE.npz PERT.npz [PERT.npz ...] [--tag=a,b]
    python3 -I far_eval.py step OUT.jsonl STATE --step_out=step_X.npz [--pc=PC.npz] [--pc_save=PC.npz] [--tag=X]

Common: --threads=6, --far_hp=DIR (the far point's hp), --far_site=DIR (its hpkernel), --harm=13 --kmax=23.
F: one octo-double residual of the target system (kfreeze HARM, p1 harmonics HARM+2..KMAX held at the state's own values)
per state; max |F| overall and per equation block (form_s.blocks_s), the phase row last.
b3: F at BASE and at each PERT (same layout and held values), and the difference product J u (octo-double forward
difference, hexp 210) at BASE for u = PERT - BASE, against F(PERT) - F(BASE); its control is the product's mutate "scale"
(J u times 1 + 1e-3), which must read worse.
step: F, then one NK.step (never repeated); the step's size per block, p1's harmonics 1-13, dh (harmonic HARM, as the
far point logs it) and dDelta; then B4: |F + J d| / |F| with the central difference product at hexp 190 (a different
product from the one that solved it), its control d times (1 + 1e-6) through the same code. --pc: a saved
preconditioner attached by hand (its layout hash against the state's is logged), --pc_save: where a preconditioner
formed here is written. The record logs the preconditioner's state, whether it was reused, refreshed, and the products.
The output paths are the caller's: put them in a task folder of the raw-data repository.
"""
import hashlib
import json
import os
import platform
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
HP_COMMIT = "16166226"
ENV = dict(HP_EXACT_RECIP="1", HP_EXACT_DMAT="1", HP_HORIZON_RELAXED="1", OPENBLAS_NUM_THREADS="1")


def opt(name, default=None):
    for a in sys.argv[1:]:
        if a.startswith(f"--{name}="):
            return a.split("=", 1)[1]
    return default


def positional():
    return [a for a in sys.argv[2:] if not a.startswith("--")]


# the far point's environment, set before numpy and the kernel load; the far point's hp first on the path, as its
# `cd $HP` made it, and nothing from this script's directory (the far modules' names include `common`, `fit`)
for _k, _v in ENV.items():
    os.environ[_k] = _v
FAR_HP = os.path.abspath(opt("far_hp", os.path.join(HERE, "far", "hp")))
FAR_SITE = opt("far_site", "/Users/nathan/Source/choptuik-1163-far/site")
sys.path[:] = [FAR_HP, FAR_SITE] + [p for p in sys.path if os.path.abspath(p or ".") not in (HERE, os.getcwd())]

import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import form_s  # noqa: E402
import form_s_nk as fnk  # noqa: E402
from form_s import HeldS, blocks_s, groups_s, make_solver_s  # noqa: E402
from octo_corrector import delta_digits, load_o  # noqa: E402
from pinning import band_coeffs, band_field  # noqa: E402

HARM = int(opt("harm", "13"))
KMAX = int(opt("kmax", "23"))
THREADS = int(opt("threads", "6"))
EQ = ["centre", "seg1", "seg2", "seg3", "seg4", "horizon"]


def utc():
    return time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())


_STATIC = {}


def provenance():
    """the run's provenance; the kernel's switches are read at each call (HP_EXACT_DMAT is applied when a solver is made)"""
    if _STATIC:
        return dict(_STATIC, kernel_info=form_s.kernel_info())
    import hpkernel
    files = {f: form_s.git_blob(os.path.join(FAR_HP, f)) for f in ("form_s.py", "form_s_nk.py", "octo_corrector.py",
                                                                    "pinning.py")}
    files["hpkernel/driver.py"] = form_s.git_blob(os.path.join(os.path.dirname(hpkernel.__file__), "driver.py"))
    so = [f for f in os.listdir(os.path.dirname(hpkernel.__file__)) if f.endswith(".so")][0]
    sha = hashlib.sha256(open(os.path.join(os.path.dirname(hpkernel.__file__), so), "rb").read()).hexdigest()
    md = {}
    try:
        import multidouble
        md["file"] = multidouble.__file__
        from importlib.metadata import version
        md["version"] = version("multidouble")
    except Exception as e:
        md["error"] = str(e)
    _STATIC.update(hp_commit=HP_COMMIT, hp_blobs=files,
                   kernel=dict(file=os.path.join(os.path.dirname(hpkernel.__file__), so), sha256=sha), multidouble=md,
                   env={k: os.environ.get(k) for k in ENV}, threads=THREADS, nice=os.nice(0),
                   python=sys.version.split()[0], argv=sys.argv, harm=HARM, kmax=KMAX)
    return dict(_STATIC, kernel_info=form_s.kernel_info())


def write(path, rec):
    rec = dict(rec, utc=utc())
    with open(path, "a") as fh:
        fh.write(json.dumps(rec) + "\n")


class Sys:
    """one state and release_ls's target system at it: HeldS over the kfreeze-HARM solver, the held values read from the
    state's own p1 (form_s.cmd_release_ls's construction)"""

    def __init__(self, path, s_tg=None):
        self.path = path
        self.z8, self.meta = load_o(path)
        meta = self.meta
        self.M, self.nodes = int(meta["M"]), list(meta["nodes"])
        self.K = len(self.nodes)
        with mp.workdps(60):
            self.D = mp.mpf(meta["D_str"])
        self.n = float(self.D) - 2.0
        held_in = list(range(HARM, KMAX + 1, 2))
        self.held_tg = list(range(HARM + 2, KMAX + 1, 2))
        M = self.M
        co = band_coeffs(np.asarray(self.z8[0])[:M], np.asarray(self.z8[1])[:M], M, held_in, exact=True,
                         rest=[np.asarray(p)[:M] for p in self.z8[2:]])
        self.h8 = band_field(co[1:], self.held_tg, M, parts=8)
        if s_tg is None:
            kw = dict(kt=meta.get("kt", 36), kc=meta["kc"], ks=meta["ks"], threads=THREADS, segs=meta["segs"],
                      mob=meta.get("hmob", 0.0))
            t0 = time.time()
            s0 = make_solver_s(self.D, M, self.nodes, kfreeze=HARM, **kw)
            self.t_build = round(time.time() - t0, 1)
            self.s_tg = HeldS(s0, M, self.K, self.h8)
        else:
            # the same solver for a state of the same layout; its held offset must be the same bits
            self.s_tg, self.t_build = s_tg, 0.0
            h = HeldS(s_tg.s, M, self.K, self.h8)
            if any(not np.array_equal(a, b) for a, b in zip(h.c8, s_tg.c8)):
                raise SystemExit(f"{path}: held offset differs from the base state's; a difference product needs the same")
        self.layout = fnk.layout_hash(meta)
        self.blob = fnk.blob8(self.z8)

    def resid(self, z8=None):
        z = self.z8 if z8 is None else z8
        t0 = time.time()
        F = self.s_tg.residual_s([np.ascontiguousarray(z[q]) for q in range(8)])
        return fnk._o8(fnk.parts_n(F, 8)), round(time.time() - t0, 1)

    def head(self, tag):
        return dict(tag=tag, state=os.path.basename(self.path), state_sha1=form_s.git_blob(self.path), blob8=self.blob,
                    D_str=self.meta["D_str"], layout=self.layout, kfreeze=HARM, held=self.held_tg, M=self.M,
                    Delta=delta_digits(self.z8, 40), t_build=self.t_build)


def fstats(F, M, K):
    v = np.asarray(F[0]) + np.asarray(F[1])
    return dict(Fmax=float(np.abs(v).max()), blocks=dict(zip(EQ + ["phase"], blocks_s(F, M, K))))


def cmd_F(out, paths, tags):
    for p, tg in zip(paths, tags):
        S = Sys(p)
        F, sec = S.resid()
        rec = dict(S.head(tg), event="F", s=sec, prov=provenance(), **fstats(F, S.M, S.K))
        write(out, rec)
        print(f"F {tg}: max|F| {rec['Fmax']:.4e}, blocks "
              + " ".join(f"{k} {v:.2e}" for k, v in rec["blocks"].items()) + f" ({sec} s)", flush=True)


def cmd_b3(out, base, perts, tags):
    S = Sys(base)
    Fb, sec = S.resid()
    rb = fstats(Fb, S.M, S.K)
    write(out, dict(S.head(tags[0]), event="F", s=sec, prov=provenance(), **rb))
    print(f"F {tags[0]}: max|F| {rb['Fmax']:.4e}, blocks " + " ".join(f"{k} {v:.2e}" for k, v in rb["blocks"].items())
          + f" ({sec} s)", flush=True)
    from multidouble import od_axpy
    for p, tg in zip(perts, tags[1:]):
        Q = Sys(p, S.s_tg)
        Fp, sec = Q.resid()
        rp = fstats(Fp, S.M, S.K)
        u = fnk._o8(od_axpy(-1.0, *S.z8, *Q.z8))
        dF = fnk._o8(od_axpy(-1.0, *Fb, *Fp))
        res = {}
        for name, mut in (("real", "none"), ("control_scale", "scale")):
            t0 = time.time()
            jv = fnk.Jvp(S.s_tg, S.z8, Fb, hexp=210, mutate=mut)
            Ju = jv(u)
            diff = fnk._o8(od_axpy(-1.0, *Ju, *dF))
            res[name] = dict(err=fnk.maxabs(diff) / fnk.maxabs(Ju), s=round(time.time() - t0, 1))
        dFb = fstats(dF, S.M, S.K)
        rise = {k: (rp["blocks"][k] / rb["blocks"][k] if rb["blocks"][k] > 0 else None) for k in rp["blocks"]}
        pert = Q.meta.get("perturbed")
        rec = dict(Q.head(tg), event="b3", base=tags[0], perturbed=pert, s=sec, prov=provenance(), **rp, dF=dFb["blocks"],
                   dFmax=dFb["Fmax"], rise=rise, **res)
        write(out, rec)
        print(f"b3 {tg} ({pert}): max|F| {rp['Fmax']:.4e}; |dF| max {dFb['Fmax']:.3e}; J u agreement {res['real']['err']:.3e}, "
              f"control {res['control_scale']['err']:.3e}; rise " + " ".join(f"{k} {v:.3g}" for k, v in rise.items() if v),
              flush=True)


def block_steps(S, d):
    """the step d's size per unknown block in form_s.scale_s's units (p1, p, m, m_h times sqrt(n); c0, c times n), absolute
    and against the block's largest scaled value in the state"""
    M, K, n = S.M, S.K, S.n
    dv = sum(np.asarray(p, dtype=float) for p in d[::-1])
    zv = np.asarray(S.z8[0]) + np.asarray(S.z8[1])
    ys = form_s.scale_s(zv, float(S.D), M, K)
    out = {}
    for nm, sl in groups_s(M, K).items():
        f = np.sqrt(n) if nm in ("p1", "mh") or nm[-1] in "pm" else n
        a = float(np.abs(dv[sl] * f).max())
        out[nm] = dict(abs=a, rel=a / float(np.abs(ys[sl]).max()))
    out["Delta"] = dict(abs=float(abs(dv[-1])), rel=float(abs(dv[-1]) / abs(zv[-1])))
    return out


def harmonic_steps(S, d):
    M = S.M
    ks = list(range(1, HARM + 1, 2))
    co = band_coeffs(np.asarray(d[0])[:M], np.asarray(d[1])[:M], M, ks, exact=True,
                     rest=[np.asarray(p)[:M] for p in d[2:]])
    return {str(k): float(max(abs(a), abs(b))) for k, (a, b) in zip(ks, co)}


def cmd_step(out, path, tag):
    from multidouble import od_axpy
    S = Sys(path)
    F, sec = S.resid()
    rec = dict(S.head(tag), event="F", s=sec, prov=provenance(), **fstats(F, S.M, S.K))
    write(out, rec)
    print(f"F {tag}: max|F| {rec['Fmax']:.4e}, blocks " + " ".join(f"{k} {v:.2e}" for k, v in rec["blocks"].items())
          + f" ({sec} s)", flush=True)
    nk = fnk.NK(os.path.join(os.path.dirname(os.path.abspath(out)), "nk.jsonl"), S.meta, hexp=210, central=False,
                max_products=25, pc_path="", mutate="none", jvp="diff")
    pcinfo = dict(attached=None)
    if opt("pc"):
        nk.pc = fnk.Pc.load(opt("pc"))
        pcinfo = dict(attached=os.path.basename(opt("pc")), pc_layout=nk.pc.meta.get("layout"),
                      layout_equal=nk.pc.meta.get("layout") == S.layout, pc_state=nk.pc.meta.get("state"),
                      pc_kfreeze=nk.pc.meta.get("kfreeze"), pc_formed_utc=nk.pc.meta.get("utc"),
                      pc_state_is_this_state=nk.pc.meta.get("state") == S.blob)
    pc0 = nk.pc
    refresh0 = nk.counts["refresh"]
    t0 = time.time()
    print(f"step {tag}: NK.step starts {utc()} UTC (preconditioner {'attached' if pc0 else 'to be formed at first use'})",
          flush=True)
    d = nk.step(S.s_tg, S.z8, F, HARM, f"{tag} h{HARM} outer 0 target")  # once per state, never repeated
    ts = round(time.time() - t0, 1)
    dd = float(np.asarray(d[0])[-1])
    hs = harmonic_steps(S, d)
    bs = block_steps(S, d)
    if opt("step_out"):
        from octo_corrector import save_o
        save_o(opt("step_out"), d, dict(source=os.path.basename(path), tag=tag, kind="step d, J d = -F"))
    pcrec = dict(pcinfo, formed_here=nk.counts["refresh"] > refresh0, refreshes=nk.counts["refresh"] - refresh0,
                 products=nk.counts["products"], jvp_resid=nk.counts["jvp_resid"], t_jvp=round(nk.counts["t_jvp"], 1),
                 t_form=round(nk.counts["t_form"], 1), pc_final_state=nk.pc.meta.get("state"),
                 pc_final_state_is_this_state=nk.pc.meta.get("state") == S.blob, pc_final_t_jac=nk.pc.meta.get("t_jac"),
                 pc_final_utc=nk.pc.meta.get("utc"))
    if opt("pc_save") and nk.counts["refresh"] > refresh0:
        nk.pc.save(opt("pc_save"))
        pcrec["pc_saved"] = os.path.basename(opt("pc_save"))
    write(out, dict(S.head(tag), event="step", s=ts, prov=provenance(), F=rec["Fmax"], dh=hs[str(HARM)], dDelta_full=dd,
                    harmonics=hs, blocks_step=bs, pc=pcrec))
    print(f"step {tag}: F {rec['Fmax']:.4e}, dh{HARM} {hs[str(HARM)]:.4e}, dDelta {dd:+.5e} ({ts} s); "
          + " ".join(f"{k} {v['abs']:.2e}" for k, v in bs.items()), flush=True)
    # B4: the step against a product that did not make it
    F8 = fnk._o8(F)
    chk = {}
    for name, scale in (("real", None), ("control_1e-6", 1e-6)):
        dx = d if scale is None else fnk._o8(od_axpy(scale, *d, *d))
        t1 = time.time()
        jv = fnk.Jvp(S.s_tg, S.z8, F8, hexp=190, central=True)
        r = fnk._o8(od_axpy(1.0, *jv(dx), *F8))
        chk[name] = dict(ratio=fnk.maxabs(r) / fnk.maxabs(F8), s=round(time.time() - t1, 1))
    write(out, dict(S.head(tag), event="b4", prov=None, **chk))
    print(f"b4 {tag}: |F + J d|/|F| {chk['real']['ratio']:.3e} (bar 1e-20), control d(1+1e-6) "
          f"{chk['control_1e-6']['ratio']:.3e} (above 1e-8 required)", flush=True)


def main():
    if len(sys.argv) < 3 or sys.argv[1] not in ("F", "b3", "step"):
        raise SystemExit(__doc__)
    provenance()
    pos = positional()
    out, rest = pos[0], pos[1:]
    tags = opt("tag", "").split(",") if opt("tag") else [os.path.basename(p)[:-4] for p in rest]
    if sys.argv[1] == "F":
        cmd_F(out, rest, tags)
    elif sys.argv[1] == "b3":
        cmd_b3(out, rest[0], rest[1:], tags)
    else:
        cmd_step(out, rest[0], tags[0])
    return 0


if __name__ == "__main__":
    sys.exit(main())
