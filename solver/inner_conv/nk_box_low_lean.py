#!/usr/bin/env python3
"""nk_box_low_lean.py: run an interval of nk_box_second.py in less memory, with the same arithmetic (review of #361).

The program holds DF's interpolation nodes, their interpolant and the products of the block at once: 8 to 11 GB at
J = 60 to 72 (its logs).  This wrapper imports the program, rewrites two of its methods by text replacement and runs its
main().  Every float operation is the same and in the same order, so the record equals the one the program writes
(apart from the times and the BLAS's last digits).  Each replacement is asserted to match once, so a changed program
stops this one instead of running something else.

    nk_box_low_lean.py interval K --centre=FILE --out=DIR [the program's options] [--spill=DIR] [--vmem=GB]

--spill puts the interpolant Pk (PD + 1 arrays of n x columns, complex) in memory-mapped files of that folder (the
files are removed at the end); without it Pk stays in memory.  What changes:
  interpolate: sum |W| |Phi_node| is formed here, and the node arrays are freed before near() runs;
  near:        the arrays D_k of the block products are formed again where they are used (a window of PA + 1)
               instead of kept, and absPhi is the one formed in interpolate.
--vmem sets the address-space limit (default 7 GB), so a run that needs more stops with a MemoryError.
Nothing else is touched; the probe is not available here."""
import inspect
import os
import sys
import textwrap

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np                      # noqa: E402
import nk_box_second as m               # noqa: E402

EDITS = {
    "interpolate": [
        ("        s.Pk = [sum(s.Wm[k, i] * s.Phi_nodes[i] for i in range(PD + 1)) for k in range(PD + 1)]\n",
         "        s.Pk = []\n"
         "        for k in range(PD + 1):\n"
         "            v = sum(s.Wm[k, i] * s.Phi_nodes[i] for i in range(PD + 1))\n"
         "            if SPILL:\n"
         "                mm = np.lib.format.open_memmap(os.path.join(SPILL, f'Pk_{k}.npy'), mode='w+', dtype=v.dtype, shape=v.shape)\n"
         "                mm[...] = v; mm.flush(); v = mm\n"
         "            s.Pk.append(v)\n"
         "        s.absPhi = np.zeros((s.blk.n - 1, 1 + len(s.nus) * (s.cfg.J + 2)))\n"
         "        for i in range(PD + 1):\n"
         "            s.absPhi += np.abs(s.Wm[:, i]).sum() * np.abs(s.Phi_nodes[i])\n"
         "        del s.Phi_nodes\n"),
    ],
    "near": [
        ("        Dk = []\n        for k in range(PD + 1):\n            D = np.zeros((n, nc), complex); D[:n - 1] = -s.Pk[k]\n"
         "            if k == 0:\n"
         "                D[row_of[inblk], np.where(inblk)[0]] += 1\n"
         "                D[blk.ny, 0] -= 1                               # the omega column has no identity part\n"
         "                for c1 in col1: D[blk.ny, c1] += 1\n"
         "            Dk.append(D); absD += np.abs(D)\n",
         "        def mkD(k):\n"
         "            D = np.zeros((n, nc), complex); D[:n - 1] = -s.Pk[k]\n"
         "            if k == 0:\n"
         "                D[row_of[inblk], np.where(inblk)[0]] += 1\n"
         "                D[blk.ny, 0] -= 1                               # the omega column has no identity part\n"
         "                for c1 in col1: D[blk.ny, c1] += 1\n"
         "            return D\n"
         "        win = {}\n"
         "        def getD(k):\n"
         "            if k not in win:\n"
         "                for old in [j for j in win if j < k - PA]: del win[old]\n"
         "                win[k] = mkD(k)\n"
         "            return win[k]\n"
         "        for k in range(PD + 1): absD += np.abs(mkD(k))\n"),
        ("Ek -= s.A[i] @ Dk[k - i]", "Ek -= s.A[i] @ getD(k - i)"),
        ("absPhi = np.zeros((n - 1, nc))", "absPhi = s.absPhi"),
        ("        for i in range(PD + 1):\n            absPhi += np.abs(s.Wm[:, i]).sum() * np.abs(s.Phi_nodes[i])\n", ""),
    ],
}

SPILL = None


def patch():
    for name, edits in EDITS.items():
        src = textwrap.dedent(inspect.getsource(getattr(m.Interval, name)))
        for old, new in edits:
            # the source is dedented by 4 columns
            old = "\n".join(l[4:] if l.startswith("    ") else l for l in old.split("\n"))
            new = "\n".join(l[4:] if l.startswith("    ") else l for l in new.split("\n"))
            assert src.count(old) == 1, f"{name}: text to replace found {src.count(old)} times: {old[:60]!r}"
            src = src.replace(old, new)
        m.__dict__["SPILL"] = SPILL
        m.__dict__["os"] = os
        exec(src, m.__dict__)
        setattr(m.Interval, name, m.__dict__.pop(name))


def main():
    global SPILL
    import resource
    gb = [a for a in sys.argv[1:] if a.startswith("--vmem=")]
    lim = int(float(gb[0].split("=", 1)[1]) * 2 ** 30) if gb else 7 * 2 ** 30    # address space, a stop before the sprite's
    resource.setrlimit(resource.RLIMIT_AS, (lim, lim))
    args = [a for a in sys.argv[1:] if not a.startswith(("--spill=", "--vmem="))]
    sp = [a for a in sys.argv[1:] if a.startswith("--spill=")]
    if sp:
        SPILL = sp[0].split("=", 1)[1]; os.makedirs(SPILL, exist_ok=True)
    if "--probe" in " ".join(args): raise SystemExit("the probe is not available in the lean run")
    patch()
    sys.argv = ["nk_box_second.py"] + args
    rc = m.main()
    import resource as _r
    m.say("peak resident set %.2f GB" % (_r.getrusage(_r.RUSAGE_SELF).ru_maxrss / 2 ** 20))
    if SPILL:
        for k in range(m.PD + 1):
            p = os.path.join(SPILL, f"Pk_{k}.npy")
            if os.path.exists(p): os.remove(p)
    return rc


if __name__ == "__main__":
    sys.exit(main())
