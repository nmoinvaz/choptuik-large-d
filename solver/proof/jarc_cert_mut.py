#!/usr/bin/env python3
"""Two mutations of jarc_cert.py's inputs that jarc_controls.sh does not have (proof/J_arc_review.md 4; #364). Each must make jarc_cert exit 1.

    python3 jarc_cert_mut.py --mut=noF --M=1 --L0=45 --rec=lc.jsonl --check=chk.json
    python3 jarc_cert_mut.py --mut=kbhalf ...         (the other options are jarc_cert.py's)
  noF     the band F is dropped from the suprema over the segment (a sup over a smaller set than the lemma's; the endpoint terms keep F):
          the second implementation's Gamma, which samples up to x_1, must then lie above the certificate's
  kbhalf  the kernel factor (1 + hH)/(1/2 - hH) with 1 in place of 1/2 (the weight m = e^{(n-1) Phi/2} forgotten in the S row): the same comparison
Neither edits jarc_cert.py: the module's names are replaced before main() runs. Without --mut the run is jarc_cert's own.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.pop("mut", "")
sys.argv = [sys.argv[0]] + [f"--{k}={v}" for k, v in OPTS.items()]
import flint                                    # noqa: E402
import jarc_cert as JC                          # noqa: E402

if MUT == "noF":
    JC.SEG = tuple(r for r in JC.SEG if r != "F")
    print("mutation noF: segment bands", JC.SEG)
elif MUT == "kbhalf":
    JC.arb = lambda *a: flint.arb("1") if a == ("0.5",) else flint.arb(*a)
    print("mutation kbhalf: 1/2 in the kernel rate replaced by 1")
elif MUT:
    sys.exit(f"unknown mutation {MUT}")
sys.exit(JC.main())
