#!/usr/bin/env python3
"""certify_M2.py (the M = 5 C^2 chain) with perturb_box.py's last-bit perturbation planted (proof/A_lemmas_M.md 7.3).

    REVIEW_PERTURB=none|qr|qrin|perron [REVIEW_SEED=k] [REVIEW_ULPS=n] python3 review_1079/perturb_box_M2.py <certify_M2.py arguments>

perturb_box.py replaces validated_int.qr_pivot (and fixed_point_M.perron) when imported; certify_M2_lohner calls
validated_int.qr_pivot by attribute, so its Lohner steps take the perturbed Q. The run is rigorous in every mode.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import perturb_box as PB  # noqa: E402
import certify_M2 as C2  # noqa: E402

if __name__ == "__main__":
    import flint
    print(f"review_1079/perturb_box_M2.py: REVIEW_PERTURB={PB.WHAT}, seed {os.environ.get('REVIEW_SEED', '1079')}, "
          f"relative size {PB.EPS:.3e}; python-flint {flint.__version__}, FLINT {flint.__FLINT_VERSION__}", flush=True)
    rc = C2.main()
    print(f"perturbed calls: qr_pivot {PB.COUNT['qr']}, perron {PB.COUNT['perron']}", flush=True)
    sys.exit(rc)
