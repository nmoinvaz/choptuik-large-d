# The far-D scripts of #1162 and #1163

`hp/i1162/` holds the block-fit scripts for the extrapolation of the released states to far D: the layout of the
blocks, the planted and held-out fits, the hindcast and the tail work. `hp/i1163/` holds the scripts that predict the
far point's state, evaluate F and one Newton-Krylov step there, and tabulate and graph the results. `hp/i1163/common.py`
and `fit.py` are copies of `hp/i1162/`'s. The outputs of `hp/i1162/` are in the raw-data repository's folders
`I1162-mac/step1` to `step4`, and none is in this repository.

## What the scripts need that main does not have

- **The held-out csv.** `hp/i1162/hindcast.py` and `work.py` read `heldout.csv` and `heldout_p1.csv` from beside the
  script, and `hp/i1163/predict_state.py compare` takes `--ref=heldout.csv`. They are `hp/i1162/heldout.py`'s outputs,
  in the raw-data repository's folder `I1162-mac/step3/`. Copy the two into `hp/i1162/` before running `hindcast.py` or
  `work.py`.
- **`form_s_nk`.** `hp/i1163/far_eval.py` imports `form_s_nk` from the far point's hp checkout (`--far_hp`, commit
  16166226 of choptuik-nk/hp) and the far point's hpkernel (`--far_site`, `site_A_d50k`), not from `hp/`. `form_s_nk.py`
  is `hp/form_s_nk.py` on branch `wip/i1117-nk-fastmul7`, whose tip is 16166226, and it is not in main. So `far_eval.py`
  does not run from main.
