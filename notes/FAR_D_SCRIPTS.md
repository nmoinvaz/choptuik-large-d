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
- **The far point's checkout, to reproduce #1163's records.** `far_eval.py` puts `--far_hp` and `--far_site` first on
  the path and records the blobs of the files it loaded. Its records came from commit 16166226's `form_s.py` (blob
  bedaed5b) and `form_s_nk.py` (blob dcb50c96), the far point's hpkernel `driver.py` (blob 4e2006fd) and its kernel
  (raw `I1163-mm5/stageA/F_R20000.jsonl`, the `prov` field). Main's `octo_corrector.py` and `pinning.py` are the same
  blobs, but its `form_s.py`, `form_s_nk.py`, `driver.py` and kernel are not, so a run from main gives other bits. Its
  record would still name commit 16166226, since `HP_COMMIT` is a constant in the script.

## The far point's code in main

`hp/form_s_nk.py` is in main. It is the far points' file (blob dcb50c96, branch `wip/i1117-nk-fastmul7` at 16166226)
with the floor rule of notes/FORM_S_NK.md section 2, which changes only `NK.newton`, and main's `form_s.py release_ls`
takes its `--inner nk --target nk` options. Every name `hp/i1163/far_eval.py` takes from the far point's hp is in main's
`hp/`: `HeldS`, `blocks_s`, `groups_s`, `make_solver_s`, `scale_s`, `kernel_info` and `git_blob` from `form_s`; `NK`,
`Pc`, `Jvp`, `layout_hash`, `blob8`, `parts_n`, `maxabs` and `_o8` from `form_s_nk`; `delta_digits` and `load_o` from
`octo_corrector`; `band_coeffs` and `band_field` from `pinning`. With `--far_hp` set to main's `hp/` it loads from main,
and its modes need a kernel with form S (`--far_site`). Its `step` mode takes one `NK.step`, which the floor rule leaves
as it was.

`hp/score_extrap_release.py` scores a 1/n extrapolated start of `hp/extrap_tail.py` against the released far-point
harmonic (F461, #1161): HIT, WATCH or MISS on the start's error, and a G test of the stage's shift. It reads stored
states and logs only, from the raw folder I1161-mm5; `--selftest` plants every verdict and needs none of them
(`--mutate=released|shift` needs the stored files).
