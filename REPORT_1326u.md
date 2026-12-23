# #1326 on the Surface laptop: the second echoing solution at D = 2,000

**Verdict.** VERDICT second D 2000: PASS. Δ = 1.5044639945576891841 (to 20 digits), full residual 7.1e-68, in 168 min.

The forecast in the task (1.504464 within 2e-6) held. t5's sharper forecast, sent after the run, missed: 8.7e-12 away
against a bar of 7e-12, a spread over fits. Status: numerical evidence.

Δ and its change after each stage (`summary.txt`; the residual is the harmonic's last target max |F|):

| stage | Δ | change | residual | min |
|---|---|---|---|---|
| held | 1.50446399455345171225512 | | | 6.8 |
| h5 | 1.50446399455668178231739 | 3.23e-12 | 4.50e-42 | 33.8 |
| h7 | 1.50446399455725902858798 | 5.77e-13 | 1.39e-43 | 33.1 |
| h9 | 1.50446399455726886469965 | 9.84e-15 | 1.37e-41 | 20.8 |
| h11 | 1.50446399455719001968641 | -7.88e-14 | 2.29e-44 | 21.7 |
| h13 | 1.50446399455768918409995 | 4.99e-13 | 7.13e-68 | 51.3 |

- **Against the extrapolations in 1/(D - 2):** -3.44e-9 from the 4-point value, -1.46e-7 from the 3-point one.
- **Known point.** The held solve at D = 1,291 gives win2's Δ to all 40 printed digits (bar 1e-15). Iterations 0 to 3
  took 162 s here and 161 s on win2, which is win2's "2 min 41 s": this laptop is as fast as win2 at that size. The
  whole process took 4 min 31 s.
- **Not converged in M, not measured.** The solve's discretization line reports theta's top harmonic at 1.6e-16
  relative, over its 1e-25 bar. p1's harmonics 15 and up are held at zero. t5's next job measures the second.

## Commits

- Code run: b56179ca. `wip/i1326-up` holds no code change, only this report's commit.
- Raw-data repository, folder `I1326-surface/`: 5858a196, 412bfd7c, a477a3d5. `INDEX.md` is left alone (the sparse
  clone lacks the other folders' README files).

## Commands

| command | exit | decisive line |
|---|---|---|
| `bash hp/build.sh`, 4 jobs | 0 | `hpkernel avx512 multidouble avx512`, 107 min |
| `second.sh second 1291 220 6 3 1.5084 1.5094`, `HELD_ONLY=1` | 0 | `converged; Delta 1.50909224391627124523...` |
| `known_point.py` on the two `jump.log` | 0 | `ours - win2 0.0  bar 1e-15: PASS` |
| the same, `--mutate=start` | 1 | `ours - win2 -0.0002382 ... FAIL` |
| `second.sh second 2000 230 6 20 1.50446 1.50447` | 0 | `VERDICT second D 2000: PASS` |
| `summary.py second_D2000` | 0 | `Delta to 20 digits: 1.5044639945576891841` |
| `verdict_controls.sh` (both rows of `verdict.py` made to fail) | 0 | `controls fired` |
| `wrap_prose.py --since origin/main` | 1 | Windows path bug; with `/` paths 0 files, `--mutate=long` exit 1 |
| `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check` | 0 | pass |
| `check_csv_makers.py`, `solver/proof/check_la_sites.py` | 0 | pass |

The first run of `known_point.py` exited 1 on both calls: its pattern expected a comma where the log has a semicolon.

## Not done

- D = 4,000: waits for t5's start.
- No independent check of Δ: `verdict.py` recomputes the residual with the same kernel that solved it.

## Wrong or surprising

- `verdict.py` exits 0 when it prints FAIL, and `second.sh` then ends with rc 0 (AGENTS.md wants a non-zero exit).
- `second.sh` asks `qq` Jacobians at harmonics 9 and 11; `win2_D1291_rls.log` shows `qd` there.
- The sparse-checkout patterns in the task omit `/RAW_DATA_REPO`, so `raw_out.py` would refuse every output path. Git
  Bash also rewrites the patterns as Windows paths without `MSYS_NO_PATHCONV=1`.
- The forecast of 8 to 12 h was long: the run took 2.8 h. The hp build took 107 min (my forecast: 20 to 60).
- Disk: 24 GB free at the start, 18 GB at the lowest seen, 33 GB after the run.

## Proposed findings row

Numerical evidence (#1326): at D = 2,000 the second echoing solution solves form S at M = 32 with p1's harmonics 5-13
released and 15 up at zero: Δ = 1.5044639945576891841, max |F| 7e-68. It is 3.4e-9 below the 4-point fit in 1/(D-2)
from D = 519-1,291. The effect of M and of harmonics above 13 on Δ is not measured.

## Proposed issue comment

The second solution exists at D = 2,000: Δ = 1.5044639945576891841, with all five harmonics released and a full
residual of 7.1e-68 (numerical evidence).

| criterion | verdict | number |
|---|---|---|
| the known point, D 1,291 held, win2's Δ to 1e-15 | pass | difference 0.0 at 40 digits |
| five harmonics released | pass | 5, 7, 9, 11, 13 |
| full residual at most 1e-48 | pass | 7.13e-68 |
| Δ in 1.50446 to 1.50447 | pass | 1.5044639945576891841 |

Run on the Surface laptop (6 threads, 168 min). Raw folder `I1326-surface/` at a477a3d5.
