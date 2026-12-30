# #1331 REPORT: null-cone runs near solution 2, tuned by the first departure

Machine dh370-fedora. Branch `wip/i1331-nulledge`. Raw folder `I1331-nulledge-dh370` of the second raw repository, commit dfb64041.

## Verdict (numerical evidence)

The test is not passed, and the cause is not found.

- The first departure rule finds the threshold of solution 1 in the scale family: edges at p = −4.0487×10⁻⁵, −9.9095×10⁻⁶,
  −2.6354×10⁻⁶ at N = 320, 640, 1280. They meet |p| < 10⁻⁵ at N = 640 and 1280, not at N = 320.
- **Every edge of the rule is an F-edge**: where a peak ratio crosses 1/F on the way to the black hole, not a zero of a mode
  amplitude. At N = 320 the scale family edge is −3×10⁻⁵ (F = 1.03), −4.05×10⁻⁵ (1.05), −7×10⁻⁵ (1.10), absent at 1.25. The
  edges fall about as N⁻², so |p| < 10⁻⁵ is a property of N and F.
- Controls: fixed bump a on solution 1 has edges at q = 2.27345×10⁻⁴ (N 320) and 2.57916×10⁻⁴ (N 640), 12.6 % apart (the first
  task: 35 %); N 640 holds two periods within 0.5 % of 2.38919, N 320 one. The one-parameter bump b has edges 2.1406×10⁻⁵ (N 320)
  and 5.2501188×10⁻⁶ (N 640) with two and three such periods. The D = 12 Gaussian at N 320: edge 0.8404509398, three such
  periods; N 640 not run.
- Solution 2 with bump a (edges A near −0.041, B at −3.9×10⁻³ and −4.6×10⁻⁴) and bump b (9.1×10⁻⁷ at N 320, 9.99×10⁻⁸ at
  N 640): periods are 2.90 (solution 2), then 2.9 to 3.2. **No run has a period of solution 1 after solution 2.**
- One more swing per factor 13.3 of the bracket: **not met**. The departure swing is flat in the distance to the edge, over
  nine decades, at N 320, 640, 1280. Causes excluded: base cone size, node spacing, program variants, data beyond R1.
  Untested: one parameter cancels one of three growing modes; round-off against regridding.

## Commits (branch tip, then back to the first task's)

    89c2637a8 notes: name the raw commit of the near second null rounds
    e14cd7b7d notes: add the D = 12 Gaussian tune under the final rule
    00680a7ca notes: record the unconfirmed message in the discrepancies
    17bd81b22 notes: wrap the near second null note and update the folder list
    069e59129 notes: fill the gate, exit and bump b tables of the near null note
    36351d167 notes: rewrite near second null verdict by first departure
    982744fea near_null_edge: count edges per gate in the table
    8235f2e52 near_null_edge: add table of edges under three plateau gates
    a1995af58 near_null_edge: require the plateau peak near the earlier peaks     (revision 3)
    375939b18 near_null_edge: set the gate equal to F, add steady-drift test      (revision 2b)
    b90e91b47 near_null_edge: widen the plateau gate to 6 %, list wider gates     (revision 2)
    e7838fac9 near_null_edge: read base cones from NULL_BASE_DIR and NULL_BASE_K  (76-character title, pushed, not amended)
    574e45cb0 near_null_edge: gate on one ratio within 2%, factor 1.05            (revision 1b)
    6e6c4156a near_null_edge: add the first-departure rule and its planted tests  (revision 1)

## Commands and exit codes

| command | exit | decisive line |
|---|---|---|
| `near_null_edge.py selftest` | 0 | T1 to T7 pass |
| `near_null_edge.py selftest --mutate=sign\|factor\|noplateau\|last\|nodrop\|wide\|nolevel` | 1 each | the mutated test fails |
| `near_null_edge.py table` (`r6/mktable.sh`) | 0 | 42 rows |
| `near_null.py eqs`, `selftest` | 0 | |
| `near_null.py eqs --mutate=ricci\|dr\|gr\|wave`, `selftest --mutate=period\|order\|count\|gamma` | 1 each | |
| `plot_near_null.py --check`; `--mutate=drop`, `--mutate=swap` | 0; 1; 1 | |
| `wrap_prose.py --since origin/main` | 0 | 0 of 390 files gained prose lines over 120 |
| `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_csv_makers.py`, `check_la_sites.py` | 0 each | 3263 links, 0 broken |

## What the rule is and how it was revised

Per swing of the central field, the peak of max(1 − g). A plateau is the first ratio within ln F of 1 whose peak is at least half
of the largest earlier peak; the first later ratio beyond ln F decides (higher: collapse, lower: fade). F = 1.05, gate ln F, level
0.5. Revisions: 1 two ratios within 1 %, F 1.1; 1b gate 2 %, F 1.05; 2 gate 6 % after the first fixed-bump scan left a band
undecided; 2b gate = ln F plus the steady-drift test; 3 the level condition after seeing the N 640 q = −5×10⁻⁴ series. Relabeling
the stored series with revision 3 changes 44 labels (all in fixed-bump scans, none quoted as an edge; two coarse N 640 pairs
vanished). The note gives every edge under the 2 %, 4.88 % and 6 % gates: only edge A of bump a on solution 2 depends on the gate.

## Not done

- The pass condition on solution 2 (solution 2's period, then two of solution 1's).
- Two-parameter bumps on solution 2; a long-double kernel or a run without regridding (Rust code is not mine to change).
- N 1280 for the fixed bump (predicted edge near 2.60×10⁻⁴); the Gaussian at N 640; the fixed bump b control that does not collapse at once.
- Continuations 1 and 2 of solution 2 are undecided in all runs (3 peaks).
- No new picture; `plot_near_null.py` and `near_null.csv` untouched.

## Wrong in the notes or earlier text

- The first task's thresholds for solution 1 (−9.5×10⁻⁴, −6.2×10⁻⁴) are edges of a later collapse; its reason for the failed control
  (small overlap of bump a) is not supported.
- "The continuation is moot" holds outside R1 only: continuation 0 and 1 differ by about 10⁻⁷ of S inside R1 and give other outcomes.
- My message about the two vanished N 640 pairs was not confirmed as delivered (`started: false`).
- Commit e7838fac9 has a 76-character title.

## Proposed findings row

numerical evidence: the first-departure rule finds solution 1's threshold in the scale family (N 640, 1280) but its edges are F-edges (peak ratio crossing 1/F) that move with F and fall as N⁻²; near solution 2 no tuned run follows 2.90 by 2.389; departure swing is flat in distance to the edge (cause open).

## Proposed issue comment

Rule by first departure (F = 1.05, level 0.5) is in `solver/matter/near_null_edge.py`, tested on planted series (7 mutations exit 1). Scale family on solution 1: edge −4.05×10⁻⁵, −9.91×10⁻⁶, −2.64×10⁻⁶ at N 320, 640, 1280. Every edge is an F-edge and moves with F. Fixed bump a: 12.6 % between grids (was 35 %). Solution 2: edges A, B (bump a) and b all show periods 2.90, then 2.9 to 3.2; none shows 2.389. Departure swing is flat in the distance to the edge, so the early end is not a growing mode of the bracket; cause not found. Note: notes/NEAR_SECOND_NULL.md, raw I1331-nulledge-dh370 dfb64041.
