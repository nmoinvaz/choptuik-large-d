# The table of weak-mode rates (why_count_lines.csv)

**Verdict.** The finding holds, and the stored table was further off than it says. The table is remade: 1120 rows,
every rate from up to 2000 and up to 4000 powers agrees within 5e-07, and the zeros sit where they did. *Numerical
evidence*.

```
error of a stored rate, by where the rate is        (# = the largest move in that band)
rate -1   to -0.5   ######################################  0.23
rate -0.5 to -0.1   #############                           0.081
rate -0.1 to  0.5   #                                       0.0044
rate  0.5 to  2     .                                       0.0028
rate  2   to  8     .                                       0.00042
```

Stored rows against the new ones (50 new rows have no stored value):

| rate (new) | stored rows | moved more than 1e-4 | more than 0.002 | largest move |
|---|---|---|---|---|
| -1 to -0.5 | 75 | 75 | 75 | 2.3e-01 |
| -0.5 to -0.1 | 94 | 94 | 83 | 8.1e-02 |
| -0.1 to 0.5 | 136 | 119 | 26 | 4.4e-03 |
| 0.5 to 2 | 315 | 69 | 3 | 2.8e-03 |
| 2 to 8 | 451 | 5 | 0 | 4.2e-04 |

## The finding, repeated

The series cut at a number of powers, against the extrapolated rates:

| powers | rates | count | median error | largest | above 0.002 |
|---|---|---|---|---|---|
| 260 | all rows | 1063 | 1.0e-05 | 1.3e-01 | 174 |
| 260 | in the figure's window | 262 | 1.5e-04 | 7.9e-02 | 52 |
| 260 | rate above 0 | 882 | 5.1e-06 | 4.2e-03 | 26 |
| 500 | all rows | 1073 | 1.6e-06 | 1.3e-01 | 146 |
| 500 | in the figure's window | 262 | 6.1e-05 | 5.7e-02 | 45 |
| 500 | rate above 0 | 884 | 7.6e-07 | 1.8e-03 | 0 |

A second known case: at r < 1 the stored table holds the rate r - 1 itself. 47 stored rows below drift rate 1; off
from r - 1 by more than 0.002: 34; largest 4.4e-02 at r 0.12 (stored -0.923699).

- The slopes at the zeros were +0.19% to +4.01% too steep (j = 0 to 10). The finding says 0.2 to 2 %, which is j = 0 to
  5.
- "At most 0.002 at 500 powers" holds for rates above 0 (largest 1.8e-03). Below 0 it does not: up to 0.13, because the
  error falls like K^-(1 + rate).
- The figure shows rates down to -0.59, so its lower part was affected too.

## How the table is made now

- The error of the cut series is made of 1/K^n and 1/K^(n + rate). Both sets are fitted out (`limit`).
- Tested on a known case: at drift rate 1 (flat cosmology) the miss is a ratio of two gamma functions at every rate.
  The extrapolation is off by 6.4e-09.
- Ball arithmetic at 900 bits gives the same rates as double precision (four drift rates), to 5.5e-08.
- **Error column:** the difference between the limits from up to 2000 and up to 4000 powers, never below 5e-07, the
  rounding of the six decimals. It is a spread between two sizes, not a bound. The rows of rate r - 1 say 0: the rate
  is a formula.

## Rates the old scan stepped over

The stored table also missed rates. The scan had steps of 0.01 and took sign changes only.

- One weak field has the rate r - 1 at every drift rate: G = e^phi (A + k) solves the weak-mode equation there. That it
  solves the equation is *checked symbolically* (`lemma`). That it is the solution smooth at the center is *numerical
  evidence* (the miss there is at most 3.1e-06 of the miss nearby). Another mode crosses it, for instance at r = 2.62.
- Close real pairs: at r = 3.76 (3.4737, 3.4806), 4.52 (5.0656, 5.0689) and 4.64 (5.3394, 5.3445).
- The table is now checked for completeness: positive real rates plus complex pairs equal the number of CSS solutions
  below, at every one of the 235 drift rates. The winding of the miss in ball arithmetic confirms that number at
  r = 3.70 (7) and 4.44 (10).
- The other gaps in the figure are real: a pair has left the real axis there (r = 3.66 to 3.74, 4.06 to 4.16, 4.42 to
  4.50, 4.54 to 4.62).
- Rates below 0 have no such count. Rates below -0.985 are not listed, as before.

## Zeros against the CSS solutions' strengths

Where the rate passes 0, less the CSS strength, and the slope there over the strength, less 1:

| j | strength | zero, stored | zero, new | slope, stored | slope, new |
|---|---|---|---|---|---|
| 0 | 1.000000 | -6.8e-18 | -1.3e-18 | +0.19% | -0.00% |
| 1 | 1.622522 | -7.6e-08 | +2.5e-09 | +0.51% | +0.00% |
| 2 | 2.105483 | -1.6e-07 | +2.2e-07 | +0.86% | +0.00% |
| 3 | 2.511054 | +1.1e-07 | -6.2e-08 | +1.23% | -0.00% |
| 4 | 2.866293 | +8.9e-08 | +2.1e-07 | +1.61% | +0.00% |
| 5 | 3.185673 | +2.7e-08 | -3.6e-08 | +2.00% | -0.00% |
| 6 | 3.477944 | +1.5e-07 | +1.2e-08 | +2.39% | -0.00% |
| 7 | 3.748843 | +5.3e-08 | +1.2e-08 | +2.79% | -0.00% |
| 8 | 4.002357 | -1.2e-07 | +1.3e-07 | +3.20% | +0.00% |
| 9 | 4.241388 | -1.2e-07 | +1.5e-07 | +3.60% | -0.00% |
| 10 | 4.468121 | -8.1e-08 | +1.3e-08 | +4.01% | -0.00% |

The new slopes are within 1e-05 of the strengths (`table`). The zeros are within 2.2e-07, the rounding of the table.

## Controls

Each exits 1. The unbroken `lines`, `table` and `lemma` exit 0.

| command | what is broken | decisive line |
|---|---|---|
| `lines --mutate=tower` | only 1/K^n fitted out, not 1/K^(n + rate) | largest error of a row 2.1e-02 |
| `lines --mutate=field` | the weak field's equation shifted by 0.01 | at drift rate 1 off by 1.1e-01 |
| `lines --mutate=scan` | the old scan: no quotient, no narrowing | count fails at r = 2.62, 3.1, 3.5, 3.76, 4.52, 4.64 |
| `table --mutate=steep` | every rate 1.01 times too large | slopes off by +1.0e-02 |
| `table --lines=` the stored table | the table on origin/main | slopes off by +1.9e-03 to +4.0e-02, rate r - 1 by 5.3e-01 |
| `lemma --mutate=curve` | a wrong curve | the weak mode does not solve its equation |

## Commits (branch wip/i1326-whycount, from origin/main)

- `22adb2fff` solver/newmath: extrapolate the rates of weak modes in the powers
- `076f32fc9` solver/newmath: find the rates the scan of weak modes stepped over
- `e192fff2f` solver/newmath: rescan the dips of a weak field's miss 50 times finer
- `9244ac1c3` solver/newmath: narrow each sign change of a weak field's miss first
- `23422e2c4` solver/newmath: remake the table of weak-mode rates against the strength
- `e7e41925b` solver/newmath: redraw the rates of weak modes from the new table
- Last: a copy of this report, to be dropped.

## Commands

Run from `solver/newmath/`, python-flint 0.9.0, numpy 2.5.4, scipy 1.18.1, one thread, `nice -n 10`.

| command | exit | decisive line |
|---|---|---|
| `python3 why_count.py lines` (25 min) | 0 | `ok   the table of rates`, 1120 rows; the same bytes as committed |
| `python3 why_count.py table` | 0 | zeros within 2.2e-07, slopes within 8.3e-06 |
| `python3 why_count.py lemma` | 0 | `ok   the two equations of the proof, and the weak mode of rate r - 1` |
| `python3 plot_why_count.py` then `--check` | 0 | `why_count.svg matches the CSVs` |
| `python3 why_count.py lines --mutate=tower` (or `field`, `scan`) | 1 | `FAIL the table of rates` |
| `python3 why_count.py table --mutate=steep` | 1 | `FAIL the table of rates` |
| `git show origin/main:solver/newmath/why_count_lines.csv > OLD.csv`, then `python3 why_count.py table --lines=OLD.csv` | 1 | `FAIL the table of rates` |
| `python3 why_count.py lemma --mutate=curve` | 1 | `FAIL the two equations of the proof` |

From the repository's root, all exit 0: `wrap_prose.py --since` the merge base, `proof_status_lint.py`, `check_links.py`,
`make_doc_index.py check`, `solver/proof/check_la_sites.py`, `check_csv_makers.py`.

## What is not done, and what to change

- The left panel of Fig. 7 (`passages` in paper/family/plot_figures.py, branch wip/family-pages-pictures) still has to
  be drawn again from the new table. I did not edit it.
- In its window (0.77 < r < 3.23, rates -0.59 to 1.34) the table has 263 rows where it had 258, and the 5 more are
  below 0. Rows there move by up to 0.079.
- solver/newmath/why_count.svg, which draws the same table, is redrawn on this branch.
- notes/WHY_2K_MINUS_1.md, section 9: "Away from a solution the miss settles only like one over the number of terms" is
  incomplete. It also has terms K^-(n + rate), slower than 1/K for rates below 0. Not edited.
- The note could say that the rate r - 1 holds at every drift rate, not only at the solutions. Not edited.
- The completeness count rests on the winding count of the note (*numerical evidence*, j up to 20).
- The first four runs of the new code failed their own checks (rows that did not converge, missed pairs, a threshold
  on the wrong scale, two starts in one zero). Each is fixed at its cause. The one threshold I changed: the zero at r
  - 1 is measured against the miss nearby instead of 1e-8 absolute, because rounding at large r is about 3e-06 of the
  miss (6e-09 in ball arithmetic at r = 4.68 against 3.5e-06 in double precision).
- Forecasts and their scores are in forecast.md in the out folder.

## relations.csv

- R224 (a solution sits where a weak field's mode is marginal): sharpened. The 11 zeros agree with the CSS strengths to
  2e-07 and the slopes with the strengths to 1e-05, where the stored table had slopes off by up to 4%.
- New, no id: one weak field has the rate r - 1 at every drift rate, e^phi (A + k).

## Proposed findings row

numerical evidence: weak-mode rates from a series cut at 260 powers were off by up to 0.23 below rate 0 (the error falls
like K^-(1+rate)) and missed close pairs; fitting out K^-n and K^-(n+rate) and counting against the CSS solutions fixes
both.

## Proposed issue comment

The table of weak-mode rates against drift rate is remade. The stored rates below 0 were off by up to 0.23 and the
slopes at the zeros by 0.2 to 4%. The zeros are unchanged. Rates that the scan stepped over are added, and every drift
rate is now counted against the CSS solutions below it.

## Appendix: the old values

Stored value > new value, at drift rate r (first number), where they differ by more than 1e-4 (362):

```
0.06 -0.977277>-0.940000; 0.08 -0.961664>-0.920000; 0.10 -0.943549>-0.900000; 0.12 -0.923699>-0.880000
0.14 -0.902693>-0.860000; 0.16 -0.880954>-0.840000; 0.18 -0.858775>-0.820000; 0.20 -0.836360>-0.800000
0.22 -0.813844>-0.780000; 0.24 -0.791320>-0.760000; 0.26 -0.768849>-0.740000; 0.28 -0.746469>-0.720000
0.30 -0.724203>-0.700000; 0.32 -0.702066>-0.680000; 0.34 -0.680063>-0.660000; 0.36 -0.658197>-0.640000
0.38 -0.636465>-0.620000; 0.40 -0.614864>-0.600000; 0.42 -0.593388>-0.580000; 0.44 -0.572031>-0.560000
0.46 -0.550788>-0.540000; 0.48 -0.529650>-0.520000; 0.50 -0.508612>-0.500000; 0.52 -0.487666>-0.480000
0.54 -0.466806>-0.460000; 0.56 -0.446026>-0.440000; 0.58 -0.425320>-0.420000; 0.60 -0.404681>-0.400000
0.62 -0.384106>-0.380000; 0.64 -0.363587>-0.360000; 0.66 -0.343122>-0.340000; 0.68 -0.322705>-0.320000
0.70 -0.302333>-0.300000; 0.72 -0.282001>-0.280000; 0.74 -0.261705>-0.260000; 0.76 -0.241444>-0.240000
0.78 -0.221212>-0.220000; 0.80 -0.201008>-0.200000; 0.82 -0.180830>-0.180000; 0.84 -0.160673>-0.160000
0.86 -0.140537>-0.140000; 0.88 -0.120419>-0.120000; 0.90 -0.100318>-0.100000; 0.92 -0.080231>-0.080000
0.94 -0.060157>-0.060000; 1.08 0.080101>0.080000; 1.10 -0.982491>-0.841927; 1.10 0.100113>0.100000
1.12 -0.926412>-0.810110; 1.12 0.120121>0.120000; 1.14 -0.875096>-0.778238; 1.14 0.140126>0.140000
1.16 -0.827306>-0.746314; 1.16 0.160128>0.160000; 1.18 -0.782222>-0.714343; 1.18 0.180128>0.180000
1.20 -0.739272>-0.682329; 1.20 0.200125>0.200000; 1.22 -0.698038>-0.650274; 1.22 0.220122>0.220000
1.24 -0.658206>-0.618182; 1.24 0.240116>0.240000; 1.26 -0.619534>-0.586056; 1.26 0.260110>0.260000
1.28 -0.581829>-0.553898; 1.28 0.280104>0.280000; 1.30 -0.544937>-0.521710; 1.32 -0.508733>-0.489495
1.34 -0.473112>-0.457255; 1.36 -0.437988>-0.424992; 1.38 -0.403288>-0.392707; 1.40 -0.368949>-0.360402
1.42 -0.334918>-0.328079; 1.44 -0.301151>-0.295738; 1.46 -0.267608>-0.263382; 1.48 -0.234255>-0.231011
1.50 -0.201064>-0.198627; 1.52 -0.168008>-0.166230; 1.54 -0.135068>-0.133822; 1.56 -0.102223>-0.101404
1.58 -0.069458>-0.068975; 1.60 -0.036759>-0.036538; 1.64 0.028488>0.028361; 1.66 0.061055>0.060821
1.68 0.093594>0.093287; 1.70 0.126111>0.125760; 1.72 -0.949453>-0.802776; 1.72 0.158612>0.158237
1.74 -0.879769>-0.761861; 1.74 0.191101>0.190719; 1.76 -0.816013>-0.720821; 1.76 0.223582>0.223205
1.78 -0.756627>-0.679668; 1.78 0.256057>0.255695; 1.80 -0.700581>-0.638410; 1.80 0.288529>0.288189
1.82 -0.647153>-0.597056; 1.82 0.320999>0.320686; 1.84 -0.595817>-0.555614; 1.84 0.353469>0.353185
1.86 -0.546173>-0.514092; 1.86 0.385941>0.385687; 1.88 -0.497912>-0.472497; 1.88 0.418414>0.418190
1.90 -0.450789>-0.430834; 1.90 0.450890>0.450696; 1.92 -0.404605>-0.389109; 1.92 0.483368>0.483203
1.94 -0.359200>-0.347328; 1.94 0.515849>0.515711; 1.96 -0.314437>-0.305495; 1.96 0.548334>0.548220
1.98 -0.270207>-0.263615; 2.00 -0.226414>-0.221691; 2.02 -0.182980>-0.179728; 2.04 -0.139838>-0.137729
2.06 -0.096933>-0.095696; 2.08 -0.054216>-0.053634; 2.10 -0.011648>-0.011544; 2.12 0.030803>0.030571
2.14 0.073166>0.072709; 2.16 0.115463>0.114867; 2.18 0.157713>0.157045; 2.20 -0.920312>-0.772057
2.20 0.199930>0.199238; 2.22 -0.839538>-0.723249; 2.22 0.242128>0.241448; 2.24 -0.765656>-0.674278
2.24 0.284314>0.283670; 2.26 -0.696837>-0.625157; 2.26 0.326496>0.325905; 2.28 -0.631873>-0.575899
2.28 0.368680>0.368152; 2.30 -0.569918>-0.526515; 2.30 0.410869>0.410407; 2.32 -0.510349>-0.477016
2.32 0.453067>0.452672; 2.34 -0.452694>-0.427413; 2.34 0.495274>0.494944; 2.36 -0.396585>-0.377714
2.36 0.537492>0.537222; 2.38 -0.341728>-0.327927; 2.38 0.579721>0.579506; 2.40 -0.287886>-0.278061
2.40 0.621961>0.621796; 2.42 -0.234863>-0.228121; 2.42 0.664211>0.664089; 2.44 -0.182499>-0.178115
2.46 -0.130661>-0.128048; 2.48 -0.079237>-0.077925; 2.50 -0.028136>-0.027752; 2.52 0.022719>0.022466
2.54 0.073390>0.072726; 2.56 0.123928>0.123024; 2.58 0.174373>0.173357; 2.60 -0.909305>-0.754612
2.60 0.224759>0.223720; 2.62 -0.817472>-0.698804; 2.62 0.275111>0.274111; 2.64 -0.733805>-0.642806
2.64 0.325447>0.324528; 2.66 -0.656082>-0.586632; 2.66 0.375783>0.374967; 2.68 -0.582852>-0.530299
2.68 0.426128>0.425426; 2.70 -0.513100>-0.473820; 2.70 0.476490>0.475903; 2.72 -0.446087>-0.417207
2.72 0.526872>0.526397; 2.74 -0.381247>-0.360472; 2.74 0.577278>0.576904; 2.76 -0.318140>-0.303626
2.76 0.627707>0.627425; 2.78 -0.256415>-0.246677; 2.78 0.678160>0.677956; 2.80 -0.195785>-0.189636
2.80 0.728634>0.728496; 2.82 -0.136020>-0.132511; 2.84 -0.076926>-0.075308; 2.86 -0.018347>-0.018035
2.88 0.039846>0.039302; 2.90 0.097758>0.096698; 2.92 0.155473>0.154145; 2.94 -0.960643>-0.773616
2.94 0.213058>0.211641; 2.96 -0.852059>-0.711579; 2.96 0.270566>0.269179; 2.98 -0.754920>-0.649322
2.98 0.328035>0.326757; 3.00 -0.665811>-0.586863; 3.00 0.385495>0.384370; 3.02 -0.582622>-0.524220
3.02 0.442967>0.442015; 3.04 -0.503940>-0.461407; 3.04 0.500465>0.499688; 3.06 -0.428752>-0.398441
3.06 0.557997>0.557387; 3.08 -0.356306>-0.335333; 3.08 0.615568>0.615108; 3.10 -0.286018>-0.272096
3.10 0.673179>0.672849; 3.12 -0.217428>-0.208742; 3.12 0.730829>0.730608; 3.14 -0.150163>-0.145280
3.14 0.788515>0.788383; 3.16 -0.083921>-0.081720; 3.18 -0.018458>-0.018071; 3.20 0.046428>0.045659
3.22 0.110900>0.109463; 3.24 0.175086>0.173334; 3.26 -0.932181>-0.749960; 3.26 0.239089>0.237266
3.28 -0.816671>-0.682036; 3.28 0.302988>0.301253; 3.30 -0.713055>-0.613882; 3.30 0.366841>0.365290
3.32 -0.617836>-0.545516; 3.32 0.430692>0.429372; 3.34 -0.528829>-0.476957; 3.34 0.494568>0.493494
3.36 -0.444551>-0.408221; 3.36 0.558488>0.557654; 3.38 -0.363929>-0.339323; 3.38 0.622464>0.621846
3.40 -0.286157>-0.270276; 3.40 0.686498>0.686067; 3.42 -0.210602>-0.201095; 3.42 0.750590>0.750314
3.44 -0.136762>-0.131790; 3.44 0.814738>0.814585; 3.46 -0.064233>-0.062372; 3.48 0.007315>0.007148
3.50 0.078148>0.076762; 3.52 0.148481>0.146461; 3.54 0.218482>0.216237; 3.56 -0.859795>-0.701386
3.56 0.288284>0.286084; 3.58 -0.742899>-0.627899; 3.58 0.357984>0.355994; 3.60 -0.636818>-0.554182
3.60 0.427657>0.425962; 3.62 -0.538559>-0.480253; 3.62 0.497350>0.495983; 3.64 -0.446166>-0.406130
3.64 0.567098>0.566050; 3.66 -0.358263>-0.331830; 3.66 0.636917>0.636159; 3.68 -0.273824>-0.257367
3.68 0.706817>0.706307; 3.70 -0.192061>-0.182756; 3.70 0.776797>0.776489; 3.72 -0.112346>-0.108010
3.72 0.846854>0.846701; 3.74 -0.034178>-0.033140; 3.76 0.042851>0.041842; 3.78 0.119069>0.116928
3.80 0.194737>0.192107; 3.80 1.127679>1.127792; 3.82 -0.908776>-0.723140; 3.82 0.270059>0.267371
3.82 1.197991>1.198110; 3.84 -0.777679>-0.644661; 3.84 0.345192>0.342713; 3.84 1.268328>1.268443
3.86 -0.660338>-0.565934; 3.86 0.420249>0.418125; 3.86 1.338684>1.338788; 3.86 2.859726>2.860000
3.86 2.869365>2.869199; 3.88 -0.552694>-0.486979; 3.88 0.495311>0.493600; 3.90 -0.452211>-0.407815
3.90 0.570432>0.569133; 3.92 -0.357152>-0.328461; 3.92 0.645640>0.644718; 3.94 -0.266249>-0.248931
3.94 0.720952>0.720350; 3.96 -0.178531>-0.169241; 3.96 0.796369>0.796024; 3.98 -0.093234>-0.089405
3.98 0.871886>0.871736; 4.00 -0.009746>-0.009435; 4.02 0.072428>0.070657; 4.04 0.153684>0.150861
4.04 1.098932>1.099060; 4.06 0.234335>0.231165; 4.06 1.174736>1.174886; 4.08 -0.842563>-0.678974
4.08 0.314626>0.311562; 4.08 1.250582>1.250732; 4.10 -0.710717>-0.595571; 4.10 0.394739>0.392043
4.10 1.326459>1.326597; 4.12 -0.591545>-0.511922; 4.12 0.474805>0.472600; 4.12 1.402360>1.402477
4.14 -0.481502>-0.428046; 4.14 0.554912>0.553227; 4.16 -0.378273>-0.343964; 4.16 0.635114>0.633916
4.18 -0.280221>-0.259692; 4.18 0.715440>0.714661; 4.20 -0.186115>-0.175246; 4.20 0.795900>0.795458
4.22 -0.094999>-0.090641; 4.22 0.876488>0.876301; 4.24 -0.006107>-0.005891; 4.26 0.081175>0.078992
4.26 1.038002>1.038106; 4.28 0.167341>0.163997; 4.28 1.118895>1.119060; 4.30 -0.970319>-0.744659
4.30 0.252781>0.249111; 4.30 1.199855>1.200043; 4.32 -0.814766>-0.656919; 4.32 0.337797>0.334327
4.32 1.280868>1.281052; 4.34 -0.678191>-0.568907; 4.34 0.422613>0.419634; 4.34 1.361920>1.362085
4.36 -0.554532>-0.480647; 4.36 0.507389>0.505024; 4.36 1.443001>1.443137; 4.38 -0.440226>-0.392158
4.38 0.592231>0.590490; 4.38 1.524103>1.524206; 4.40 -0.332913>-0.303459; 4.40 0.677200>0.676025
4.42 -0.230901>-0.214569; 4.42 0.762325>0.761621; 4.44 -0.132903>-0.125502; 4.44 0.847614>0.847275
4.46 -0.037907>-0.036274; 4.46 3.448676>3.448938; 4.46 3.460422>3.460000; 4.48 0.054896>0.053101
4.50 0.146159>0.142611; 4.50 1.104331>1.104518; 4.52 0.236400>0.232244; 4.52 1.190117>1.190344
4.54 -0.846364>-0.670768; 4.54 0.326026>0.321989; 4.54 1.275975>1.276204; 4.56 -0.698912>-0.578464
4.56 0.415340>0.411836; 4.56 1.361887>1.362092; 4.58 -0.566515>-0.485901; 4.58 0.504563>0.501776
4.58 1.447837>1.448006; 4.60 -0.444876>-0.393100; 4.60 0.593839>0.591801; 4.60 1.533815>1.533943
4.62 -0.331224>-0.300079; 4.62 0.683258>0.681903; 4.64 -0.223598>-0.206859; 4.64 0.772862>0.772074
4.66 -0.120517>-0.113454; 4.66 0.862663>0.862309; 4.66 5.399360>5.399184; 4.68 -0.020818>-0.019881
4.70 0.076431>0.073847; 4.70 1.042802>1.042944
```
