# Review of the certified solutions at single D (#89, `wip/i89-finite-d`)

Independent review of commits 10a80e1a6, be8d8ebcd, 77343717d and f2970c620, of [A_finite_D.md](A_finite_D.md) and of
section 14 of [A_all_box_second.md](A_all_box_second.md). I had not worked on `nk_box_second.py` before. The formulas of
§2 and §3 were written before I read the author's join and cone code. Status words as in [AGENTS.md](../AGENTS.md).

Code written for this review (all in `solver/inner_conv`): `c_change_89.py` (change of c and the cone, §3),
`faulty_copies_89.py` (faults of my own in copies of the join script, §6), `compare_records_89.py` (§5),
`nk_box_second_f89_N1.py` and `_N2.py` (faults in copies of the second program, §6). Raw output: `I89-review-dh370` of
the
raw-data repository.

## 1. Result

| question | answer |
|---|---|
| Does the zero-width edit of `nk_box_second.py` do what its comment says? | Yes, for a degree-0 center (§2). One guard is missing (§2, item 5). |
| Does what the point script prints follow from the text? | The Δ enclosure, the stored value inside it and the join to both other certificates: yes, *certified*, up to one inflation constant that is argued and not derived (§2). The cone line: no, it bounds the center's c, not the solution's. My bound closes the gap (§3), *proved* by hand and evaluated in float64, so *numerical evidence* for the numbers. |
| Do the reruns agree? | D = 1000 and 300: every digit that does not come from a float64 matrix product (§5). The point script gives the author's CSV cell for cell on my records. |
| Which faults do the checks miss? | Every fault of the join test that moves a distance of 1e-11 or less, and a 1% error of e in the derivative bounds of the second program (§6). The verdicts are not tight there. `--check` against the stored CSV catches some of them. |
| What does #89's "Done when" still lack? | §7. The enclosures at D = 300 to 10⁵ exist, contain our double-double value and are reviewed here. The task asked for D near 40 to 60 and for the basin of Theorem B. |

## 2. The zero-width edit and the point script, line by line

**The edit of `nk_box_second.py`** (diff b1e7dc032 to f2970c620, four places). With the center at one e (`amin = bmax`),
`h = bmax − amin = 0`:

1. `assert 0 <= amin <= bmax` (was `<`). Admits h = 0. Nothing else in `load_centre` uses h.
2. `shift_to`: for `wide == 0` it asserts `a == b == amin` and returns the center at shift 0, width 0. For a degree-0
   center, the polynomial in t has no t-dependence, so evaluating it at any t gives the center. Correct. The tests
   `shift_to(cen, 2e, 2e)` and `shift_to(cen, e, 2e)` raise AssertionError and `(e, e)` returns the eight coefficients
   of KDEG + 1.
3. `r = float(Fraction(rdisc)/s.h) if s.h else 1.0`. The radius of the complex disc in t. It enters only the block
   (`Mh`, `Mw`, `tau`). With h = 0 the nodes `e = m + h t` are all m, so no t-derivative exists and the disc is dead.
4. `tau = … if s.h else 0.0`. `tau` is used once, in `interp = adag (1 + lam_leb) tau` (line 818); with no interpolation
   between nodes it is 0. With one node, `cheb(1)` returns t = cos(π/2) = 6.1e-17, not 0. Since `e = m + h t` and h = 0,
   e = m exactly. `make_centre` with `cdeg = 0` evaluates at `amin + (1 + t)·0 = amin`.

`s.h` appears in the file only in `s.m + s.h * t` (lines 699, 1012, 1056) and in the lines above, so nothing else
changes at h = 0. *Checked by reading and by the two runs of §5.*

**Item 5, a missing guard.** `shift_to` is right only for a degree-0 center. A centre file of higher degree with
`amin == bmax` has `len(cen["w"]) > 1`, and `shift_to` would return its value at shift 0, not at e. The documented runs
use `--cdeg=0`. An `assert len(cen["w"]) == 1` in the `wide == 0` branch closes it. I did not patch it (code of the
certificate programs is a separate agent's).

**Status of what is printed.** `nk_box_second.py` prints Z, Y0, Z2, r_min, r_max, ε and Δ, and "closes" when
`poly(r) = Y0 + (Z−1)r + Z2 r²/2 < 0` and `Z + Z2 r < 1` hold at r_min and r_max (`radius_test`, rechecked in arb from
the
record's floats). By the Newton–Kantorovich theorem that is: a zero within r_min, no other within r_max. At the center
e = 1/(D − 2) the box is one point. *Certified* at the four D, with the trusted code of A_finite_D.md §3.

**`nk_box_second_point.py`**, read in full:

- `mine`, `theirs`: read the two centers exactly (integers over 2^S for ours, the stored decimals of `nk_point.py`).
- `distance()`: ‖x̄₁ − x̄₂‖ in the ℓ¹ norm with weight ρ^p plus |Δω|, summed in float64, times (1 + 10⁻⁹), plus 10⁻²⁴
  for
  dropped entries. It asserts ρ ≤ ρ_a and ρ ≤ ρ_b, so a smaller-ρ box (5/128) measured against the single-D norm
  (41/1024) is an upper bound (‖·‖_{5/128} ≤ ‖·‖_{41/1024}). Without the assert this would be wrong; with it the
  mix-up of §6 (`rho_conv`) stops.
- Join: `a_in = d + rt <= r1`, `b_in = d + r0 <= rt` with rt = 1.006 × the radius printed (three digits) by
  `nk_point.py`. These are my two conditions of §3, with r₁ = r_max and r₀ = r_min of the second program.
- Box join: `in_box = db + r0 <= box.rmax`.
- Cone: `e · ‖c‖² < ρ` with ‖c‖ the center's.
- Δ: `2π / (ω + arb(0, r_min))`; stored Δ is the sum of the parts of `delta_all.csv` through `dd_parts.D_exact`, tested
  for containment in arb.

| printed | proved by the text? | status |
|---|---|---|
| Δ ± radius, "inside" | yes: r_min is an existence radius, the enclosure is that of ω ± r_min | *certified* |
| "same solution" (both joins) | yes, if the float64 `distance()` is the distance. The inflation (1 + 10⁻⁹), +10⁻²⁴ is stated in a comment, not derived. I checked it against `pack` (drops \|z\| ≤ 10⁻⁴⁰, keeps a remainder of about 10⁻³²), and the slack of the joins is 7 to 100 (§5). | *certified*, with that constant argued |
| "Delta balls overlap" | yes, arb | *certified*. It follows from the joins, so it is a check, not a second proof. |
| \|Y(0,1)\| = 2.72 | no. It is the center's, not the solution's, and nothing in the text says the solution is not Y = 0. It is: Y = 0 is 2.7 away and r_max ≤ 1.6e-10. | not a claim |
| e‖c‖² < ρ | for the center only | §3 |
| PASS | the logical `and` of the above | |

## 3. The join test and the cone, my own formulas

Notation: the two programs give balls B₁ = B(x̄₁, r₁) and B₂ = B(x̄₂, r₂) in the same space with the same norm
(x = (Y, ω), weight ρ^p, plus |ω|), the same gauge `Y(0,1) + Y(0,−1)` and the same unknowns. Program 1 proves: a zero of
F in B(x̄₁, r_min,1), no other in B(x̄₁, r_max,1). Likewise program 2. (`nk_point.py` proves one radius for both.)

**Join.** Let d = ‖x̄₁ − x̄₂‖.

- If d + r_max,1 ≤ r_max,2, then B₁ ⊂ B₂, the zero of 1 is in B₂, so it is the zero of 2.
- If d + r_min,2 ≤ r_max,1, then the zero of 2 is in B₁ and is that of 1.

Either direction gives x₁ = x₂, because uniqueness holds in the larger ball only. The script's `a_in` and `b_in` are
these
two, with `nk_point`'s one radius rt on both sides. *Proved* by the triangle inequality.

**Cone.** [A_all_spacetime.md](A_all_spacetime.md) Prop. 3b (*proved* under its hypothesis (H)): with
m = sup{c(u,θ): u ≤ ρ} ≤ ‖c‖, if e m² < ρ then there is a periodic ray, every ray satisfies 1 ≤ x ≤ m, and u_h ≤ e m²
< ρ.
The condition is on the solution's c. The script tests the center's ‖c‖ (a finite array, plus no tail). So the missing
step is a bound for ‖c(x) − c(x̄)‖ with ‖x − x̄‖ ≤ r. The report says no code bounds it. `c_change_89.py` does.

Let nY, nZ, nE, nc be the norms of the center's fields (the stored arrays plus the record's `eps_all` tails) and mY,
mc the
norms weighted by |μ|. Let z = ‖ΔZ‖, p = ‖ΔP‖, ε = ‖ΔE‖, a = ‖Δc‖ and r the radius in the norm of x (so ‖ΔY‖ + |Δω| ≤
r).
From the equations of A_all_box_second.md §1, with ‖B‖ ≤ 1/ρ, ‖𝒟‖ ≤ 1 and e₁ = e/(1 − e):

| step | bound |
|---|---|
| Z = B(cY) | z ≤ (a(nY + r) + nc r)/ρ + (r/(2ρ))(mc nY + nc mY) |
| P = ½(Y² + e u Z²) | p ≤ (r(2nY + r) + eρ z(2nZ + z))/2 |
| E = 𝒟[P + e₁ u E(P − E)] | ε ≤ p(1 + e₁ρ nE) + e₁ρ ε(nP + p + 2nE) + e₁ρ ε² (the smaller root of the quadratic) |
| c = exp(I E), I = ½∫ | a ≤ nc (exp(ρε/2) − 1) |

The last term of the first row is the change of B with ω: B's multiplier is 2(p+1)/(2p+2+iμω)/ρ and its derivative in ω
has size |μ|/(2(p+1)) times the multiplier. The four rows close on each other; I iterate them upward from a = 0, which
is the branch of the solution as r → 0. Then m ≤ nc + a. *Proved* (by hand, the derivation above); the numbers below are
float64 evaluations of norms of the stored integer arrays, so *numerical evidence* at 1e-13 relative, against slack of 5
or more.

Run on the author's records and on mine (identical to the digits shown at D = 1000 and 300), with r = the record's
r_max:

| D | r | ‖Δc‖ ≤ | m ≤ | e m² | ρ / e m² | the cone holds for every solution within |
|---|---|---|---|---|---|---|
| 100000 | 3.765e-10 | 1.497e-10 | 1.536706 | 2.4e-5 | 1695 | 1 (2.7e9 r) |
| 10000 | 3.468e-10 | 1.404e-10 | 1.536317 | 2.4e-4 | 170 | 1 (2.9e9 r) |
| 1000 | 1.540e-10 | 7.378e-11 | 1.532498 | 2.4e-3 | 17.0 | 0.815 (5.3e9 r) |
| 300 | 1.495e-11 | 1.031e-11 | 1.523104 | 7.8e-3 | 5.14 | 0.281 (1.9e10 r) |

(ρ = 41/1024 = 0.04004.) So the center's value is the solution's to 10 digits, and the cone condition holds at all four
D for the solution. The μ-weighted term of ΔZ has no tail bound; at D = 300 it is 8e-9 and would have to be 0.077 to
matter. The solution's c lies within 1e-10 of the center's, and the center's ‖c‖ test in the script was already right.

**Checks of the bound.** `--planted` solves the fields of the equations with a float64 FFT solver (P = 40, L = 120) at
the
center and at perturbed points (tags random, low, omega, high, r from 1e-6 to 1e-3), and requires the actual change
below
the bound. Largest actual/bound at D = 1000: 0.415 (c ≤ 0.131, Z ≤ 0.024, P ≤ 0.415, E ≤ 0.409). At D = 300: 0.291 (c
≤ 0.09, Z ≤ 0.022, P ≤ 0.291, E ≤ 0.276). Controls at D = 300 (exit codes):

| control | what it does | exit |
|---|---|---|
| `--mutate=r10` | r 10¹² larger | 1 |
| `--mutate=cone` | nc × 3 | 1 |
| `--mutate=small` with `--planted` | every bound 30 times smaller | 1 (actual/bound 9.7) |
| `--mutate=noyc` | drops the nc·r term of ΔZ | 0, not detected |
| `--mutate=noloop` | drops ΔZ from ΔP | 0, not detected |
| `--mutate=noexp` | a = nc ρ ε/4, half of the exponential's rise | 0, not detected |

The three that pass are changes below the planted check's resolution: it detects a bound smaller by a factor of about
3.4 in c, P, E and 70 in Z, and each of those terms is smaller than that. So the check can fail, but not on them.

## 4. What the sources of error are

| quantity | what the ± is |
|---|---|
| Δ ± r_min-radius of the second program | the radius of an arb enclosure of 2π/(ω ± r_min): *certified* existence radius |
| r_max of the second program | uniqueness radius, not an error bar |
| nk_point's r | the one radius of the first program for both existence and uniqueness |
| ‖Δc‖ ≤ a | a bound by hand, float64 norms |
| (stored − Δ)/radius = 3.4e-10 to 1.1e-9 | the dd value's distance to the enclosure's midpoint, in radii: a coincidence of digits, not an error bar |

## 5. Reruns

Python 3.14.10 in `venv-1326m` (python-flint 0.9.0, FLINT 3.6.0, numpy 2.5.4, scipy 1.18.1) on x86-64 Linux, one
thread each at nice 10. The author's runs are on an Apple M3. The commands are those of A_finite_D.md §4.

| run | wall time (mine) | peak memory (mine) | the author's time | exit |
|---|---|---|---|---|
| center D = 1000 | 5:56 | 959 MB | 197 s | 0 |
| center D = 300 | 6:49 | 959 MB | 232 s | 0 |
| box D = 1000 | 14:35 | 3.77 GB | 504 s | 0 |
| box D = 300 | 28:41 (14 min of it paused for memory; 860 s of compute) | 3.77 GB | 435 s | 0 |
| `nk_point.py` D = 1000 | 25:16 | 1.93 GB | 651 s | 0 |
| `nk_point.py` D = 300 | 44:30 | 2.83 GB | 1372 s | 0 |

`compare_records_89.py` (`out-89rev/cmp/records.md`) compares the box records:

| field | D = 1000 | D = 300 |
|---|---|---|
| Z, Z_far_j, ω, Δ, closes | identical to every digit | identical |
| Y0 | 3.0e-14 | 4.3e-13 |
| Z2, adag, r_max | 2.4e-13 | 8.5e-13 |
| r_min | 3.0e-14 | 4.5e-13 |
| center sha256 | differs | differs |

The differences are relative and come from the float64 matrix products of the center (OpenBLAS here, Accelerate there),
which the certificates absorb in their enclosures. The Δ enclosure and its midpoint do not move. `--mutate=z` (Z of the
first run moved by 1e-13) makes the comparison exit 1. The `nk_point.py` logs agree line for line in the lines with Z,
the
inequality and CLOSES (D = 1000: r = 1.15e-11, Z + C r = 0.6100, Δ = [1.6542408541 ± 5.10e-11]; D = 300: Z = 0.7546,
Δ = [1.6781710154 ± 1.91e-11]).

**The point script on my records** (mine at D = 1000 and 300, the author's at 10⁴ and 10⁵ because the cap does not allow
four more runs of 15 to 45 minutes each, and these two D were the ones asked for): exit 0 and the output CSV is
identical
to `data/nk_box_second_point.csv` in every cell, including the 30-digit Δ, and `--check` exits 0. The four controls
(`--mutate=stored|e|overlap|cone`) each exit 1. The same runs on the author's records and on a folder with only my
D = 1000 give the same outputs.

| D | centers apart | nk_point's r | theirs in mine | mine in theirs | best join slack | box centers apart | box r_max | box slack |
|---|---|---|---|---|---|---|---|---|
| 100000 | 9.9e-12 | 7.4e-11 | yes | yes | 7.4 | 2.8e-16 | 1.56e-10 | 1800 |
| 10000 | 1.0e-11 | 1.6e-10 | yes | yes | 16 | 2.8e-16 | 1.56e-10 | 1760 |
| 1000 | 9.6e-16 | 1.2e-11 | yes | yes | 100 | 2.6e-16 | 8.4e-11 | 730 |
| 300 | 1.0e-13 | 4.1e-11 | no | yes | 80 | 4.2e-24 | 2.6e-12 | 6.5 |

The join slack is the larger of r₁/(d + rt) ("theirs in mine") and rt/(d + r_min) ("mine in theirs") from the stored
CSV, with rt = 1.006 × nk_point's r. The box slack is r_max(box)/(d_b + r_min). D = 300 holds in one direction only
(0.36 the other way), which suffices.

The distance of the centers is
10⁻² or less of the radii at D = 1000 and 300 (and 10⁻¹ at 10⁴ and 10⁵), so a dropped d is not seen by the verdict (§6).

## 6. Faults of my own

Each fault replaces one exact piece of text in a copy of the script (the driver stops if the piece is not found once).
A fault is caught when the run exits 1. "Verdict" is the run without `--check`; "check" is the run with `--check`
against
the stored CSV. On the author's records:

| fault | verdict | check |
|---|---|---|
| none | passes | passes |
| join inequalities reversed | caught | caught |
| distance d left out of the join | UNCAUGHT | UNCAUGHT |
| r_min and r_max exchanged in the join | caught | caught |
| d × 10⁴ in the join | caught | caught |
| first center's powers weighted 2× in the distance | caught | caught |
| frequency difference left out of the distance | UNCAUGHT | caught |
| nk_point's radius × 0.9 | UNCAUGHT | UNCAUGHT |
| Δ without the existence radius | caught | caught |
| stored Δ × (1 + 10⁻⁹) | caught | caught |
| ‖c‖ × 2.4 | caught | caught |
| ‖c‖ × 0.5 | UNCAUGHT | caught |
| box join without d_b | UNCAUGHT | UNCAUGHT |
| box join with d_b × 10¹⁴ | caught | caught |
| box join against r_min | UNCAUGHT | UNCAUGHT |
| e from D − 1 | caught (assert) | caught |
| box join in the single-D norm | caught (assert in `distance`) | caught |

(Sixteen faults. The rows `d × 10⁴` and `d_b × 10¹⁴` were run on my records only, and the other rows on the author's.
On my records the unmodified copy passes, `d × 10⁴` and `d_b × 10¹⁴` are caught by the verdict and by `--check`.)

The six that are not caught by the verdict are all faults of a quantity with a slack of 10 or more at the four D. Only
`--check` against the stored table reaches some of them. The tests can fail (the `×10⁴` and `×10¹⁴` copies show it), but
at these four D they are not tight enough to detect a dropped distance, a 10% error of a radius or the use of r_min in
place of r_max.

**Faults in copies of the second program** (interval at D = 1000, same centre; `out-89rev/faults`):

| fault | Z | Y0 | r_min | r_max | closes |
|---|---|---|---|---|---|
| none | 0.59137853 | 4.6905e-14 | 1.14831e-13 | 1.53977e-10 | yes |
| N1: e at the nodes × 1.01 | 0.59189382 | 4.6927e-14 | 1.15030e-13 | 1.53227e-10 | yes |
| N2: b × 0.99 in `consts` | 0.59135836 | 4.6835e-14 | 1.14655e-13 | 1.53985e-10 | yes |

A 1% error of e in the derivative bounds moves Z by 0.1% and does not move the verdict. Y0 moves by 0.05% (N1) and
0.15% (N2).
So "closes" does not test e in the bounds. Only the digits against a second run do, which is what the rerun of §5 does
(Z agrees to every digit). I do not
count this as a defect of the certificate: the closing condition is far from tight (Z = 0.59 against 1) and an e error
of
1% is large against the error of the proof (a bound is rigorous or not, not nearly rigorous). It is a limit of the
control: no check of the form "break e and see it fail" exists for that term.

## 7. What #89's "Done when" still lacks

"A certified enclosure of the solution and of Δ at that D, containing our double-double value, reviewed."

- **Enclosures:** exist at D = 300, 1000, 10⁴ and 10⁵ and contain the double-double value, to 1e-9 radii (table of
  A_finite_D.md §3). Reproduced at D = 1000 and 300 here; at 10⁴ and 10⁵ the author's records read by the point script.
  The task named D near 40 to 60. The lowest certified D is 279.8 (§14 of A_all_box_second.md) and 200 with the first
  program alone.
- **Review:** this note. Not yet reviewed: the first program's code at finite D (A_all_finite_review.md calls its bounds
  *numerical evidence* from one reading, and the code has changed), the join script's constants 10⁻⁹ and 10⁻²⁴ in
  `distance()` (argued here from `pack`, not proved), and the equations of §1 of A_all_box_second.md against the
  physical
  equations (that is the box review's).
- **The cone** is checked in the script for the center only. My bound (§3) closes it; the code is mine, so it is not yet
  second-reviewed.
- **The basin of Theorem B** (the other half of the issue's *What*): not touched. The solution is not shown to lie in
  Theorem B's uniqueness class, Theorem B is *certified* only for the one-harmonic model, and its solutions are not
  shown to form one branch in n. The D = 8.25 to 67.77 solutions of Corollary C are *numerical evidence* only.
- **Status words.** A_finite_D.md says "*certified*" for the four D while stating in the same note that the note, the
  one-dimension use of the second program and the join script are not reviewed. After this review the first two
  statements are reviewed; the last one is not.
- **Platform.** Both programs were run on one platform each by their author (arm64 macOS). The rerun on x86-64 Linux
  gives
  the same Δ enclosure to every digit, which supports but does not prove that the certificate does not depend on the
  machine.

## 8. Proposed changes (not made)

1. `nk_box_second.py`: assert `len(cen["w"]) == 1` where `shift_to` returns the shift-0 center (§2).
2. `nk_box_second_point.py`: bound the change of c (`c_change_89.py`) in place of the center's ‖c‖, or state in its
   docstring that the cone line is the center's.
3. A_finite_D.md: say that the cone line is the center's, and that the verdict does not test the join's distances at
   these four D (slack of 7 to 100, §5).
4. Add a control to the point script's `--mutate` set that drops d from the join (it passes today).
