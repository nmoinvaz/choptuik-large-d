# A_all_second_box: a box of dimensions for the second echoing solution

**Nothing here is certified on a box yet.** The samples of the box run on another machine. One finite dimension,
D = 20002, closes (section 5). No independent review has been made of this note, of `nk_box.py` at these settings, or of
the options `--xsum=small` and `--errv=weighted`. This note has the statement the run would certify, the settings, the
forecast, the commands and the checks.

## 1. What the run would certify

Let e = 1/(D − 2). The box is 0 ≤ e ≤ 1/10000, every real D ≥ 10002 and D = ∞. The method is that of
[A_all.md](A_all.md) section 7: the center x̄(e) = (Y, ω) and the approximate inverse X′(e) are polynomials of degree 8
in e, the bounds of Lemma 2 are taken at 27 Chebyshev points, and they are carried to the whole box.

If `nk_box.py join` exits 0, then for every e in the box F(·, e) has exactly one zero within the printed radius r of
x̄(e), in the norm Σ|Y_(j,μ)|ρ^j + |ω| with ρ = 1/36, and the zero is real. By Lemma 1, which holds at finite D
([A_all.md](A_all.md) section 6), it is a solution with period Δ = 2π/ω in the logarithm of ξ, regular at the center and
analytic for |u| < ρ.

Two more checks give the statement about the second solution (`nk_box_join_point.py`):

- at D = ∞ the box's zero is the one of [A_all_second.md](A_all_second.md) section 12, because the ball certified there
  lies in the box's ball;
- over the whole box Δ stays apart from the first solution's Δ on its own box, so the two solutions differ at every D.

The result would be a value of the D_0 above which the second solution exists: D_0 = 10002. Nothing is claimed about
growing modes at finite D, or about solutions outside the ball.

## 2. What the program needed

`nk_box.py` takes ρ and the block from its command line, and the start is that of `nk_point.py`. One constant did not
fit the second solution. The allowance for the rounding of the float64 sum X′(e) = Σ X_k T_k was 20 K · 2.3e-16 ·
Σ‖X_k‖, times (2 + Op) in the columns. Here ‖X′‖ = 6.2e10 and Op is about 490, so the allowance is 1.39 at K = 9, more
than the whole of Z (`second_box_plan_361.py --default`: no number of samples closes).

`--xsum=small` sums the terms k ≥ 1 first and X_0 last, and takes the bound of that order. With u = 2⁻⁵³, per real part:
T_0 = 1 exactly, so X_0 takes only the last addition, u|X_0|. A term k ≥ 1, with |T_k| ≤ 1, takes the rounding of t_k to
float64 (2u if not to nearest), of the product (u), of at most K − 2 additions among these terms and of the last one:
(K + 2)u|X_k|. A complex modulus keeps both bounds. So the error is at most u‖X_0‖ + (K + 2)u Σ_{k≥1}‖X_k‖, and the
program takes 2.3e-16 ≥ 2u in place of u. The allowance falls to 0.011. This replaces the paragraph "X′ in float64" of
[A_all.md](A_all.md) section 7 when the option is given.

**The tolerance of E's derivative.** At e > 0 the matrices get E's derivative by iteration, which stops when the
remainder is below `--tol` (default 2e-9) or after 12 steps. At D = ∞ there is nothing to iterate, so section 12 of
[A_all_second.md](A_all_second.md) never met it. The columns carry errf, and errf contains |X′A| · rem · back. With
|X′A| = 1.3e9 the default cannot close: `nk_point.py` at D = 20002 gave columns of 45, of which 44 were errf and the
rounding of the block, after 2 steps with 2e-9 left. Every call that bounds columns therefore takes `--tol=1e-14`.

At M2 = 41, errf's three parts (`logs/tol_test.log`, `logs/tol_test_1e4.log` of the raw folder):

| D | tol | steps | left | remainder part | factors | fields |
|---|---|---|---|---|---|---|
| 20002 | 2e-9 | 2 | 1.7e-9 | 43 | 0.064 | 4e-4 |
| 20002 | 1e-14 | 4 | 9.4e-18 | 2.4e-7 | 0.064 | 4e-4 |
| 10002 | 2e-9 | 3 | 1.9e-12 | 0.050 | 0.067 | 4e-4 |
| 10002 | 1e-14 | 4 | 2.8e-16 | 7.3e-6 | 0.067 | 4e-4 |

The inverse does not need the option. At D = 20002 an X′ formed at 2e-9, read on the matrices of 1e-14, gives the same
block and next columns as one formed at 1e-14, 0.1160 and 0.5699.

The term is part of the bound, so a loose tolerance only costs sharpness. For the first solution it cost nothing that
mattered: the largest |X′A| in the stored sample logs of its boxes is 4.52e5 (box 4, raw
`I361-box4-mm5/samples_logs/s0.log`), where |X′A| · tol is 9e-4.

**The rounding of V at e > 0.** V holds what the columns are made of, and its rounding is bounded by γ times the same
chain run on the moduli of every operand (`Matrices.weighted`, with X′'s row sums as weights). `nk_point.py` did that at
D = ∞ only. At e > 0 it took γ · ‖X′A‖ · Op on every column, which is 1.8 here: at D = 20002 the certificate at tol
1e-14 gave Z = 2.44, with 2.04 in the block and 2.44 next to it, and it did not close (`logs/point_20002_tol.log`).
`--errv=weighted` takes the chain on the moduli at e > 0 too. That chain then has E's iteration in it.

*Lemma.* Let d_0 = H S and d_(n+1) = H (S + M d_n), with H ≥ 0 and S ≥ 0 entry by entry and M a linear map with no
negative coefficient. Then d_n does not decrease with n. *Proof.* d_1 − d_0 = H M d_0 ≥ 0, and
d_(n+1) − d_n = H M (d_n − d_(n−1)).

On the moduli H, S and M are of this kind, and every later operation of the chain adds and multiplies numbers that are
not negative. The float chain takes its own number of steps in each piece of columns. `weighted` takes the largest of
them in every piece, so it is at least each column's own chain. γ = γ(n) · (2 m_it + 12) counts the sums of those m_it
steps. The other roundings are not γ's: a, b and h = 1/(1 + e₁(2j + 2)) are rounded factors, and errf pays for them with
its 1e-13 · Op, as it pays for the fields' errors and for what the iteration leaves. The column of w takes the iteration
in `weighted` as well, but its bound zw is left as it was, on γ · Op. A sample stores zw together with the near
columns, as own = max(largest near column, zw), and `join` carries own + τ from the nodes to the box. zw is 0.46 at
D = 20002, under the near columns, so it does not set that entry.

`nk_point.py` now prints a warning when rem · |X′A| is above 1e-3 (`nk_point_tol_check.py`).

The other additions change no number of the first solution: `--ell` (the ellipses, a list built into the program
before), `run` (one process, X′ kept in memory, the same numbers and the same tag as the separate commands) and
`--M2inv` (the window of the matrices an inverse is formed from, default M2).

## 3. Settings

| setting | value |
|---|---|
| ρ | 1/36 |
| block J, M | 90, 41 |
| center box J_c, M_c | 130, 121 |
| window M2 | 161 |
| cuts dN, dL | 80, 130 |
| nodes K, samples N | 9, 27 |
| ellipses | 3, 5, 8, 12, 16, 20, 25, 30, 35 |
| rounding of X′ | `--xsum=small` |
| tolerance of E's derivative | `--tol=1e-14` |
| rounding of V | `--errv=weighted` |

## 4. Forecast

At single values of D, from centers solved to 1e-10 (`second_box_reach_361.py`). The columns are without the cut and
rounding terms of the block; "high" is the bound of the powers j > 91 with its rounding allowance errf.

| D | e | ‖X′‖ | ‖X′A‖ | block | next | errf | high |
|---|---|---|---|---|---|---|---|
| ∞ | 0 | 6.20e10 | 1.249e9 | 0.115 | 0.564 | 0.061 | 0.652 |
| 29858 | 3.35e-5 | 6.40e10 | 1.289e9 | 0.116 | 0.568 | 0.063 | 0.657 |
| 4002 | 2.5e-4 | 7.86e10 | 1.575e9 | 0.119 | 0.595 | 0.077 | 0.694 |
| 2146 | 4.67e-4 | 9.64e10 | 1.928e9 | 0.123 | 0.623 | 0.095 | 0.734 |
| 1002 | 1e-3 | 1.60e11 | 3.26e9 | 0.131 | 0.695 | 0.163 | 0.855 |
| 502 | 2e-3 | 4.30e11 | 8.90e9 | 0.146 | 0.842 | 0.456 | 1.246 |

The centers and the log are in raw folder `I361-361s2box` (`reach/`, `logs/reach_tol.log`):

```bash
python3 second_box_reach_361.py START reach/n2.json reach/n1.json reach/n0.json reach/e1m3.json reach/e2m3.json 90 41 \
  --high0=0.6519 --Jc=130 --Mc=121 --rho=1/36 --M2=41 --dN=80 --dL=130 --tol=1e-14
```

The count of samples for the box, by the arithmetic of `join` (`second_box_plan_361.py` on the log of
`second_box_forecast_361.py`; `logs/plan.log` holds the command of every row here and in section 10).

`join` closes when R + (Z − 1) r + C r²/2 < 0 and Z + C r < 1 at r = 2R/(1 − Z), where R is X′F on the box. That needs
(1 − Z)² > 2 C · X′F, not only Z < 1. With C = 1.29e13 (at D = 20002) and X′F = 1.13e-16 (N = 27), it is Z ≤ 0.945.
Commit `1dde7ce1c`, made after the samples' commit, bounds C by the majorant's own series and gives 1.97e12 on the same
numbers (`logs/curv.log`), so Z ≤ 0.978. The samples do not use C. But a sample's tag hashes `nk_point.py`, so a `join`
run from that commit refuses samples made by `1b30b671c`. `nk_box_join_curv.py` (section 6) puts that bound in place
without touching the files.

τ is the largest a sample prints. It was 0.035 at sample 13: 0.011 from the rounding of X′, the rest from H frozen
above the power N, which grows with ‖X′A‖. The near column is the largest at a node with all its terms.

| near column at a node | N | Z | X′F on the box |
|---|---|---|---|
| 0.68 | 27 | 0.928 | 1.1e-16 |
| 0.69 | 27 | 0.941 | 1.1e-16 |
| 0.70 | 29 | 0.925 | 9.2e-17 |

The high-power column is taken as 0.67 and X′F at a node as 3.8e-17.

## 5. At D = 20002, one point

With the settings of section 3 and no box, `nk_point.py` closes at D = 20002, the middle of the box in e:

| quantity | value |
|---|---|
| R | 3.77e-17 |
| Z: block 0.5400, next to the block 0.6614, j > 91 0.6601, \|μ\| > 161 0.6111, w 0.46 | 0.6614 |
| C | 1.29e13 |
| r | 2.23e-16 |
| R + (Z − 1) r + C r²/2 | −3.74e-17 |
| Z + C r | 0.6643 |
| Δ | 1.4968676398979867 ± 8.9e-17 |

The ± is the radius of the ball that holds the one zero. So at D = 20002 there is one solution within 2.2e-16 of the
center. The first solution's Δ over [0, 1/2000], which holds this e, is 1.65 ± 6.1e-3 (`data/nk_box1.json`), so this is
another solution. `python3 hp/delta_nodes.py 2 20002` gives 1.4968676399.

```bash
python3 nk_point.py CENTRE 20002 90 41 --Jc=130 --Mc=121 --rho=1/36 --M2=161 --dN=80 --dL=130 --tol=1e-14 --errv=weighted
```

CENTRE is `forecast/c3_1.json` of raw folder `I361-361s2box`. The run was made with commit `1b30b671c`, the samples'
commit. The run took 5934 s on one thread and 5.55 GB (`logs/point20002_full.log`). Its control `--mutate=shift`, which
moves ω by 1e-6, exits 1: R = 2.94 against 3.77e-17, and it does not close (6103 s, 5.56 GB,
`logs/point20002_shift.log`). This run's C is Cauchy's. The join of the box takes C from commit `1dde7ce1c` (section 6).

## 6. Commands

The samples of the box are made with commit `1b30b671c`. It is `b58842676` with two changes that only make `nk_point.py`
faster: rows that are zero are left out of each piece of columns, and the chain on the moduli runs in real numbers.

From `solver/inner_conv`, every machine at one commit and with LF line endings, because a sample's tag hashes the
program files. `START` is `centre_36_m131.json` of raw folder `I361-second-nk-mm5` (sha256
`5981245316894f4e0f1d6ef59bf104021eced83925287a1d93ba2d321214f731`).

```bash
OPT="--rho=1/36 --Jc=130 --Mc=121 --M2=161 --dN=80 --dL=130 --xsum=small --ell=3,5,8,12,16,20,25,30,35 --tol=1e-14 --errv=weighted"
DIR=box10002; mkdir -p $DIR
python3 nk_box.py nodes 0 1/10000 9                                    # prints "k D"
python3 nk_point.py START D 90 41 $OPT --centre=1 --goal=1e-27 --save=$DIR/c$k.json
python3 nk_box.py inverse 0 1/10000 9 $DIR 90 41 $k $OPT --M2=55       # k = 0..8
python3 nk_box.py poly 0 1/10000 9 $DIR 90 41 $OPT
python3 nk_box.py sample 0 1/10000 9 $DIR 90 41 27 $i $OPT             # i = 0..26
python3 nk_box.py join 0 1/10000 9 $DIR 90 41 27 $OPT
```

`--M2=55` is for the inverses only: the block's inverse uses no column above M, and any X′ is allowed. No
`nk_box.py margin` run is needed: this `nk_point.py` asserts the bound of the contraction constant on the whole ball
each time it encloses E.

`nk_box_join_curv.py` takes the arguments of `join`, runs it on the files the samples were made with, and replaces only
`Point.curvature` in memory by that of `1dde7ce1c` (from git, or `--source=FILE`). It prints both bounds C and both
verdicts, and exits 0 only if the new one closes and passes its own check:

```bash
python3 nk_box_join_curv.py join 0 1/10000 9 $DIR 90 41 27 $OPT         # and with --mutate=center, inverse0, curv
```

Controls, both must exit 1. Only one end sample is made with the wrong polynomial; `join` takes the largest value over
the samples, so that is enough.

```bash
for m in center inverse0; do
  python3 nk_box.py sample 0 1/10000 9 $DIR 90 41 27 0 $OPT --mutate=$m
  for i in $(seq 1 26); do cp $DIR/s27_$i.npz $DIR/s27_$i$m.npz; done
  python3 nk_box.py join 0 1/10000 9 $DIR 90 41 27 $OPT --mutate=$m
done
```

After a closed `join`, with its radius and Δ written to `box.json` in the form of `data/nk_box1.json`. `POINT` is the
center of the certificate of section 12, `s2/centre_36_big.json` of raw folder `I361-second-dh370`
(sha256 `2ca8109cb8fe0b59da2e63b7ebf6954edbed2abba58bc4799b661f3795928a7d`), and 2.06e-16 is that certificate's radius:

```bash
python3 nk_box_join_point.py box.json $DIR/poly.json POINT --r=2.06e-16 --first=data/nk_box1.json
```

## 7. Checks that can fail

| check | what it shows | exit | control, exit |
|---|---|---|---|
| `nk_box_xsum_check.py --xsum=small` | the rounding bound holds against exact sums (error 3.3e-6, bound 2.3e-5) | 0 | `--mutate=tight`: 1 |
| `nk_box_same.py` on one small sample | the defaults give the first solution's numbers bit for bit | 0 | `--mutate=ulp`: 1 |
| `nk_point.py` at D = 20002, section 5 | one finite dimension of the box closes (Z = 0.6614, R = 3.77e-17) | 0 | `--mutate=shift`: 1 |
| `nk_box_join_point.py` on planted records | the two tests of section 1 pass on a known case | 0 | `--mutate=shift`, `--mutate=same`: 1 |
| `nk_point_tol_check.py` on a small case at finite D | the warning fires at tol 2e-9 and not at 1e-14 | 0 | `--mutate=loose`: 1 |
| `nk_point_errv_check.py` at D = 20002, small block | V in float64 and in 128-bit arb differ by at most 3.7e-4 of γ · weighted; `weighted` is the float chain's on the moduli | 0 | `--mutate=short`, `small`, `tight`: 1 |
| `nk_box_join_curv.py` on a box planted from the numbers of section 5 | both bounds close it; the new C is at least the majorant's second difference (0.99 of it) | 0 | `--mutate=curv`, `center`, `inverse0`: 1 |
| `second_box_reach_361.py --high0=0.6519` | at D = ∞ it gives the high-power bound of section 12 | 0 | `--mutate=noback`: 1 |

The case of `nk_point_errv_check.py`, with CENTRE the center at D = 20002 (raw folder `I361-361s2box`,
`forecast/`). γ/1000 would still pass it, so `--mutate=tight` takes γ/10000:

```bash
python3 nk_point_errv_check.py CENTRE 6 5 --Jc=30 --Mc=23 --M2=9 --dN=40 --dL=30 --N1=12 --Lm=11 --rho=1/36
```

Not yet run: the box's controls `--mutate=center` and `--mutate=inverse0`.

## 8. Comparison with the solver of hp/

`python3 hp/delta_nodes.py 2 10002 20002 2002`, run from the repository's root, interpolates the double-double solver's
Δ(D) of this solution, which shares no code with these programs. It gives 1.4977121455, 1.4968676399 and 1.5044555708.
The centers solved here have Δ = 1.4977121455464 at D = 10002 and 1.4968676398980 at D = 20002.

## 9. What the claim would rest on

The lemmas and trusted code of [A_all.md](A_all.md) sections 3, 4, 6 and 7: python-flint and FLINT, numpy's products
(IEEE float64 and any summation order). The terms `nk_point.py` takes at the second solution
([A_all_second.md](A_all_second.md) section 12), with its model of the rounding of a matrix product. The bound of
section 2 of this note.

## 10. Toward D ≥ 2002

These are forecasts by the same arithmetic (`logs/plan.log`, `logs/plan_curv.log`). The values at the nodes are
estimated from the single centers of section 4, with τ scaled by ‖X′A‖. N is the smallest that closes.

| box | smallest D | K | Z | N | N with C of `1dde7ce1c` |
|---|---|---|---|---|---|
| [0, 1/10000], near 0.69 | 10002 | 9 | 0.94 | 27 | 27 |
| [0, 1/2000] | 2002 | 12 | 0.96 to 0.98 | 131 | 99 |
| [0, 1/2000], errf's 1e-13 taken as 3e-14 | 2002 | 12 | 0.95 to 0.98 | 77 | 67 |
| width 1e-4 ending at 7e-4, bounds B of the first box | 1430 | 9 | 0.96 to 0.98 | 131 | 65 |

C of the larger boxes is scaled from D = 20002 by the same factor.

So D = 2002 is within the method, at four times the samples of the first box, or about 2.5 times with errf's factor
sharpened. What grows with D decreasing is errf = |X′A| · 1e-13 · Op, the allowance for the rounding of the factors of
the float products, the rounding of V, and τ: |X′A| is 1.25e9 at D = ∞ and 8.9e9 at D = 502. With this block nothing
is forecast to close much below D = 1400. Going lower needs those terms sharpened (section 4 of [A_all.md](A_all.md)
takes 3e-14 for errf's) or a larger block.
