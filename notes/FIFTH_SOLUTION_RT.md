# The fifth echoing solution below D 6.25, in Reiterer and Trubowitz's form (#1326)

**Verdict.** Work in progress. *Numerical evidence.*

## 1. From the log grid to the shooting form

The stored states of solution 5 (`hp/data/points_log_s5.csv`, D 6.25 and up) are on a grid in the logarithm of the
radius. A script made for solution 4, `log_to_rt.py` (not yet on the main branch), maps one to a start for
`rtshoot newton`, which solves the equations of [RT_FORMULATION.md](RT_FORMULATION.md) with the constraint joined in
the weak directions.

| D | Δ, shooting form, 96 points | stored Δ | difference | error by the equations' rows | constraint |
|---|---|---|---|---|---|
| 7 | 8.278286184024 | 8.278286184495 | −4.7×10⁻¹⁰ | 1.1×10⁻⁹ | 2.8×10⁻¹¹ |
| 6.7947 | 8.647489141802 | 8.647489143377 | −1.6×10⁻⁹ | 2.0×10⁻¹⁰ | 2.4×10⁻¹⁰ |
| 6.6 | 9.031752038732 | 9.031752045880 | −7.1×10⁻⁹ | 3.5×10⁻¹⁰ | 1.5×10⁻¹¹ |
| 6.4205 | 9.418868089121 | 9.418868088903 | +2.2×10⁻¹⁰ | 2.3×10⁻¹⁰ | 1.2×10⁻⁹ |
| 6.25 | 9.818630875217 | 9.818630875883 | −6.7×10⁻¹⁰ | 1.4×10⁻¹⁰ | 1.4×10⁻¹⁰ |

At D 6.7947 and 6.4205, which are not rows of `points_log_s5.csv`, the stored Δ is the log grid's state's own.

The noise levels must end at 10⁻²⁶. Stopped at 10⁻¹⁹, the equations do not determine Δ (error 10⁻⁶, the width of the
prior), and agreement with the stored value would only show that the start was kept.

With the solver's default settings D 6.25, 6.4205 and 6.7947 did not solve: at noise 10⁻¹⁹ the steps stayed near
10⁻⁷, above that stage's goal of 10⁻⁹. They solve with `--curve=1e-14 --tol=1e-4`, which lets steps of 10⁻⁷ pass that
stage; D 7 and 6.6 solve with the defaults.
