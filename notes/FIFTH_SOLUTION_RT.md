# The fifth echoing solution below D 6.25, in Reiterer and Trubowitz's form (#1326)

**Verdict.** Work in progress. *Numerical evidence.*

## 1. From the log grid to the shooting form

The stored states of solution 5 (`hp/data/points_log_s5.csv`, D 6.25 and up) are on a grid in the logarithm of the
radius. `solver/rt/log_to_rt.py` maps one to a start for `rtshoot newton`, which solves the equations of
[RT_FORMULATION.md](RT_FORMULATION.md) with the constraint joined in the weak directions. Both scripts and the solver
are those that carried solution 4 to low D.

| D | Δ, shooting form, 96 points | stored Δ | difference | error by the equations' rows | constraint |
|---|---|---|---|---|---|
| 7 | 8.278286184024 | 8.278286184495 | −4.7×10⁻¹⁰ | 1.1×10⁻⁹ | 2.8×10⁻¹¹ |
| 6.6 | 9.031752038732 | 9.031752045880 | −7.1×10⁻⁹ | 3.5×10⁻¹⁰ | 1.5×10⁻¹¹ |

The noise levels must end at 10⁻²⁶. Stopped at 10⁻¹⁹, the equations do not determine Δ (error 10⁻⁶, the width of the
prior), and agreement with the stored value would only show that the start was kept.
