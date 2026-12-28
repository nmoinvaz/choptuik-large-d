# A_all_modes_wave_grid: tensor and vector modes of solution 1 on a grid in x, D = 4 to 10 (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/inner_conv/mode_wave_grid2.py`, table
`solver/inner_conv/data/mode_wave_grid2.csv`; logs, forecasts and every eigenvalue of every grid: raw folder
`I1335-wave-grid/` (README.md). Method of [A_all_modes_scalar_grid.md](A_all_modes_scalar_grid.md). Equations:
[tensor](A_all_modes_tensor.md), [vector](A_all_modes_vector.md). Nothing here is reviewed.

**Verdict.** **No tensor or vector mode with l = 2, 3 grows at D = 10, 8, 6 and 5** (*numerical evidence*): no
eigenvalue of any grid (M = 12 at D ≥ 6, M ≥ 24 at D = 5) has Re λ above −1.22 (tensor) or −1.04 (vector). The slowest
reproduced rates, l = 2 (section 3): tensor −1.895 ± 0.98i, −1.774 ± 0.46i, −1.518 ± 0.41i, −1.250 ± 1.17i at D = 10, 8,
6, 5 (above −2 by 0.11, 0.23, 0.48, 0.75); vector −1.239 ± 1.60i, −1.212 ± 1.18i, −1.145 ± 0.44i, −1.042 ± 0.24i,
against 1 − l = −1. Both rise as D falls; I do not extrapolate. **D = 4 is not decided.** Vector l = 2 has a reproduced
pair, −0.683 ± 1.668i (κΔ = −2.35; 5 of 6 grids), but 16 single-grid eigenvalues with Re up to +0.57 (l = 2) and +0.90
(l = 3) also pass the off-grid test, none repeated by another grid; l = 3 has no reproduced slow rate. The tensor type
does not exist at D = 4 (a 2-sphere has no tensor harmonics). Published decay at D = 4 (axial) and D = 5 (tensor) is not
compared: no file here holds the numbers. **Not done:** section 5.

## 1. What is solved
Both types are R_T1 = 0 of the two notes with the background's c = α/a and a on the nodes of a `dss.py` state: x⁻ᵖ∂ₓ(xᵖ
c ∂ₓψ) − (∂τ + x∂ₓ + 1)Π − c a² Λψ/x² = 0, Π = (∂τψ + x∂ₓψ)/c. Tensor: ψ = e^(λτ) x^l f, p = n, Λ = l(l + n − 1).
Vector: Ω = e^((λ−n)τ) x^(n+l) f, p = −n, Λ = (l − 1)(l + n). f is a polynomial in z = s/(s + β), s = x², of degree Nx −
1, times the harmonics |m| ≤ M of one parity class; no condition at x = 1. One field, one equation: the pencil is E₀ +
λE₁ + λ²E₂, dense. **The unused equation** is replaced by the residual of each eigenfunction on Nx + 4 nodes
(`off-grid`); every eigenvector of every λ passes it at 10⁻⁹ to 3×10⁻³ (the filter's limit), so it cannot tell a mode
from pollution and reproduction by other grids is the test. The metric has only even harmonics, so the odd class is the
even one shifted by iω; rates are of the even class. **Which of the four points matters.** (1) c_x from the field
equations: no; with nodal derivatives (`--spectral=1`) the l = 0 zeros move by at most 1.4×10⁻⁴ (D = 10, 6, 5, 4) and
the −2 mode of D = 10 by at most 5.1×10⁻³. (2) The map z: **yes**; β = 0 puts the tensor l = 0 zero 1.6×10⁻² off at D =
10 (7×10⁻⁵ with β = 0.3) and finds no −2 mode at D = 10 or 6. (3) Taylor rows at the cone: not tried (no gain in the
scalar note; the exact version needs the background's series there). (4) Shift-and-invert and reproduction: two grids
are too few for a pair (Re changes 10⁻² under Nx − 2), so `cluster` groups the physical eigenvalues of many grids: A, 16
(Nx 18 to 24 × β 0.1 to 0.4, M = 12) and 4 at M = 16; B, 12 (β 0.05 to 0.15); **C, 6 (Nx 28 to 36 × β 0.05, 0.1, M = 24)
and 4 at M = 32**, for D = 5, 4. D = 4 needs M ≥ 24 and Nx ≥ 28 (section 2).

## 2. Tests (logs in the raw folder; each control exits 1, each test 0 unless a row says FAIL)
| test | result | control |
|---|---|---|
| `flat`, both types, l = 2, 3, n = 8, 6, 3, Nx 4 | −l − k, k = 0..3, each once, to 1.1×10⁻⁸ | `parity`, `angular`: 12 FAIL lines each |
| `opcheck` (pencil against R_T1 evaluated directly on a random polynomial) | 1.1×10⁻¹⁵ tensor, 9×10⁻¹⁶ vector (D 10, l 2); 3.6×10⁻¹⁵ (D 4, l 3) | `a1` (a = 1 in the angular coefficient): 3.5×10⁻³, 1.9×10⁻³; `angular`: 6.1×10⁻², 2.6×10⁻² |
| `bgcheck` (x c_x of the field equations against the spectral derivative of c) | D 10: 2.9×10⁻¹⁰; D 4: 4.4×10⁻⁸ at Nx 40, β 0.05, **FAIL 3.2×10⁻⁵** at Nx 24, β 0.1 | |
| `zero` D = 10, 8, 6; (Nx, M, β) = (20, 12, 0.3), (18, 12, 0.3), (20, 8, 0.3) | tensor l = 0 even (ψ = 1) ≤ 3×10⁻⁷; odd (ψ = the field) ≤ 2.0×10⁻³ (≤ 8×10⁻⁵ at (20, 12)); vector l = 1 odd ≤ 2.7×10⁻⁴; 1 − cos ≤ 2×10⁻³ | `parity`: tensor even and odd FAIL, exit 1 |
| `zero` D = 5; (32, 24, 0.05), (24, 12, 0.1) | tensor odd 1.5×10⁻⁴, 2.1×10⁻⁴; vector 2.3×10⁻⁶, 1.1×10⁻⁴ (at (20, 12, 0.3): 1.2×10⁻³, 2.0×10⁻³ FAIL) | |
| `zero` D = 4; (32, M, 0.05) for M = 24, 20, 16, 12; (24, 12, 0.1) | tensor odd, vector: 3.2×10⁻⁷, 2.3×10⁻⁶; 1.1×10⁻⁵, 2.0×10⁻⁵; 4.1×10⁻⁵, 4.2×10⁻⁵; 2.0×10⁻⁴, 1.9×10⁻⁴ (1.3×10⁻⁴ to 2.2×10⁻⁴ at Nx 28 to 40); 7.7×10⁻⁴, **FAIL 6.8×10⁻³** | |
| `static` (vector, Ω = r^(n+l), λ = −l, f = 1) | zero to 10⁻¹⁵ for l = n (D 4, 5, 6) | l ≠ n: 0.05 to 0.47 |
| tensor against the series route (`mode_wave_grid.csv` of branch `wip/i1335-low`) | D 67.74, 60.0056, Nx 5 to 10: l = 2 within 5.5×10⁻³ of −2.000004, l = 3 within 1.3×10⁻² of −3.000007 | |
| vector against the series route, D = 67.74, l = 2 | **not reproduced**: −0.65 to −2.9, moving with Nx (series −1.052) | |
The l = 1 vector zero is λ = 0, not the constant rotation: for any w with □ₙw = 0 the dual potential (Ω_r = rⁿ(a/α)w_t,
Ω_t = rⁿ(α/a)w_r) solves the l = 1 equation, and w = the field gives λ = 0 (odd class). The rotation w = kt gives −1 in
flat space and is not exact on the echoing background (a/α depends on t). `zero` compares the eigenfunction with N/c
from the state (N = φ_τ + xφ_x equals the state's `pt` to 10⁻⁹ to 10⁻⁶; 10⁻³ at D = 4, Nx 24).

## 3. Rates (even class; Re λ ± Im λ i; brackets: grids with it / all grids, IQR of Re over them, Re at the larger M)
The IQR is the spread over the choice of grid, not an error bar: all grids share the equation and the rounding. The
table is `mode_wave_grid2.py md`: D ≥ 6 from family A, D = 5, 4 from C; the rightmost eigenvalue in half the grids.
| D | tensor l = 2 | tensor l = 3 | vector l = 2 | vector l = 3 |
|---|---|---|---|---|
| 10 | −1.895 ± 0.980i (11/16, 1×10⁻²; −1.888) | −2.748 ± 0.266i (8/16, 3×10⁻²; −2.729) | −1.239 ± 1.597i (11/16, 3×10⁻³; −1.239) | −2.194 ± 0.789i (10/16, 2×10⁻²; −2.194) |
| 8 | −1.774 ± 0.462i (11/16, 5×10⁻³; −1.770) | −2.578 ± 0.448i (10/16, 1×10⁻²; −2.578) | −1.212 ± 1.176i (14/16, 6×10⁻³; −1.211) | −2.130 ± 0.155i (12/16, 2×10⁻²; −2.134) |
| 6 | −1.518 ± 0.407i (11/16, 6×10⁻³; −1.517) | −2.189 ± 1.643i (8/16, 5×10⁻²; −2.209) | −1.145 ± 0.442i (14/16, 5×10⁻³; −1.147) | −1.951 ± 0.989i (9/16, 1×10⁻²; −1.950) |
| 5 | −1.250 ± 1.166i (6/6, 5×10⁻³; −1.250) | −1.819 ± 1.171i (5/6, 9×10⁻⁴; −1.819) | −1.042 ± 0.236i (6/6, 2×10⁻³; −1.042) | −1.692 ± 1.844i (6/6, 3×10⁻³; −1.693) |
| 4 | none (no tensor type) | none | −0.683 ± 1.668i (5/6, 4×10⁻²; −0.675) | none (best −0.81 ± 0.63i, 2/6) |
The real family sits near −l (tensor) and below 1 − l (vector): tensor l = 2 −2.0006, −1.9984, −2.0069, −2.0300 at D =
10, 8, 6, 5, l = 3 −2.995, −2.993, −3.027, −3.061; vector l = 2 −1.976, −1.989, −1.956, −1.967. The pair is another mode
than the real −l. The vector l = 2 rate is real down to D = 45.05 in the series route (`mode_wave_grid.csv` of the
branch) and a pair at D ≤ 10. Family A at D = 5 gives the same pairs (−1.2375 in 5/16, −1.0440 in 8/16); B too (−1.2503,
−1.0418).

## 4. Pollution, D = 5, D = 4 and the exact mode
Largest Re λ of any physical eigenvalue of any grid, M = 12 (A): D = 10, 8, 6: −1.376 or below (tensor), −1.110
(vector). D = 5, A, β up to 0.4: tensor +0.648, +0.506 (l = 2, 3), vector +0.678, +0.533, each in 4 or 5 grids of 16, at
β ≥ 0.3, off-grid residual 1.2×10⁻⁴ to 3×10⁻³ (median 4×10⁻⁴) against 10⁻⁶ for those below −1; none persists at the next
Nx (`follow_D5.log`), and none occurs in B (largest −0.97) or C (−1.22, −1.81, −1.04, −1.65; M = 32 the same to 0.04). D
= 4 (C): vector l = 2 +0.485 (M 24), +0.572 (M 32); l = 3 +0.869, +0.898; 8 and 8 distinct eigenvalues with Re > 0, in 5
of 10 grids (all β = 0.1) for l = 2 and 8 of 10 for l = 3, all off-grid residuals 4×10⁻⁴ to 3×10⁻³, against ≤ 3×10⁻⁵ for
the reproduced pair; `follow_D4.log` (β 0.1, Nx 28 to 38): each Nx has two or three with Re 0.05 to 0.62, never at the
same place twice, while the pair stays at −0.61 to −0.71 ± 1.7i. They are not reproduced, so I do not call them modes;
the grid does not exclude them. **Exact mode.** For l = n (D = 4, l = 2; D = 5, l = 3; D = 6, l = 4) the vector pencil
annihilates Ω = rⁿ⁺ˡ at λ = −l on any background with x c_x = (n − 1) c (a² − 1), since x c_x (n + l) − c(a² − 1)(l −
1)(l + n) = c(a² − 1)(l + n)(n − l). The grid finds −2.0000000 and −3.0000000 (5/6 and 4/6 grids, IQR 3×10⁻⁷, 9×10⁻⁶).
It decays; I did not decide whether it is physical.

## 5. Not done, and the older notes
(a) D = 10 to 30 (states 30.07, 40.02 not run). (b) l ≥ 4, solution 2. (c) A count of unstable modes. (d) Taylor rows.
(e) D = 6 to 10 at M ≥ 24, Nx ≥ 28 (A: M = 12, Nx ≤ 24; M = 16 agrees to 10⁻²). The older notes are not contradicted.

## 6. Commands (from `solver/inner_conv`; `S` = the states folder; float64; a 16-grid case takes 4 to 5 minutes)
    mode_wave_grid2.py flat | opcheck S/up_D10.0000.npz --type=tensor --l=2 --Nx=12 --M=12 --beta=0.2 | static S/d4hm_D4.0000_M96.npz --beta=0.2
    mode_wave_grid2.py zero S/d4hm_D4.0000_M96.npz --Nx=32 --M=24 --beta=0.05 | bgcheck S/up_D10.0000.npz --Nx=24 --beta=0.3
    mode_wave_grid2.py cluster vector 2 S/lift1231_D6.0000_M96.npz --M=12 --csv=CL --dump=EIG   (C: --M=24 --Nxs=28,32,36 --betas=0.05,0.1)
    mode_wave_grid2.py merge --grid=ROWS --cluster=CL12,CL16 --cluster_b=CLB --cluster_c=CLC --csv=data/mode_wave_grid2.csv; md data/mode_wave_grid2.csv
