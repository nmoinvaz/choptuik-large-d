# Independent review of the group bound for cut tails (#361)

Reviewed: [lemmaZ_cut_group.md](lemmaZ_cut_group.md) and `route3_cut_group.py` (opened after Part 1). Code of this
review: `solver/proof/lemmaz_group_second.py`, python-flint balls, no import from route3_*; `--gate` reads two shared
tables of `route3_super.py` (`crude351.pkl`: Crude's levels, m ≤ 351; `t99_2910.pkl`: X₉₉(0)). Part 1, my own proof
sketch, was committed before I opened the two files (`derivation.md`, report folder). It takes the same route and stops
at Lemma E's inequality.

## Verdict

**The theorem holds for every odd ν ≥ 203 and its proof is correct as written, given G. No step fails; five statements
are wrong or incomplete and none changes a conclusion** (section 3). Every constant checks.
- Group/bound in balls, all L < L0(ν), never above 1 for L ≥ 1: every pair at ν = 203, 303, 553 (1, 676, 7832 pairs),
  285 triples and quadruples at ν = 553, the 309 pairs with sum 1436 at ν = 1437, a family out to ν = 3001.
- Where the claim is tight, in the cut part: ν = 203, orders (101, 101), L = 243: ln(cut part / room) = −227 (room =
  bound − uncut part). It falls with ν: −280 (303), −329 (553), −367 (1437), −380 (3001). All tails cut: −305 at ν =
  203, −714 at 1437.
- **The proof's own margin is thin at S = all tails, k = 2, T = 1: 45.4 nats (ν = 203, 553, 1437), the gate twice (2 ×
  22.2). That thinness is the proof's: the true all-cut part is hundreds of nats below the bound.** The group claim
  survives any gate up to 10^56.6 (ν = 203) … 10^161 (`--crit`). The gate matters only to (F).
- G: the closed argument "f rises" proves G for every odd m ≥ 353 from f(353) = 10^51.97 (Part 4, section 4).

## 1. Numerics (Part 2), ν = 203 to 3001; ln of an upper bound, so ratio = e^value; 200-bit balls, L = 0 is an equality

| class | configs | max ratio, L ≥ 1 (where) | max ratio, L ≥ L0(m_min) | max ln(cut / room) | max ln(all cut / bound) |
|---|---|---|---|---|---|
| (a) pairs ν = 203 | 1 | 0.4951 (101,101; L = 1) | 1.3×10⁻⁵⁶ | −227.4 (L = 243) | −304.9 (L = 366) |
| (a) pairs ν = 303 | 676 | 0.5512 (101,201; L = 1) | 4.5×10⁻⁴⁸ | −280.2 (L = 410) | −400.0 |
| (a) pairs ν = 553 | 7832 | 0.6985 (101,451; L = 1) | 3.0×10⁻²⁹ | −329.2 (L = 847) | −527.4 |
| (b) triples, quadruples ν = 303, 553 | 1, 285 | 0.3333, 0.4696 (L = 1) | 4.9×10⁻⁸⁸, 8.4×10⁻⁶¹ | −379.8, −542.0 | not computed |
| (c) pairs sum 1436, ν = 1437, windows ±60 | 309 | windows only (L ≥ 123) | 5.6×10⁻¹² | −366.8 (L = 2432) | −713.6 (L = 2600) |
| scan ν = 3001 (family) | 306 | 0.9343 (101,2899; L = 1) | 4.0×10⁻⁶ | −379.5 | −851.9 |

The largest ratio at L ≥ 1 is L = 1, the uncut identity Σm²/ν² (→ 1 as ν → ∞, never above); at L ≥ 183 it is s^L. The
cut part never binds: tightest at the smallest ν, one tail cut just above L0. The proof's answer (all cut, Σ = ν − 1) is
tight in (F) only. (L2), subset by subset in balls (7 order sets, ν = 203 to 403): max ln(r_S/D_S) = 0, equal at L = Λ_S
for one cut tail (gate taken with equality); the room 1 − ρ^L of step 5 absorbs it.

Controls (`--mutate=`, exit codes measured). **gate1e9: exit 0 on the group** (predicted: the claim survives), **exit 1
on (F)** (−42 nats at k = 2): it fires in the proof only. Exit 1: gate1e120, twice (cut = 2 × slot of order ν),
lemE_rest ((1−y)² dropped), lemE_T (T × 1.2), l2_dec (D_S / 1.01), gate_need970, gate_K10, consts_stirling, consts_063.
Exit 0, as predicted: nogamma (e^γ dropped from slots and bound, kept in the tails; e^{γl} ≤ e^{0.95}).

## 2. The proof, step by step (Part 3)

| step | check | verdict |
|---|---|---|
| L1 | ratio (l+1)r_l/(κ₀ν²) ≤ (l+1)²/(κ₀ν²), r_l ≤ l+1 for l ≥ 7 (balls to 4000; cubic 43.5 at k = 7, convex); G gives ε⁰ | holds (their l ≥ 8 is not sharp) |
| subsets, (i), (ii) | Π(s_i + c_i) exact; ρ ≤ 1 − δ by brute force n = 2..4, ν ≤ 1001 (≤ −1.8×10⁻³); term of (Σy²)^Λ; Πv! ≤ u!, Vandermonde | holds |
| L2 | rederived: L!/R! · (l+k−1)!/((Λ+k−1)!Λ!) = binom(L,l)(l!/Λ!)²Φ_k; numerically above | holds, tight |
| Stirling 0.001, max over λ | ∂E/∂λ = 2 ln(y/λ). Own lgamma, 3×10⁵ random sets: ln summand − (qE + ln(q/Λ) + 0.001) ≤ −0.0027; with T(y): ≤ −0.91 | holds |
| Lemma E, X* ≤ ξ | V re-derived; V falls on [y, ξy(2−y)]; ln(2−y) ≥ (1−y)(1+y)/2 | holds |
| Lemma E, y < 0.5008 | E_x = ln[x(ξ−x)/(1−y)²] < 0; then needs V(x₁) ≤ T | holds; V(x₁) ≤ T is not written for y < 10⁻⁸ (3.1). I did not box (10⁻⁸, 0.5): a scan, 13 values of y, 2×10⁵ x each, all negative |
| Lemma E, y > 0.999 | peak ξy²/(y²+(1−y)²) ≤ x₁ ⇔ 2(1−y)³ ≥ 0 | holds |
| Lemma E, B&B | own boxes on y ∈ [0.5, 0.9991], x = ξ(y + s(1−y)), X by concavity: 3875 boxes, every max(E) − T ≤ −6.6×10⁻⁸ | holds; margin −0.078 (y = 0.5), −4.5×10⁻⁴ (0.9991) at x = ξy |
| terms, weights | ≤ cT + 1 terms (Λ ≥ cm_S, L < cν); Σ_S 1/(n binom(n,k)) = 1; Φ increasing, r_S = 0 for L < Λ_S | holds |
| 1.01/y | q/Λ ≤ 1/(ξy) = 1.0017/y; (cν+k)/Λ ≤ 1.0055/y (k ≤ ν/101) | holds |
| 0.63, 183, 0.98, 179k, 0.6ν, 0.45T | Φ(Λ)/(0.63 min(1,183y)) ≥ 1.373, 202c(1−101/203) = 183.71; 0.9836; 179.15k; 0.6148ν; c/4 = 0.4525 | holds |
| 2.7k + 1.9, 0.02T | cost − bound ≤ −4.5 on a grid (k ≤ 50, ν ≤ 10¹²); my sum of their bounds is 2.703k − 0.54 | holds, constant not exact |
| (F) | all (k, m_S) at ν ≤ 737, lattices to 10³⁰⁰ + 1: least margin 43.7 (T = 0, not realizable), 45.40 (ν = 203, k = 2, m_S = 202), 45.42 (1437) | holds, 45.4 as stated |

## 3. Wrong or incomplete as written (none changes a conclusion)

All five are corrected in the note since. The first is closed there by hand: for y < 10⁻⁸ only V(x₁) ≤ T(y) was missing,
and V(x₁) − T(y) has a closed form below −18y.

1. Lemma E is stated for 0 < y < 1 but its ranges stop at 10⁻⁸ below. y < 10⁻⁸ occurs (ν > 10¹⁰ is in the statement). It
   holds: max over x of E − T = −0.19283 y, mpmath at 900 digits, y = 10⁻⁸, 10⁻²⁰, 10⁻¹⁰⁰, 10⁻³⁰⁰.
2. y = 1 (S = all tails, Σm_i = ν, e.g. ν = 303, orders 101³) is outside 0 < y < 1: R = 0, E = 0 = T(1), no saving; (F)
   covers it.
3. "0.43T − ln(1.81T+1) ≥ −0.67" is false globally (minimum −0.6749 at T = 1.77); it is used for T ≥ 101, where it is
   38.2.
4. 22.22 is 9.65 ln 10 = 22.21995 rounded up (5×10⁻⁵k); the (k+2) ln(1/y) count is one too many.
5. "2.7k + 1.9": summing the proof's own bounds (ln n ≤ n − 1) gives 2.703k − 0.54, above 2.7k + 1.9 for k > 800. The
   true cost there is far lower (ln n ≈ ln k) and (F) covers every k; the saving is 22.2k.

## 4. What G rests on (Part 4)

Yes: G holds for every odd m ≥ 353 from one ball value and a closed step; no check up to 6001 is needed. Let Ū_m =
x_hK^m/m² (K = 4.2, x_h = 0.27018, Lemma U); any smaller U_m gives a smaller left side, since U_mt_{L0} is linear in
U_m. Let f(m) = T_m(L0(m))/(t_{L0(m)}Ū_m), a = L0(ν), b = L0(ν+2) ∈ {a+3, a+4}.
1. f(ν+2)/f(ν) = [T_{ν+2}(b)/T_ν(a)]·(t_a/t_b)·(Ū_ν/Ū_{ν+2}), with T_{ν+2}(b)/T_ν(a) = q
   κ₀^{b−a}(ν+2)^{2b}ν^{−2a}(ν/(ν+2))²·a!/b!, t_b/t_a = Π_{k=a}^{b−1}r_k and Ū_ν/Ū_{ν+2} = (ν+2)²/(ν²K²). The factors
   (99/m)² of T and m⁻² of Ū cancel.
2. So f(ν+2)/f(ν) = (q/K²)((ν+2)/ν)^{2a} Π_{k=a}^{b−1} κ₀(ν+2)²/(r_k(k+1)) ≥ (q/K²)((ν+2)/ν)^{2a} Π κ₀(ν+2)²/(k+1)² (r_k
   ≤ k+1).
3. k + 1 ≤ b ≤ c(ν+2) + 1, so each factor ≥ κ₀/(c + 1/(ν+2))² ≥ 1.0002 for ν + 2 ≥ 334, because c + 1/(ν+2) ≤ √κ₀ =
   1.81300.
4. ((ν+2)/ν)^{2a} ≥ (1 + 2/ν)^{2cν} ≥ e^{4c(1−1/ν)} ≥ 1360, and q/K² · 1360 = 2.70. The bound rises with ν (my balls:
   2.7117, 2.7408, 2.7888 at ν = 353, 551, 6001). So f(ν+2) ≥ 2.7 f(ν) for odd ν ≥ 353, f(m) ≥ f(353) = 10^51.97 >
   10^9.65. Exact differences (own code): log₁₀f(ν+2) − log₁₀f(ν) ≥ 0.446 on [6001, 8001). Assumed: Lemma U (conditional
   on the model), Crude's table for 101 ≤ m ≤ 351 (min 10^9.65026 at m = 101, my balls from the shared pickle agree with
   the author's), X₉₉(0) = 1.96806×10⁻¹⁰⁰ from the shared table. Note f(351) = 10^103.1 > f(353) = 10^51.97: the switch
   from Crude to Lemma U drops f by 51 decades, harmless. 10.19.3 states the rise from 551; it holds from 353.

## Not checked, shared, reproduce

- **Not checked; shared with the first script:** ω, κ₀, c, ũ, q = 0.035, x₉₉, Crude's pickle; the model of 10.10.4,
  Lemma U, Crude's levels and the tables (read), r_k = |a¹_k| with a^ν_l = (l+α)(l+β)/(l+1), α = ½ + iνω/2, β = 1 +
  iνω/2 (shared), ν > 3001 beyond (F) and Lemma E.
- Run from `solver/proof`, exit 0, about 4 minutes on 4 processes:
  `nice -n 10 python3 lemmaz_group_second.py --pairs=203,303,553 --multi=303,553 --far=1437 --procs=4`, then
  `--scan=203,303,553,1437,3001 --lemmaE --F --consts --l2 --crit`, `--gate=6001 crude351.pkl t99_2910.pkl`.
