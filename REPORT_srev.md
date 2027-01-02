# srev: a second program for the sweep of S in the existence proof of solution 2 at D = 4 (#1326)

Started 2027-01-01 21:07 UTC, finished 2027-01-02 01:15 UTC (cap 8 h). Machine dh370-fedora. Branch `wip/i1326-srev`
from origin/main at 9d7c33639. Raw folder `I1326-srev-dh370` (raw2, 4a18caf1). Note:
`notes/SECOND_EXISTENCE_S_review.md`. Group maps: the first set (r1, 4 nodes), checksum over the 560 files
`eb0e8da61e58a5c0` on both machines.

## 1. Verdict

1. **The sweep agrees at three groups.** c = 253 (largest S_c), 13 (smallest) and 145 (window end). At the pilot size
   (nc 150, k₁ 100) my ball values (400 bits, radius below 10⁻⁵⁵ S) are 142005.6445 (13), 345054.7438 (145) and
   511921.1637 (253); their float64 sums differ by −1.0×10⁻⁹, +1.2×10⁻⁹ and +1.7×10⁻⁸ relative. At full size my float64
   sums differ from theirs by +1.2×10⁻⁹, −7.1×10⁻¹⁰ and −1.7×10⁻⁸. Double-double at full size: c = 13 for all b, c = 145
   and 253 at five b only.
2. **The large margin** (1.4 S at c = 253, full size) is the cancellation in the sweep (Q_c / S_c = 2.75×10⁹) times a
   worst-case bound constant (1.3×10⁶ = G n × 15 at the pilot size) times u. The size of the matrices enters once
   (×3.65 from n = 302 to 1102). Their float64 error is 5×10⁻² of u Q_c, so the margin is 5×10⁴ to 2.3×10⁷ times the
   actual error. About 64 bits make the margin 10⁻³ S. Double-double makes it 2×10⁻²⁰ to 1.6×10⁻¹⁶ S.
3. **Planted errors:** one norm weight wrong and one group left out each exit 1 (worst per-(c, b) change 2.8×10⁻¹ and
   3.7×10⁻²).
4. **The proved double-double bound held** on one product of c = 253, error at 0.50 of the bound (two controls exit 1).
5. **Found by reading, not faults of the sums:** the code's norm is sup on E_η_a → ℓ¹_η\*, which the proof steps do not
   state; the T row, the ψ column, Λ^hi and 1/(1 − ε^hi) of the proof's bound are not in `cmd_close`.
6. Confirmed by a second program: L at four groups (lrev) and the sweep of S at three groups (this task). Not confirmed:
   ε, K₂ with c_D, c_conv, b and X₂, δ, the 1/χ profile, the error of the stored maps against the exact flow.

## 2. Commits

| repository | hash | title |
|---|---|---|
| code, `wip/i1326-srev` | a03cda8fe | solver/rt: add s_review, a second program for the table of S |
| | e9f4dab08 | solver/rt: s_review mparts splits the first-order margin by term |
| | 40416cdfc | solver/rt: s_review ddcheck controls, bounded cache |
| | e6358cc72 | solver/rt: s_review keeps the low part of double-double sums |
| | d81af7264 | solver/rt: s_review run takes their inverse with --afile |
| | 0df884a79 | notes: add SECOND_EXISTENCE_S_review, a second program for S (draft) |
| raw2 | 4a18caf1 | I1326-srev-dh370: a second program for the sweep of S, logs and outputs |

## 3. Not done

- A ball run at full size (memory about 18 GB against 8 GB).
- Double-double at c = 145 and 253 for every b (five b of 280).
- The T row, Λ^hi and ε^hi added to S (forecast 10 not run).
- The final set (r5) and the other 277 values of c.
- `l_review.py round` on the new DDArray (waits for the multidouble release).
