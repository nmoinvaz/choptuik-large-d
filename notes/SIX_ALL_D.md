# Solution 6 at every D from 46 up: one polynomial in 1/(D - 2) (#1326)

Numerical evidence.

**Period.** `python3 solver/inner_conv/six_poly.py D...` prints Δ of solution 6 for any D from 46 to `inf`. It is the
polynomial in x = 1/(D - 2) through 20 solves of the center series, at D_j = 2 + 88/(1 + cos(πj/19)). The rows are in
`solver/inner_conv/data/nodes_six.csv`, with M 49 and J 210 from D 54 up and M 57 and J 250 below. The largest change of
Δ at a node's last step in M or J is 3.1×10⁻¹⁰, at D 54.5 (M 41 to 49).

**Checks.** `python3 solver/inner_conv/six_poly.py --check --only=held,direct` compares it with solves that are not
nodes. D 300, 100 and 50 are met to 3.7×10⁻¹⁴, and D 71.84, 62.97 and 200 to 1.1×10⁻¹⁴. These solves use
the M and J of the nodes, so they test the polynomial, not the truncation. Each node is within 3.6×10⁻¹³ of the
polynomial through the other 19. `--mutate=node` moves one node by 10⁻⁵ and exits 1.

**Grid rows.** 27 rows of `hp/data/solutions_all_D.csv` graded solved, D 62.4 to 71.8, miss the polynomial by 1.0×10⁻⁶
to 2.0×10⁻⁶. They are march rows at M 48. The direct solves at D 62.97 and 71.84 lie on the polynomial, so the march
rows are off; the cause was not looked for. `six_poly.py --regrade` lists the rows that take their miss as error
(`solver/inner_conv/data/nodes_six_regrade.csv`).

**Below D 46.** The polynomial is not used there. The rows of kind low in `nodes_six.csv` are solves of the center
series at D 42, 40, 38, 34, 31, then from 28 to 20 in steps of 2, and at every integer D from 19 down to 11. As D falls
the map parameter a goes from 0.03 to 0.075, M from 41 to 73 and J from 250 to 2930. `six_nodes.py rise` adds a row
from D 13 down; it needs the built solver and the states, which are in the folder `I1326-six-macm3` of the raw-data
repository. J sets the limit: D 13, 12 and 11 needed 1490, 2090 and 2930. D 10 was solved at J 3500 and 4100 (M 65);
the two Δ differ by 1.4×10⁻⁵, so it is not a row.

**Truncation below D 46.** The largest change of Δ with a step in M is 2.3×10⁻⁷, at D 16; D 42, 38, 28 and 24 have no
step in M of their own. The largest with a step in J is 4.1×10⁻⁸, at D 11. That step is 40 more powers from D 42 to 14,
and at least 15 % more from D 13 down. From D 34 down each row was also solved at a second a; the two Δ differ by at
most 1.6×10⁻¹⁰.

**Checks below D 46.** `python3 solver/inner_conv/six_nodes.py lowcheck solver/inner_conv/data/nodes_six.csv` leaves
each low row that has a row below it out once, and the six nearest rows give it to 8.2×10⁻⁷, at D 12.
`--mutate=point` and `--mutate=inside` move one row and exit 1.
