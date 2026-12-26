# Solutions 10 and 11 at every D from 56 up: a polynomial in 1/(D - 2) each (#1326)

Numerical evidence.

**Period.** Δ of each solution for D from 56 to `inf` is the polynomial in x = 1/(D - 2) through 12 solves of the
center series, at D_j = 2 + 108/(1 + cos(πj/11)). `period()` of `hp/delta_nodes.py` evaluates it. The rows are in
`solver/inner_conv/data/nodes_ten.csv` and `nodes_eleven.csv`, written by `solver/inner_conv/ladder_ten.py`, whose
docstring gives the commands. Solution 10 uses M 57, with J 250 from D 67 up and J 300 below. Solution 11 uses M 57 and
J 250 from D 78 up, and M 65 and J 350 below. Raw states are in `I1326-s10-win2/` of the raw-data repository.

**Checks.** `python3 solver/inner_conv/ladder_ten.py check solver/inner_conv/data/nodes_ten.csv` meets the held-out
solves at D 60, 74, 100 and 300 to 3.7×10⁻¹⁰, and `nodes_eleven.csv` to 5.7×10⁻⁹. Leaving one node out misses it by
up to 3.2×10⁻⁸ (10) and 6.3×10⁻⁸ (11); at these nodes every inner node gives one number, so that is one test, not
eleven. `--mutate=node` and `--mutate=swap` exit 1, as does `--mutate=walk` with `--walk`.

**Truncation at D 56.** For 10, M 57 to 65 moves Δ by -8.5×10⁻¹⁰ and J 350 to 400 by 10⁻¹⁸. For 11, M 65 to 73 moves it
by 2.2×10⁻⁹. The `M_step` and `J_step` columns are the changes on the way to a row's M and J, not the next ones.

**The walk is coarse at low D.** It runs at M 25. For 11 it is 6×10⁻³ off at D 56, more than the test that keeps a node
on its solution allows (1.8×10⁻³). Its states there were solved again at M 41; every node is then within 1.2×10⁻⁴.

**Known states.** Solution 10's nodes at D 67.2623 and 78.3027 give Δ = 1.714629589 and 1.610103149, the values of two
states found while solution 9 was solved.
