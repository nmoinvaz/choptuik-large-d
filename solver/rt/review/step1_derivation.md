# Step 1: the first-order xi system of the RT problem in general D (derived before reading any solver file)

Written 2026-12-24 23:55 UTC (`date -u`), before opening eqs.rs (either version), rt_shoot_eqs_check.py,
notes/RT_FORMULATION.md. Scripts: d1_check4.py, d1_general.py, d1_frob0.py, d1_frob0b.py, d1_frob1.py (all sympy or
numpy; the Omega_n below were also checked against an independent warped-product reduction, d1_general.py).

## Notation
n = D - 2 (real). Null fields D^s = s d_tau + mu (1 + s xi) d_xi, s = +-1. Unknowns (8 functions of tau, xi):
omega_1, omega_i^s (i = 2,3,4); S_i = omega_i^+ + omega_i^-, d_i = omega_i^+ - omega_i^-.
E := mu + xi (omega_1 - S_2)/2 (= e^L). Parity: omega_i^+(tau,xi) = -omega_i^-(tau,-xi), so omega_1, S_i odd in xi
and d_i even. omega_2, omega_3, omega_4 are (anti)periodic in tau (period 2 pi), omega_4 changes sign per period.

## Equations (all = 0), s = +-1
```
Om2#^s = xi (D^s + s mu) omega_2^s + 2 mu (omega_2^s - omega_3^s) - xi (omega_2^s)^2 + 2 xi omega_3^s omega_2^s - (2/n) xi (omega_4^s)^2   (constraint)
G2 = -mu [(n-1) omega_1 + S_2] - (xi/4) [(n-1)(omega_1 - S_2)^2 - 4 n omega_2^+ omega_2^-]
G3 = (n(n-1)/2) [mu omega_1 - xi omega_2^+ omega_2^- + (xi/4)(omega_1 - S_2)^2] + xi omega_4^+ omega_4^-
G4 = -(n mu/2) S_4 + (n xi/2)(omega_4^+ omega_2^- + omega_4^- omega_2^+)
Om_i^s = xi (D^s + s mu) omega_i^{-s} - G_i        (i = 2,3,4)
Xi^s   = D^s E - (omega_2^s - omega_3^s) E
Om1^s  = Om2^s + Om2#^s + 2 Xi^s
```
For n = 2 these are the paper's (11a-e). For other n they were checked against an independent reduction of the D-dimensional
field equations (warped product, symbolic n; non-integer n = 21/20 and 47/10 included): the five field equations lie in the
span of the Om_n with relative residual <= 6e-15, and three planted errors (angular term, scaling, the 2/n factor) fail.

## First-order system in xi (the V2 form: Om2#^s kept as a constraint)
G_i is the same for s = +1 and -1, so Om_i^+ + Om_i^- and Om_i^+ - Om_i^- give, for i = 2,3,4:
```
d_tau S_i + mu d_xi (xi S_i) - mu d_xi d_i = 0                      (b_i)    [closedness; no source]
mu (d_xi S_i - xi d_xi d_i) = d_tau d_i + mu d_i + 2 G_i / xi                (a_i)
=>  d_xi S_i = (a - xi b)/(1 - xi^2),   d_xi d_i = (xi a - b)/(1 - xi^2)
    a = (d_tau d_i + mu d_i)/mu + 2 G_i/(mu xi),   b = -(d_tau S_i + mu S_i)/mu
E:  2 mu d_xi E = (S_2 - S_3) E,        d_tau E + mu xi d_xi E = (d_2 - d_3) E / 2   (tau-relation)
omega_1 = 2 (E - mu)/xi + S_2.
```
G_i/xi is regular at xi = 0 (G_i odd). The tau derivatives are spectral (M harmonics).
So 7 functions (E or omega_1, S_2,3,4, d_2,3,4), 7 first-order equations in xi, one tau-relation for E, and two
constraints Om2#^+, Om2#^- that the system must propagate.

## Regularity at xi = 0 (sympy Frobenius, d1_frob0.py)
Parity gives omega_1(0) = S_i(0) = 0. Order xi^0 of Om2#: d_2(0) = d_3(0) =: g(tau). Free: g(tau), d_4(0) =: h(tau), and mu.
Order xi^1 (n symbolic):
  omega_1' (0)= (-n^2 g^2 - n g^2 + 2 h^2)/(4 mu n (n+1))
  S_3'(0) = (mu (n+1) g + (n+1) g_tau - h^2)/(mu (n+1))
  S_4'(0) = (mu h - n h g/2 + h_tau)/(mu (n+1))
  S_2'(0) = (2 mu n^2 g + 2 mu n g - n^2 g^2 + 2 n^2 g_tau - 2 n h^2 - n g^2 + 2 n g_tau + 2 h^2)/(6 mu n (n+1))
Om2# at order xi^1 and the E tau-relation at orders xi^1, xi^2 vanish identically after these substitutions: the regular series
satisfies the constraint without being asked. (d1_frob0b.py repeats this to order xi^5 and prints every leftover relation.)
g = 2 omega_3^+(tau,0) = 2 (d_tau zeta(tau,0) - mu); h = 2 d_tau phi(tau,0).

## Regularity at xi = 1 (eps = 1 - xi; d1_frob1.py prints orders 0 and 1 of all equations)
At xi = 1, 1 - xi^2 vanishes; both d_xi S_i and d_xi d_i are regular iff a - b = 0 there, i.e. for i = 2,3,4
  (d_tau + mu) omega_i^+(tau,1) = -G_i(tau,1)           (three nonlinear tau-ODEs, periodic solutions only)
Higher orders eps^k: (d_tau + k mu) omega_k = ..., solvable on periodic functions; the non-analytic modes (1-xi)^(-1 - i k/mu)
are the ones excluded. omega_i^-(tau,1) (i = 2,3,4) are free: three functions. E(tau,1): d_tau E = -(omega_2^- - omega_3^-) E
(tau-relation at xi = 1), so E(tau,1) = E0 exp(-int (omega_2^- - omega_3^-)), periodic iff the mean of omega_2^- - omega_3^- is 0.
The constraint at xi = 1, Om2#^-, has no omega^+ in it at order eps^0:
  mu m_2 - 2 mu m_3 - m_2^2 + 2 m_2 m_3 - d_tau m_2 - (2/n) m_4^2 = 0   (m_i = omega_i^-(tau,1))
so it ties the three free functions at xi = 1 to two.

## Count of free data and rows (mine)
| item | functions of tau |
|---|---|
| free at xi = 0 | g, h (2), plus mu |
| free at xi = 1 | m_2, m_3, m_4 (3), minus Om2#^- = 0 (1) = 2; plus constants of the periodic tau-ODEs and E0 |
| state at a node | S_2,3,4, d_2,3,4, E (7) |
| relations at a node | E tau-relation (1); Om2#^+ and Om2#^- (2); propagated, so not independent rows |
| independent matching rows | 7 - 3 = 4 |
| unknown | 2 + 2 = 4, plus mu and the tau-shift phase (gauge) |
So the matching is square (4 functions for 4 rows) only if Om2#^+-, the E tau-relation are met by the ends; the solver, which
does not impose the constraint (step 2 tests that), has 7 (or 6) matching functions for 4 + 0 unknown functions plus whatever
it frees; whether it is over-determined, or its ends carry more freedom than mine, is read from main.rs and rt_shoot.py next.
Not proved here: that the constraints propagate along the xi flow (Bianchi-type identity). Step 2 measures it.
