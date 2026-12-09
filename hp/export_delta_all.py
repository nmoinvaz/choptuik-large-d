#!/usr/bin/env python3
"""Every computed value of Delta in one table, hp/data/delta_all.csv, one row per D from the low-D runs to the large-D
chain's frontier, with the kind of computation, an error estimate and what that estimate is.

    cd hp && python3 export_delta_all.py RAWDIR [--verify] [--mutate=dd|qd|pinned|pinned_qd|gap|neighbours|cross
                                                   |chain_fit|chain|held|frontier|projector|t85|fits|fits_table|half
                                                   |qd_neighbours|dm_neighbours|one_sided|direct|series|weak_pivot
                                                   |M|tau_gamma|cut_qd|cut_pinned|cut_back|kf21|onestep|unconverged
                                                   |columns|missing|companion|rank|ladder_fit|ladder_D|replaced_file]
    cd hp && python3 export_delta_all.py RAWDIR --interp_check [--mutate=interp]
    cd hp && python3 export_delta_all.py RAWDIR --lam_screen [--mutate=lam|lam_pred]

RAWDIR is a clone of the raw-data repository (git clone https://github.com/nmoinvaz/choptuik-large-d-raw). --verify
re-reads every row of the written CSV from the source and state its row names, rebuilds the err and err_kind of the qd
rows (from data/delta_qd.csv), the low-D dd rows (from data/delta_dd_lowD.csv), the pinned and the chain rows, and
data/delta_fits.csv, and exits 1 on any difference; --mutate changes one row of that kind by one unit in
its second part before the verification (the control, which must fail; it exits 2 when the table has no row of that
kind); --mutate=pinned_qd drops the last two parts of the first quad-double pinned row, --mutate=gap the err of the
first "dd-qd gap" row, --mutate=neighbours the err of the first "pins neighbours" row, and --mutate=cross puts T73's pin
5 back at the first shared waypoint of T75's pin 7 and T73's pin 5, without an err (the pinned rules' controls);
--mutate=qd_neighbours, dm_neighbours and one_sided drop the err of the first "starts neighbours", "dM neighbours"
and "dM neighbours one-sided" row (the controls of the qd and low-D rules, #764);
--mutate=half drops the err of the first chain_fit row whose fits are all interpolated below D 191.5 (the half steps'
control); --mutate=series moves the first series row by one unit (as for a kind); --mutate=weak_pivot halves the err of
every "weak pivot" row (K halved, #806), which the coverage check must catch, first at D 255.05;
--verify also rebuilds data/gamma_tau_lowD.csv from the raw records (export_lowD.verify_tau, #1094), and
--mutate=tau_gamma shifts the gamma of its best row by 1e-9 (the control, which must fail);
--mutate=cut_qd and cut_pinned give the first qd or pinned row with the freezing cut in its err the err and err_kind it had
before the cut (#1176), cut_back the cut in its err to the first qd row of data/delta_kf21.csv (no qd row carries it now),
kf21 its stored kfreeze 13 value and err, and onestep the first "one-step + cut" row the label "kernel + cut" (kf21_rows.py);
--mutate=M raises the M of the first row that has one; --mutate=held labels the last chain_fit row chain, and
--mutate=frontier moves the first chain row below the chain_fit
frontier (or, when chain_fit replaces every chain row, puts the chain's last row back), --mutate=projector drops the
first projector err (data/projector_shift.csv's), and --mutate=t85 gives the first
chain_fit row a T85-mac source (the controls of the chains' checks); --mutate=fits gives the first chain_fit row whose
err is interpolated the other fit's direct difference instead, the value an export that compares only at equal D
writes, and --mutate=fits_table drops that row's interpolated entry from data/delta_fits.csv.
--interp_check is the interpolation's control: at D 173, 174 and 186 to 191, where every chain has a state (those
beside the half steps 173.5 and 190.5 among them), each comparison fit's Delta interpolated from its other states (as
below) must equal its state's to 1e-14. It exits 1 otherwise;
--mutate=interp interpolates in D instead of 1/(D - 2), whose truncation error the check must catch.
--lam_screen is the gauge rate's smoothness screen (#622, #637): lam_g of each chain_fit backbone state (hp/lam_gauge.py,
from its parts) against the polynomial of degree SCREEN_DEG in 1/(D - 2) through the SCREEN_N nearest other backbone states (a cubic
through six leaves its own truncation, up to 1.4e-10 near D 77, above SCREEN_TOL); it exits 1 when one
departs by more than SCREEN_TOL. Past PRED_FROM (250.46) the polynomial cannot follow the weak pivot's term, which lam_g
carries (#807, notes/LARGE_D_WALL.md "The gauge rate carries the same term"), so a state whose run stored its
prediction (pred_pin3_D<D>.npz, the series of the state before it at this D) is screened against that instead:
|lam_g(state) - lam_g(prediction)| <= PRED_TOL (1e-20; #603's states are within 5.1e-31). Every other chain_fit-held
state below PRED_FROM is set against the backbone's polynomial at its D too, and
those above SCREEN_TOL are listed (information: they are not rows of the table). --mutate=lam adds 1e-10 to the lam_g of
the backbone state nearest D 240, and --mutate=lam_pred to that of the state nearest D 255 (the prediction check's
control), and the screen must fail.

--verify also checks the series rows against data/delta_series.csv and that file's fingerprint against the table's rows
it was fitted on (series_input), and the weak pivot's coverage: past WP_FROM every chain_fit row with a series value
there lies within its err of it, and every row in WP_CHECK (253.64-259.72, #805's out-of-sample range) has one.

Columns: D; Delta, one decimal: the exact sum of the four parts at the end of the row, to as many digits as resolve
half an ulp of the last nonzero part (about 34 for a double-double value, about 66 for a quad-double one), so it
determines that sum; --verify checks it and --mutate=Delta is its control; M, the number of harmonics in theta of the solve (the state's meta M; for a dd row the M of its run
name, lowD-M384; empty where the source does not state it, as for the other dd runs and the series fits; --verify checks
it against the source and --mutate=M is its control); kind; seconds, the wall-clock time of the solve that produced
the value, from its source record (row_seconds: one solve from its predecessor in D, not the continuation that led
there; for a ladder record's direct row, the finished steps' seconds over its stage logs, data/ladder_seconds.csv
(ladder_seconds.py); empty for the cloud dd runs, whose records are lost, for #1088's other direct rows, whose records
state clock times only, and for series rows; --verify checks it and --mutate=seconds is its control); err and err_kind; the source record; published_ref,
published_Delta and published_diff, the most precise value of data/published_delta.csv at this D (6 decimals), as
printed, and this row's Delta minus it (empty where none is listed); the state file (relative to RAWDIR, empty where
none was stored); Delta_q0-Delta_q3, Delta in up to four f64 parts, Delta = q0 + q1 + q2 + q3 (q2 and q3 empty where
the value is double-double), for exact use. The terms err is formed from (#1178 section 6, hp/err_classes.py) are in the companion table
data/delta_err_terms.csv, one row per row of this table in its order, keyed by D (GitHub does not render a CSV over 512 KB, and
check_numbers.py keeps this one under it): D, err_bound, err_estimator, err_xcheck, err_rule, err_class and err_terms; err_terms is "name:class:value;..." with one entry per term, each named as a line of
data/err_kinds.csv and carrying that line's class, and a last entry "missing:name|name" for the terms of this kind of row that
could not be formed (a continuation row without its dDelta_est, a chain_fit row that fewer comparison fits reach, a ladder
record's absent checks); err_rule combines the terms into err ("max", "sum", or "max+cut": the largest term plus the freezing
cut); err_bound, err_estimator and err_xcheck are the terms of each class combined by err_rule, empty where there is none;
err_class is the class of err (the largest term's under "max", the weakest term's under a sum); --verify rebuilds them from
the sources, and --mutate=columns (a term ten times as large), --mutate=missing (the missing entry dropped) and
--mutate=companion (the companion's first row dropped) are its controls. The kinds, in order of precedence where two share a D:
  qd      the full system converged in quad-double (data/delta_qd.csv, export_qd.py). err: where export_qd.py gives
          one, its largest term: the two starts' spread ("starts"), #940's plan change ("plan") or the gap between the
          Nov 5 kernel's solution and today's ("kernel"), each an estimate, not a bound. Otherwise the spread between two
          starts with their own Taylor plans (err_kind "starts"), not a bound. At 71.0 and 72.8 the second start
          stalled (raw qd2start-mac/second.jsonl, |F| 2e-19 and 8e-18), so the row has one start, and err is the larger
          spread of the nearest rows below and above with two starts (err_kind "starts neighbours", #764), an
          estimate, not a bound. A row with one start and no such row on one side keeps no err.
  dd      the full system in double-double (data/delta_dd.csv, export_dd.py). err and err_kind are that file's: "dM",
          the change from the next lower tau resolution M; "dM neighbours" or "dM neighbours one-sided" at the low-D
          rows solved at one M only (3.72-3.8 at M 80; 4.25-8.2 had M 48 alone until #766's and #775's M 64 relayouts),
          that M's departure from the best value at the nearest D below and above that have a larger M (export_lowD.py,
          #764); or "check", the size of the resolution and harmonic-freezing checks near this D, or "unconverged" (err_rules.py)
          for a row whose own dDelta_est is larger: that size plus |dDelta_est|. Each is an estimate, not a bound.
  pinned  a pinned double-double run (T73 then T75: pin 7 and pin 5; T85-mac: last node 0.8 and 0.85) above the dd
          points' last D: Delta_full1, the pinned Delta plus one linearised full-system correction, as the README
          graph draws them (solver/plot_delta.py). T75 continues T73's pins (each T75 pin starts 0.005 past the same
          pin's last T73 state), so each pin is the two runs joined. Where both pins (layouts) reached a D (a shared
          waypoint, also where T75's pin 7 meets T73's pin 5 at 70.65 to 70.95), the row is pin 7's (0.8's) and err is
          the difference (err_kind "pins", "layouts"), a spread between two systems, not a bound. T85-mac's rows
          inside chain_fit's span are left out, since its layouts differ by 2.3e-7 to 8.3e-7 and chain_fit replaces
          them (notes/QUAD_DOUBLE.md 13.25). Three rules set the other rows (#756, #759):
          (a) where T84-mac's quad-double Delta_full1 exists (PINNED_QD, notes/QUAD_DOUBLE.md 12.4: the pinned
          solution converged in quad-double plus the full-system Newton step's Delta component, four parts each), it
          replaces the double-double rows at that D. The row is the pin with the most free harmonics (pin 7, or 3 at
          the frontier D 73.265722), its eight parts summed exactly and written as four, and err the difference of
          the two pins' exact sums (err_kind "pins qd"), a spread between two systems, not a bound, or the
          quad-double rows' kernel gap where that is larger (err_kind "kernel", #940).
          (b) a double-double row that only one pin reached takes the larger of the dd-qd gaps at the nearest D below
          and above it with a quad-double value, that of (a) or the full system's of data/delta_qd.csv (68.5 to
          73.265722). A gap is the largest difference between a double-double Delta_full1 of either pin at that D and
          a quad-double value there (err_kind "dd-qd gap"). It is an estimate, not a bound.
          (c) such a row also takes the larger spread of the nearest shared waypoints below and above it, those below
          the dd points' last D included (err_kind "pins neighbours", "layouts neighbours"). It is an estimate, not a
          bound.
          The row's err is the larger of (b) and (c) where both exist, and err_kind names that term. A row with
          neither (no bracket on one side for either) keeps no err, and none exists. The rule is #759's: the
          double-double error scatters by an order of magnitude from one D to the next, so neither term alone covers
          the other (at 71.0 to 71.5 the gap is 7.6e-17 and the waypoint 71.177466's spread 8.7e-16; at 70.5 the gap
          is 1.9e-16 and the neighbouring spreads at most 1.2e-16).
          The freezing cut (#1176): every qd and pinned row of D 67.7 to 73.3 is a solution of the system with the p1
          harmonics above 13 pinned to zero, which moves Delta by c(D) = Delta(kfreeze 13) - Delta(no cut) = 1e-15
          (data/freezing_cut.csv, freezing_cut.py: measured at D 68.0, 70.114552 and 73.0, piecewise linear between
          them, the end segments continued over the last 0.3). err is the err above plus c(D) and err_kind has
          " + cut" appended ("kernel + cut"; "cut" where there was no err), an estimate: Delta itself is not moved.
          The rows' own terms are of 1e-23 to 1e-14, so the sum is c(D) at the qd rows and most of the pinned rows.
  chain_fit  the asymptotic numerical method's chain (anm_run.py) with harmonics 5-13 of p1 held on a 1/n fit of the
          full-system states (--held_fit, notes/HELD_HARMONICS.md), its backbone traced from its highest-D state back
          through each run's start state to T81's quad-double state at 73.0. err as for chain, or, where a run with
          the harmonics held on a fit of another degree (T140: 6 and 10, against chain_fit's 8) differs by more, the
          largest such difference to one other run (at most two values, so not a spread), not a bound. Each fit's difference is taken where
          one of its runs reached the same D, or else interpolated from the six states of that fit's chain nearest D
          by the polynomial of degree 5 in 1/(D - 2) (Lagrange, mpmath), when they bracket D. That happens from D 191.5
          on, where the degree-6 chain stepped at integer D and the degree-10 chain at half-integer D, and at the
          backbone's two half steps below it, 173.5 and 190.5, where both stepped at integer D (#759). err_kind names
          the fit and how: "fits d6", "fits d10", "fits d6 interp", "fits d10 interp", with " one-sided" appended where
          only some of the comparison fits reach that D (the frontier of a comparison chain). From D 80 on, the
          freeze projector's rounding enters too: Delta's shift from the double-double projector's rows to the exact
          ones (data/projector_shift.csv, log-linear between its points; #589, #595), err_kind "projector", or
          "projector first order" where it rests on a first-order figure. The runs on the exact projector (EXACT:
          #603's rerun from D 225.13 and #608's comparison chains) carry no projector term and are compared with each
          other only; a run started from a base or a copy is traced through that file's own source. Above the
          comparison chains' frontier, where no fit's difference is measured, the fits term is extrapolated
          log-linearly in D from the last six rows that have one (err_kind "fits extrapolated", an estimate). Each fit's difference is also written
          to data/delta_fits.csv (D, then per fit the signed Delta of that fit minus chain_fit's, how and the states).
  chain   the chain with the harmonics held on T75's trend (notes/QUAD_DOUBLE.md 13.17-13.24), its backbone traced
          the same way back to T75's pin 7 state at 73.27; double-double states to 79.27, quad-double after. Its rows at
          or below the chain_fit frontier are left out, since chain_fit replaces them. Where another run reached the
          same D with the same held harmonics and precision (another step history, corrector or machine), err is the
          largest difference (err_kind "runs"), a spread, not a bound. The held trend biases every chain value low, by
          5e-8 at D 80 growing to 3.2e-6 at D 200 (13.29); err does not include it.
          chain_fit past WP_FROM (track C's comparison frontier, 245.64): err is the larger of the above and WP_K / p_min,
          p_min the state's smallest LU pivot (pivots[0] of the record of the step from it, or of its stored series for
          a run's last state; a state with neither, a running chain's newest, has no row until it has one), err_kind
          "weak pivot" (#805, #806; notes/LARGE_D_WALL.md "The chain past the comparison
          frontier"). The chain's departure from track C's series there is one smooth term of the pinned M = 32 system
          that grows as p_min falls; WP_K is twice its largest |chain - series| p_min on 246-253.4, and it covers every
          later state to 259.72 out of sample. It is an envelope, an estimate, not a bound.
  direct  #1088's form-S direct solves at M = 32, one per D, from every direct_s.jsonl under RAWDIR/I1088-* (records
          with "valid": false or "method": "fine" are left out: the fine mesh converged to a wrong Delta). The full
          system is preferred, then a partial release, then the held system (harmonics 5-13 held), and within each the
          lowest check residual. Delta is the record's eight parts summed exactly, in four. A part of 0.0 is an exact
          zero, not a missing value: the stored Delta has as many nonzero parts as the precision of the solve that last
          moved it gives (eight for an octo-double solve, three to five for double-double and quad-double ones), and
          every part below err is the discrete system's value, not Delta's. err is the largest of the
          record's terms, and err_kind names it: "residual first order" (delta_bound_first_order, gain times |F|),
          "discretization" (the largest first-order dDelta bound of its kc + 20, ks + 200 and halved-step checks),
          "last release" (a full solve released from a partial one: Delta's change in the last harmonic's accepted
          outer steps, from the release_ls.jsonl beside the record) and, for a held solve, "held bias, first order" (|full_dDelta_first_order|, the full system's
          first-order correction at the held solution; it exceeded the measured held-to-full change at D 300 and
          1000). A held solve without that term takes another record's at the same D, or else the nearest lower D's
          from D / DIRECT_BORROW up, err_kind "held bias, first order at D <D'>", an estimate carried over; with none,
          err_kind "held bias not estimated" and no err. The angular truncation at M = 32 is not in err, as for the
          chain rows. state is the record's state file, found by its git blob. #1098's ladder records
          (RAWDIR/I1098-*/ladder_records, I1098-*/ladder/D*/record, I1177-*/*/D*/record and I1235-*/D*/record, method "ladder", fastmul6 kernel, harmonics
          released to kmax 23-31) come first at their D and carry their own err_sum: a first-order term to kfree k*, an
          estimator for the harmonics past it, and the empirical cross-checks (horizon, M, machine), err_kind "ladder
          err_sum". Ranks above series only.
  series  track C's 1/n series (#801, #804; hp/track_c.py, notes/LARGE_D_WALL.md "Track C") at D 250 to 400, from
          data/delta_series.csv (track_c.py csv): the median of the accepted fits to the dd, qd and chain_fit rows up
          to D 245.64, in two parts. err is E = Fc max(h, s), Fc = 1 (track_c.py's default, not in the table): err_kind "series fits" where h, half the accepted fits'
          range, is the larger, "series data" where s, the central fit's propagated data error, is. A spread over fit
          choices calibrated on planted functions (Fc = 1 from the planted rational function P0 alone: the planted fold is missed by 0.8 to 2.6 E, and exponentially small terms leave no usable value at D 300 to 400), not a bound, and conditional on Delta being analytic in 1/n below
          245 up to exponentially small terms. It has the lowest precedence: since #1177 a ladder_fit row holds each D of 260 to 390, and these rows are in data/delta_replaced.csv.
"""
import bisect
import csv
import glob
import json
import os
import re
import sys
from collections import defaultdict

import mpmath as mp
import numpy as np

import dd_parts
import err_classes
import err_rules
import freezing_cut
import kf21_rows

mp.mp.dps = 80
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "delta_all.csv")
ERR_OUT = os.path.join(HERE, "data", "delta_err_terms.csv")     # the err_terms columns, one row per row of OUT, keyed by D
COLS = ["D", "Delta", "M", "kind", "seconds", "err", "err_kind", "source",
        "published_ref", "published_Delta", "published_diff", "state", "Delta_q0", "Delta_q1", "Delta_q2", "Delta_q3"]
RANK = {"qd": 0, "dd": 1, "pinned": 2, "ladder_fit": 2.7, "chain_fit": 3, "chain": 4, "direct": 5, "series": 6}
HELD = {"chain_fit": "fit", "chain": "trend"}
# pinned runs whose rows chain_fit replaces inside its span (their layouts' spread, 13.25)
FIT_REPLACES = ("T85-mac/",)
# (the first pin's runs, the second pin's runs, err_kind): T75 continues T73's pins, so each pin joins the two runs
PINNED = ((("T73/t73/pin7.jsonl", "T75/pin7.jsonl"), ("T73/t73/pin5.jsonl", "T75/pin5.jsonl"), "pins"),
          (("T85-mac/x80.jsonl",), ("T85-mac/x85.jsonl",), "layouts"))
# the quad-double Delta_full1 of the pinned solutions (qd_fullcorr.py, notes/QUAD_DOUBLE.md 12.4), four parts each of
# Delta_pinned and of the full-system Newton step's Delta component (#756)
PINNED_QD = "T84-mac/*_fullcorr.jsonl"
TOL_D = 1e-9
# the fits that chain_fit's (degree 8) is compared with, T140's, and their labels in err_kind
FITS = {"data/held_fit_d6.json": "d6", "data/held_fit_d10.json": "d10"}
FITS_OUT = os.path.join(HERE, "data", "delta_fits.csv")
FITS_COLS = ["D"] + [f"{c}_{lab}" for lab in FITS.values() for c in ("diff", "how", "states")]
# the freeze projector's rounding: Delta's shift from the double-double projector's rows to the exact ones (#589, #595)
PROJ = os.path.join(HERE, "data", "projector_shift.csv")
# the runs on the exact freeze projector (main's kernel from #523 on): their rows carry no projector term, and they are
# compared only with each other (#603, #608; #595's polished bases)
EXACT = ("I595-mac/", "I603-win2/", "I608-dh610/")
HOPS = 10
# above the comparison chains' frontier, the fits term is extrapolated from the last EXTRAP_N rows that have one
EXTRAP_N = 6
# the gauge rate's smoothness screen (--lam_screen): neighbours in the local cubic and the largest departure accepted
SCREEN_N = 8
SCREEN_DEG = 5
SCREEN_TOL = 1e-11
# past PRED_FROM the polynomial cannot follow the weak pivot's term (#807): a backbone state whose run stored its
# prediction (anm_run.py --save_pred 1) is screened against it instead, |lam_g(state) - lam_g(prediction)| <= PRED_TOL
PRED_FROM = 250.46
PRED_TOL = 1e-20
# past track C's comparison frontier WP_FROM the chain_fit rows take the weak pivot's term WP_K / p_min (#805, #806),
# and every row there with a series value is checked to be covered by its err; WP_CHECK is #805's out-of-sample range,
# where every row must have one
WP_FROM = 245.64
WP_K = 4.4e-37
WP_CHECK = (253.64, 259.72)
# track C's 1/n series (#801, #804), written by track_c.py csv: rows ("row") and its values at the chain_fit rows
# past WP_FROM ("chain"), with the fingerprint of the rows it was fitted on
SERIES = os.path.join(HERE, "data", "delta_series.csv")
SERIES_DMAX = 245.64
# #1088's form-S direct solves: the task folders holding direct_s.jsonl (I1087-mm5: full solves at D 263, 265.08, 267,
# #1087; I1098-*/ladder/D*/record: a ladder record made in place; I1177-*/*/D*/record: the full solves of #1177: rerun, pilot_records, pilot253, below216_records;
# I1235-*/D*/record: a ladder record whose err_tail #1235 recomputed on the true residual, naming the record it supersedes)
DIRECT_DIRS = ("I1088-*", "I1098-*/ladder_records", "I1098-*/ladder/D*/record", "I1087-mm5", "I1177-*/*/D*/record",
               "I1235-*/D*/record")
DIRECT_BORROW = 4.0      # the farthest lower D (D / DIRECT_BORROW) whose first-order held bias a held solve takes
INTERP_N = 6
# the interpolation's control: leave-one-out at these D, where every chain has a state (173, 174, 190 and 191 beside
# the half steps 173.5 and 190.5)
CONTROL_D = (173.0, 174.0, 186.0, 187.0, 188.0, 189.0, 190.0, 191.0)
CONTROL_TOL = 1e-14


def delta_str(r):
    """a row's Delta as one decimal: the exact sum of its parts, to as many significant digits as resolve half an ulp of
    its last nonzero part, so that the decimal determines that sum (about 34 digits for a double-double row, about 66
    for a quad-double one). The parts stay at the end of the row, for exact use"""
    ps = [float(r[f"Delta_q{i}"]) for i in range(4) if r.get(f"Delta_q{i}", "") != ""]
    with mp.workprec(1200):
        t = sum((mp.mpf(p) for p in ps), mp.mpf(0))
        last = next(p for p in reversed(ps) if p != 0.0)
        half = mp.mpf(float(np.spacing(abs(last)))) / 2
        return mp.nstr(t, int(mp.ceil(mp.log10(abs(t) / half))) + 1, strip_zeros=False)


def total(parts):
    """the exact sum of the parts (f64 values or their repr strings; empty parts are 0), in mpmath"""
    return sum((mp.mpf(float(p)) for p in parts if p != ""), mp.mpf(0))


def projector_err(D):
    """(|shift|, label) of the freeze projector's rounding at D: log-linear in |shift| between the points of
    data/projector_shift.csv, the last interval's slope past its end; None below its first point, D 80 (#680; the shift
    grows by about 0.14 in ln per unit of D from there to 215 and by about 0.8 from 215 to 235). The label is
    "projector", or "projector first order" where a bracketing point is a first-order figure, not a measured shift."""
    if not os.path.exists(PROJ):
        return None
    pts = sorted((float(r["D"]), abs(float(r["shift"])), r["kind"]) for r in csv.DictReader(open(PROJ)))
    if D < pts[0][0] - TOL_D:
        return None
    for (d0, s0, k0), (d1, s1, k1) in zip(pts[:-1], pts[1:]):
        if D <= d1 + TOL_D:
            break
    t = (D - d0) / (d1 - d0)
    val = float(np.exp((1 - t) * np.log(s0) + t * np.log(s1)))
    first = (k0 != "measured" and t < 1 - 1e-12) or (k1 != "measured" and t > 1e-12)
    return val, "projector first order" if first else "projector"


def exact(rel):
    """a state of a run on the exact freeze projector (EXACT)"""
    return rel.replace(os.sep, "/").startswith(EXACT)


def fmt(x):
    return repr(float(x))


DD_SECONDS = {}         # (D, run) -> the solve's seconds in data/delta_dd.csv (export_dd.py)
LADDER_SECONDS = {}     # D -> a ladder point's seconds in data/ladder_seconds.csv (ladder_seconds.py)


def dd_terms(r):
    """(terms, rule, missing) of a row of data/delta_dd.csv: a continuation row's checks' size, with the |dDelta_est| of an unconverged
    row (err_rules.dd_err sums them), or the row's own kind below D 8.25"""
    ek = r["err_kind"]
    if not r["Delta_err"]:
        return None, "max", []
    if ek == "unconverged":
        return dict([err_rules.check_term(float(r["D"])), ("unconverged", abs(float(r["dDelta_est"])))]), "sum", []
    if ek.startswith("check"):
        return dict([err_rules.check_term(float(r["D"]))]), "max", [] if r["dDelta_est"] else ["unconverged"]
    return {ek.removesuffix(" one-sided"): float(r["Delta_err"])}, "max", []


def dd_rows():
    rows = []
    for r in csv.DictReader(open(os.path.join(HERE, "data", "delta_dd.csv"))):
        DD_SECONDS[(round(float(r["D"]), 6), r["run"])] = r.get("seconds") or ""
        terms, rule, missing = dd_terms(r)
        rows.append(dict(D=r["D"], Delta_q0=r["Delta_hi"], Delta_q1=r["Delta_lo"], Delta_q2="", Delta_q3="", kind="dd",
                         err=r["Delta_err"], err_kind=r["err_kind"], source=f"data/delta_dd.csv:{r['run']}", state="",
                         _terms=terms, _rule=rule, _missing=missing))
    return rows


def qd_state(src):
    """the converged state of a delta_qd.csv source"""
    f, _, start = src.partition(":")
    if start:
        # beside the records, or in their run's states folder (#940's runs/states)
        cands = [os.path.join(os.path.dirname(f), *sub, start[:-4] + "_full.npz") for sub in ((), ("runs", "states"))]
        return next((c for c in cands if os.path.exists(os.path.join(RAW, c))), cands[0])
    folder, name = os.path.split(f)
    r = json.loads(open(os.path.join(RAW, f)).readline())
    return os.path.join(folder, r["state"])


def cut(D, err, kind):
    """err and err_kind with the freezing cut c(D) added (#1176): the quad-double rows of D 67.7 to 73.3 solve the system with
    the p1 harmonics above 13 pinned to zero, which moves Delta by c(D) = 1e-15 (data/freezing_cut.csv), an estimate"""
    D = float(D)
    return freezing_cut.add(D, err, kind) if freezing_cut.LO <= D <= freezing_cut.HI else (err, kind)


def base_kind(kind):
    """err_kind without the freezing cut's suffix"""
    return kind[:-len(freezing_cut.SUFFIX)] if kind.endswith(freezing_cut.SUFFIX) else "" if kind == "cut" else kind


REGISTRY = err_classes.read(err_classes.REGISTRY)
QD_TERMS = {}       # D -> the terms of a qd row of data/delta_qd.csv, by qd_err


def cut_terms(D, err, kind):
    """(err, err_kind, terms) of cut(): terms is {kind: err} and, where the freezing cut is added, {"cut": c(D)}: the row's err is the
    largest term other than the cut plus the cut ("max+cut")"""
    e, k = cut(D, err, kind)
    terms = {kind: float(err)} if kind and err not in ("", None) else {}
    if (e, k) != (err, kind):
        terms["cut"] = freezing_cut.at(float(D))
    return e, k, terms


def err_columns(r):
    """the err_terms columns of a row, as the table prints them, from the terms its err was formed from (the private keys _terms,
    _rule and _missing of the row; a row with an err and no _terms has its err_kind as its one term)"""
    terms, rule, missing = r.get("_terms"), r.get("_rule", "max"), r.get("_missing", ())
    if terms is None:
        terms = {r["err_kind"]: float(r["err"])} if r["err"] else {}
    if not terms and not missing:
        return {c: "" for c in ERR_COLS}
    c = err_classes.columns(terms, rule, REGISTRY, missing=missing)
    return {k: ("" if v is None else f"{v:.1e}" if isinstance(v, float) else v) for k, v in c.items()}


ERR_COLS = ["err_bound", "err_estimator", "err_xcheck", "err_rule", "err_class", "err_terms"]
ERR_OUT_COLS = ["D"] + ERR_COLS


def load_table(drop=False):
    """(rows, problems): the rows of delta_all.csv with the columns of delta_err_terms.csv merged in by D, and what is wrong with the
    pairing (a D in one file only, a repeated D, a different order); drop removes the companion's first row (the control)"""
    rows = list(csv.DictReader(open(OUT)))
    comp = list(csv.DictReader(open(ERR_OUT)))
    if drop:
        comp = comp[1:]
    bad = err_classes.check_companion(rows, comp)
    by = {r["D"]: r for r in comp}
    for r in rows:
        r.update({c: by.get(r["D"], {}).get(c, "") for c in ERR_COLS})
    return rows, bad


def qd_err(qd):
    """{D: (err, err_kind)} of the rows of data/delta_qd.csv: the two starts' spread, or, for a row with one start, the
    larger spread of the nearest rows below and above with two (#764)"""
    two = sorted((float(r["D"]), float(r["spread"])) for r in qd if r["spread"])
    out = {}
    for r in qd:
        if r.get("err"):
            # export_qd.py's largest term: the starts' spread, the plan change or the kernel gap
            out[r["D"]] = (r["err"], r["err_kind"] if r["err_kind"] != "spread" else "starts")
            continue
        D = float(r["D"])
        lo, hi = [s for d, s in two if d < D][-1:], [s for d, s in two if d > D][:1]
        out[r["D"]] = ((r["spread"], "starts") if r["spread"] else
                       (f"{max(lo + hi):.1e}", "starts neighbours") if lo and hi else ("", ""))
    res = {}
    for D, v in out.items():
        e, k, QD_TERMS[D] = cut_terms(D, *v)
        res[D] = (e, k)
    return res


def qd_rows():
    rows = []
    qd = list(csv.DictReader(open(os.path.join(HERE, "data", "delta_qd.csv"))))
    errs = qd_err(qd)
    # the kfreeze 21 polish of a stored state replaces its row, with its own err (no cut added); D 70.114552 has no qd row,
    # so its polish replaces the pinned row by rank (kf21_rows.py)
    kf = kf21_rows.qd_rows()
    src = [(r, errs[r["D"]], f"data/delta_qd.csv:{r['source']}", qd_state(r["source"]), (QD_TERMS[r["D"]], "max+cut" if "cut" in QD_TERMS[r["D"]] else "max")) for r in qd
           if r["D"] not in kf]
    # a kfreeze 21 row: its own err, from the terms of its kind (kf21_rows.py): the kernel, c21 and route terms summed, or
    # the one term of the polish's agreement with the stored value less the cut, past the plant's reach
    src += [(k, (k["err"], k["err_kind"]), f"data/delta_kf21.csv:{k['source']}", k["state"], kf21_rows.terms(k)) for k in kf.values()]
    for r, (err, kind), source, st, (terms, rule) in src:
        if not os.path.exists(os.path.join(RAW, st)):
            sys.exit(f"qd row D {r['D']}: state {st} missing in {RAW}")
        rows.append(dict(D=r["D"], Delta_q0=r["Delta_q0"], Delta_q1=r["Delta_q1"], Delta_q2=r["Delta_q2"],
                         Delta_q3=r["Delta_q3"], kind="qd", err=err, err_kind=kind, source=source, state=st,
                         _terms=terms or None, _rule=rule))
    return rows


def records(f):
    return [json.loads(line) for line in open(os.path.join(RAW, f)) if line.strip()]


def pinned_state(f, r):
    folder, name = os.path.split(f)
    lay = name[:-6]
    st = os.path.join(folder, f"pin{r['pin']}_D{r['D']:.4f}.npz" if lay.startswith("pin") else f"pin{r['pin']}_{lay}_D{r['D']:.4f}.npz")
    return st if os.path.exists(os.path.join(RAW, st)) else ""


def full1_qd(r):
    """the exact sum of a PINNED_QD record's eight parts, Delta_pinned_q and correction_q"""
    with mp.workprec(1200):
        return sum((mp.mpf(p) for p in r["Delta_pinned_q"] + r["correction_q"]), mp.mpf(0))


def parts4(x):
    """x as four f64 parts, each the nearest f64 to what the ones before leave of it"""
    out = []
    with mp.workprec(1200):
        for _ in range(4):
            out.append(float(x))
            x -= mp.mpf(out[-1])
    return [fmt(p) for p in out]


def pinned_qd():
    """the quad-double Delta_full1 by D (6 decimals): [(pin, exact sum, file, record)], the highest pin first"""
    out = defaultdict(list)
    for p in sorted(glob.glob(os.path.join(RAW, PINNED_QD))):
        f = os.path.relpath(p, RAW).replace(os.sep, "/")
        for r in records(f):
            out[round(r["D"], 6)].append((r["pin"], full1_qd(r), f, r))
    for k in out:
        out[k].sort(key=lambda t: -t[0])
    return out


def full1(r):
    """the exact sum of a pinned record's double-double Delta_full1"""
    return total([r["Delta_full1"], r["Delta_full1_lo"]])


def nearest(keys, k):
    """the nearest of the sorted keys strictly below k and strictly above it (None where there is none)"""
    i = bisect.bisect_left(keys, k)
    j = i + 1 if i < len(keys) and keys[i] == k else i
    return (keys[i - 1] if i > 0 else None), (keys[j] if j < len(keys) else None)


def pinned_rows(Dmin):
    # dd: the double-double Delta_full1 by D; wp: each pair's spread at its shared waypoints, those at or below Dmin
    # included; grp: each run's pair
    rows, dd, wp, grp = [], defaultdict(list), {}, {}
    for mains, others, ek in PINNED:
        sec = {round(r["D"], 6): r for f in others for r in records(f) if "Delta_full1" in r}
        wp[ek] = {}
        for f in mains + others:
            grp[f] = ek
            for r in records(f):
                if "Delta_full1" not in r:
                    continue
                k = round(r["D"], 6)
                if f in mains and k in sec:
                    wp[ek][k] = abs(full1(sec[k]) - full1(r))
                if r["D"] <= Dmin:
                    continue
                dd[k].append(full1(r))
                # a shared waypoint's row is the first pin's
                if f in others and k in wp[ek]:
                    continue
                err = f"{float(wp[ek][k]):.1e}" if f in mains and k in sec else ""
                rows.append(dict(D=fmt(r["D"]), Delta_q0=fmt(r["Delta_full1"]), Delta_q1=fmt(r["Delta_full1_lo"]), Delta_q2="",
                                 Delta_q3="", kind="pinned", err=err, err_kind=ek if err else "", source=f"{f}:D{r['D']}",
                                 state=pinned_state(f, r), _terms={ek: float(err)} if err else None, _rule="max"))
    # (a) the quad-double Delta_full1 replaces the double-double rows at its D, with the pins' spread as err
    qd = {k: v for k, v in pinned_qd().items() if k > Dmin}
    rows = [r for r in rows if round(float(r["D"]), 6) not in qd]
    # the quad-double values by D, (a)'s and the full system's
    ref = defaultdict(list)
    for r in csv.DictReader(open(os.path.join(HERE, "data", "delta_qd.csv"))):
        ref[round(float(r["D"]), 6)].append(total([r[f"Delta_q{i}"] for i in range(4)]))
    # the kernel gap of export_qd.py's rows (#940): a quad-double value of the near-singular system moves with the
    # arithmetic's rounding by about this much, so it is a floor under the pins' spread
    kgap = max((float(r["err"]) for r in csv.DictReader(open(os.path.join(HERE, "data", "delta_qd.csv")))
                if r.get("err_kind") == "kernel"), default=0.0)
    onestep = kf21_rows.moves()
    for k, sols in qd.items():
        pin, v, f, r = sols[0]
        err = max((abs(v - w) for _, w, _, _ in sols[1:]), default=None)
        spread, move, kind = err, None, "pins qd"
        if err is not None and kgap > err:
            err, kind = mp.mpf(kgap), "kernel"
        if round(float(r["D"]), 6) in onestep:
            # a one-step Newton value: its polish moves Delta by the larger of the kernel gap and the move (kf21_rows.py)
            move = onestep[round(float(r["D"]), 6)]
            err, kind = mp.mpf(max(float(err or 0), kgap, move)), kf21_rows.ONESTEP
        # the terms: the pins' spread, the kernel gap, the one-step move; those that exist
        terms = {} if err is None else {n: float(v) for n, v in (("pins qd", spread), ("kernel", kgap), (kf21_rows.ONESTEP, move))
                                         if v is not None}
        st = f"{os.path.dirname(f)}/{r['state']}"
        rows.append(dict(D=fmt(r["D"]), **dict(zip(("Delta_q0", "Delta_q1", "Delta_q2", "Delta_q3"), parts4(v))),
                         kind="pinned", err="" if err is None else f"{float(err):.1e}",
                         err_kind="" if err is None else kind, source=f"{f}:D{r['D']}",
                         state=st if os.path.exists(os.path.join(RAW, st)) else "", _terms=terms or None, _rule="max"))
        ref[k] += [w for _, w, _, _ in sols]
    # the dd-qd gap: the largest difference between a double-double Delta_full1 and a quad-double value at a D
    gap = {k: max(abs(a - w) for a in dd[k] for w in ws) for k, ws in ref.items() if dd.get(k)}
    gk, wk = sorted(gap), {ek: sorted(v) for ek, v in wp.items()}
    # (b) and (c): a row that one pin reached takes the larger of the gaps and of the spreads that bracket it
    for r in rows:
        if r["err"] or r["Delta_q2"]:
            continue
        k, ek, terms = round(float(r["D"]), 6), grp[r["source"].partition(":D")[0]], {}
        lo, hi = nearest(gk, k)
        if lo is not None and hi is not None:
            terms["dd-qd gap"] = max(gap[lo], gap[hi])
        lo, hi = nearest(wk[ek], k)
        if lo is not None and hi is not None:
            terms[f"{ek} neighbours"] = max(wp[ek][lo], wp[ek][hi])
        if terms:
            r["err_kind"] = max(terms, key=terms.get)
            r["err"] = f"{float(terms[r['err_kind']]):.1e}"
            r["_terms"], r["_rule"] = {n: float(v) for n, v in terms.items()}, "max"
    for r in rows:
        r["err"], r["err_kind"], t = cut_terms(r["D"], r["err"], r["err_kind"])
        if "cut" in t:
            r["_terms"], r["_rule"] = {**(r.get("_terms") or {}), "cut": t["cut"]}, "max+cut"
    return rows


def raw_rel(src):
    """a state's source as a path in the raw-data repository: a run started from an absolute path inside a clone of it
    (I841-dh370's restart) records that path, which is cut at the clone's folder"""
    s = (src or "").replace("\\", "/")
    if not (s.startswith("/") or s[1:3] == ":/"):    # relative already (POSIX or Windows drive otherwise)
        return src
    parts = s.split("/")
    roots = [i for i, x in enumerate(parts) if x.startswith("choptuik-large-d-raw")]
    return "/".join(parts[roots[-1] + 1:]) if roots else src


def load_state(p):
    z = np.load(os.path.join(RAW, p))
    m = json.loads(str(z["meta"]))
    m["source"] = raw_rel(m.get("source"))
    parts = [z["zh"][-1], z["zl"][-1]] + ([z["z2"][-1], z["z3"][-1]] if "z3" in z.files else [])
    return m, [fmt(x) for x in parts] + [""] * (4 - len(parts))


def chain_states():
    """every anm_run.py state of the raw-data repository, and the states of each folder in D"""
    states, skipped = {}, set()
    # sorted, so that a tie between byte-identical states (a pilot and its chain) names the same one on every filesystem
    for p in sorted(glob.glob(os.path.join(RAW, "**", "anm_pin3_D*.npz"), recursive=True)):
        rel = os.path.relpath(p, RAW).replace(os.sep, "/")
        # A state outside an anm_run.py run folder is a hand-made one under a chain's name (I900-mac's blends, #900).
        # It can never pass lineage_check, so it is no candidate for a backbone.
        if not os.path.exists(os.path.join(os.path.dirname(p), "anm_run.jsonl")):
            skipped.add(os.path.dirname(rel))
            continue
        states[rel] = load_state(rel)
    if skipped:
        print(f"chain: skipped anm_pin3 states outside anm_run.py runs in {', '.join(sorted(skipped))}")
    by_dir = defaultdict(list)
    for rel in states:
        by_dir[os.path.dirname(rel)].append(rel)
    for d in by_dir:
        by_dir[d].sort(key=lambda r: states[r][0]["D"])
        # a run resumed from a state of its own folder (T124-win) continues that folder's lineage
        srcs = {states[r][0].get("source") for r in by_dir[d]}
        if len({x for x in srcs if os.path.dirname(x) != d}) != 1:
            sys.exit(f"chain: {d} has states from several starts {srcs}")
    return states, by_dir


def backbone(states, by_dir, held, kind):
    """the states from the highest-D state of the runs whose harmonics are held as kind says (chain_fit: on a fit other
    than the comparison fits), traced back through each run's start state"""
    mine = [r for r in states if held[os.path.dirname(r)][0] == HELD[kind] and held[os.path.dirname(r)][1] not in FITS]
    if not mine:
        return []
    return trace(states, by_dir, held, max(mine, key=lambda r: states[r][0]["D"]), kind)


def fit_chains(states, by_dir, held):
    """each comparison fit's chain: (D, Delta, state) of the states from that fit's highest-D state traced back"""
    out = {}
    for f, lab in FITS.items():
        mine = [r for r in states if held[os.path.dirname(r)] == ("fit", f)]
        if mine:
            bb = trace(states, by_dir, held, max(mine, key=lambda r: states[r][0]["D"]), f"fit {lab}")
            out[f] = [(mp.mpf(states[r][0]["D"]), total(states[r][1]), r) for r in bb]
    return out


def lagrange(pts, x):
    """the polynomial through pts [(x_i, y_i)] at x"""
    out = mp.mpf(0)
    for i, (xi, yi) in enumerate(pts):
        w = mp.mpf(1)
        for j, (xj, _) in enumerate(pts):
            if j != i:
                w *= (x - xj) / (xi - xj)
        out += w * yi
    return out


def interp(chain, D, var="1/n"):
    """Delta of a fit's chain [(D, Delta, state)] at D: the polynomial of degree INTERP_N - 1 in 1/(D - 2) (var "D": in
    D) through its INTERP_N states nearest D, other than one at D; (value, first state, last state), or None where
    they do not bracket D"""
    D = mp.mpf(D)
    near = sorted(sorted((p for p in chain if abs(p[0] - D) >= TOL_D), key=lambda p: (abs(p[0] - D), p[0]))[:INTERP_N])
    if len(near) < INTERP_N or not near[0][0] < D < near[-1][0]:
        return None
    t = (lambda d: d) if var == "D" else (lambda d: 1 / (d - 2))
    return lagrange([(t(d), v) for d, v, _ in near], t(D)), near[0][2], near[-1][2]


def trace(states, by_dir, held, top, kind):
    """the states from top traced back through each run's start state"""
    bb, cur, upper = [], os.path.dirname(top), states[top][0]["D"]
    while True:
        seg = [r for r in by_dir[cur] if states[r][0]["D"] <= upper + TOL_D]
        src = states[seg[0]][0]["source"]
        lineage_check(cur, seg, src, states)
        bb = seg + bb
        # a run started from a base or a copy (#603's polished base_pin3, I589-mac's s225) continues from that file's
        # own source, up to HOPS files deep
        hop, root = 0, None
        while src not in states and hop < HOPS and os.path.exists(os.path.join(RAW, src)):
            nxt = json.loads(str(np.load(os.path.join(RAW, src))["meta"])).get("source")
            if not nxt:
                break
            src, hop = nxt, hop + 1
        if src not in states:
            root = src
            break
        cur, upper = os.path.dirname(src), states[src][0]["D"]
    if len({held[os.path.dirname(r)] for r in bb}) != 1:
        sys.exit(f"{kind}: the backbone mixes held harmonics {sorted({str(held[os.path.dirname(r)]) for r in bb})}")
    print(f"{kind}: {len(bb)} states from {root} to {top}")
    return bb


def chain_rows(keep=False, quiet=False):
    """the chain_fit backbone's rows and the chain's above its frontier (every chain row with keep), and the rows of
    data/delta_fits.csv"""
    states, by_dir = chain_states()
    held = {d: held_of(d) for d in by_dir}
    fit = backbone(states, by_dir, held, "chain_fit")
    trend = backbone(states, by_dir, held, "chain")
    chains = fit_chains(states, by_dir, held)
    on = set(fit) | set(trend)
    front = max((states[r][0]["D"] for r in fit), default=-np.inf)
    rows, fits = [], []
    for kind, bb in (("chain_fit", fit), ("chain", [r for r in trend if keep or states[r][0]["D"] > front + TOL_D])):
        for rel in bb:
            m, parts = states[rel]
            v, err, ek, absent = total(parts), "", "", []
            sysk = (held[os.path.dirname(rel)], parts[3] != "", exact(rel))
            # runs: the same held harmonics and precision; a comparison fit's (T140) states at this D
            spread = {"runs": [], **{f: [] for f in FITS}}
            for o, (mo, po) in states.items():
                if o in on or abs(mo["D"] - m["D"]) >= TOL_D:
                    continue
                osys = (held[os.path.dirname(o)], po[3] != "", exact(o))
                if osys == sysk:
                    spread["runs"].append((total(po) - v, o))
                elif kind == "chain_fit" and osys[0][0] == "fit" and osys[0][1] in FITS and osys[1:] == sysk[1:]:
                    spread[osys[0][1]].append((total(po) - v, o))
            big, frow = {}, {}
            if spread["runs"]:
                big["runs"] = max(abs(d) for d, _ in spread["runs"])
            pe = None if exact(rel) else projector_err(m["D"])
            if pe:
                big[pe[1]] = pe[0]
            for f, lab in (FITS.items() if kind == "chain_fit" else ()):
                if spread[f]:
                    d, o = max(spread[f], key=lambda t: abs(t[0]))
                    how, src = "direct", o
                elif f in chains and (ip := interp(chains[f], m["D"])):
                    d, how, src = ip[0] - v, "interp", f"{ip[1]} .. {ip[2]}"
                else:
                    continue
                big[f"fits {lab}" + (" interp" if how == "interp" else "")] = abs(d)
                frow.update({f"diff_{lab}": f"{float(d):+.4e}", f"how_{lab}": how, f"states_{lab}": src})
            if not quiet:
                for d, o in spread["runs"]:
                    print(f"  check D {m['D']:.4f} (runs): {o} - {rel} = {float(d):+.3e}")
                for lab in FITS.values():
                    if f"diff_{lab}" in frow:
                        print(f"  check D {m['D']:.4f} (fits {lab}, {frow[f'how_{lab}']}): {frow[f'states_{lab}']}"
                              f" - {rel} = {frow[f'diff_{lab}']}")
            if big:
                ek = max(big, key=big.get)
                err = f"{float(big[ek]):.1e}"
                # some comparison fits reach this D and others do not: the spread is over fewer fits than its neighbours'
                if kind == "chain_fit" and 0 < sum(f"diff_{lab}" in frow for lab in FITS.values()) < len(FITS):
                    ek += " one-sided"
                    absent = [f"fits {lab}" for lab in FITS.values() if f"diff_{lab}" not in frow]
            if frow:
                fits.append({c: "" for c in FITS_COLS} | frow | {"D": fmt(m["D"])})
            rows.append(dict(D=fmt(m["D"]), Delta_q0=parts[0], Delta_q1=parts[1], Delta_q2=parts[2], Delta_q3=parts[3],
                             kind=kind, err=err, err_kind=ek,
                             source=os.path.join(os.path.dirname(rel), "anm_run.jsonl"), state=rel,
                             _terms={n: float(v) for n, v in big.items()} or None, _rule="max", _missing=absent))
    extrapolate_fits(rows)
    weak_pivot(rows, backbone_pivots(states, fit))
    return rows, fits


def extrapolate_fits(rows):
    """above the last chain_fit row with a fits term (the comparison chains' frontier) no fit's difference is measured,
    and the largest term elsewhere is that one: there the fits term of the last EXTRAP_N rows that have one is
    extrapolated log-linearly in D, its slope at least 0, and taken where it exceeds the row's own err (err_kind "fits
    extrapolated", an estimate, not a measured spread). The fit's rows are those whose spread is over every comparison
    fit: a one-sided row's spread is over fewer, so it is measured but not a basis. A negative slope is set to 0, and
    the level is then the least-squares one at slope 0, the mean of the logs"""
    fr = [(float(r["D"]), float(r["err"])) for r in rows if r["kind"] == "chain_fit" and r["err_kind"].startswith("fits")]
    basis = [(float(r["D"]), float(r["err"])) for r in rows if r["kind"] == "chain_fit"
             and r["err_kind"].startswith("fits") and not r["err_kind"].endswith("one-sided")]
    if len(basis) < EXTRAP_N:
        return
    xs, ys = np.array([d for d, _ in basis[-EXTRAP_N:]]), np.log([e for _, e in basis[-EXTRAP_N:]])
    slope, icpt = np.polyfit(xs, ys, 1)
    if slope < 0:
        slope, icpt = 0.0, float(np.mean(ys))
    for r in rows:
        if r["kind"] == "chain_fit" and float(r["D"]) > fr[-1][0] + TOL_D:
            est = float(np.exp(icpt + slope * float(r["D"])))
            r["_terms"] = {**(r.get("_terms") or {}), "fits extrapolated": est}
            if est > (float(r["err"]) if r["err"] else 0.0):
                r["err"], r["err_kind"] = f"{est:.1e}", "fits extrapolated"


def backbone_pivots(states, bb):
    """{round(D, 6): p_min} of the backbone's states: pivots[0] of the record of the step from each state, in the
    backbone's folders (#805), or, for a state no step left (a run's last), its stored series' (anm_run.py --save_jet)"""
    out = {}
    for d in dict.fromkeys(os.path.dirname(r) for r in bb):
        f = os.path.join(d, "anm_run.jsonl")
        for r in records(f) if os.path.exists(os.path.join(RAW, f)) else []:
            if r.get("pivots"):
                out.setdefault(round(r["D0"], 6), r["pivots"][0])
    for rel in bb:
        k = round(states[rel][0]["D"], 6)
        jet = os.path.join(RAW, os.path.dirname(rel), f"jet_pin3_D{states[rel][0]['D']:.4f}.npz")
        if k not in out and os.path.exists(jet):
            out[k] = json.loads(str(np.load(jet)["meta"]))["pivots"][0]
    return out


def weak_pivot(rows, pmin):
    """past WP_FROM a chain_fit row's err is the larger of its own and WP_K / p_min (err_kind "weak pivot", #806): the
    envelope of #603's departure from track C's series, calibrated on 246-253.4 with a factor 2 and covering #805's
    states to 259.72 out of sample, an estimate, not a bound"""
    held_back = []
    for r in rows:
        if r["kind"] == "chain_fit" and float(r["D"]) > WP_FROM + TOL_D:
            p = pmin.get(round(float(r["D"]), 6))
            if p is None:
                # a running chain's newest state: its pivot comes with the step from it (record or stored series)
                held_back.append(r)
                continue
            t = WP_K / p
            r["_terms"] = {**(r.get("_terms") or {}), "weak pivot": t}
            if t > (float(r["err"]) if r["err"] else 0.0):
                r["err"], r["err_kind"] = f"{t:.1e}", "weak pivot"
    for r in held_back:
        rows.remove(r)
        print(f"chain_fit D {r['D']} ({r['state']}): no LU pivot stored yet, so the row waits for it")


def series_input(rows, extra=()):
    """the fingerprint of the rows track C is fitted on (dd_parts.in_series, as track_c.load_real: the rows of kind dd, qd and
    chain_fit, D <= SERIES_DMAX): sha256 of their D, parts and err; extra: the chain_fit rows a better row replaced (delta_replaced.csv)"""
    import hashlib
    sel = [r for r in list(rows) + list(extra) if dd_parts.in_series(r, SERIES_DMAX + TOL_D)]
    txt = "\n".join(",".join([r["D"]] + [r[f"Delta_q{i}"] for i in range(4)] + [r["err"]])
                    for r in sorted(sel, key=lambda r: float(r["D"])))
    return hashlib.sha256(txt.encode()).hexdigest()[:16]


def series_csv():
    """data/delta_series.csv's rows, [] where it does not exist"""
    return list(csv.DictReader(open(SERIES))) if os.path.exists(SERIES) else []


def series_rows():
    """the series rows of the table (use "row" of data/delta_series.csv): Delta in two parts, err its E"""
    return [dict(D=r["D"], Delta_q0=r["Delta_q0"], Delta_q1=r["Delta_q1"], Delta_q2="", Delta_q3="", kind="series",
                 err=r["E"], err_kind=r["err_kind"], source="data/delta_series.csv:track_c", state="",
                 _terms={"series fits": float(r["h"]), "series data": float(r["s"])}, _rule="max")
            for r in series_csv() if r["use"] == "row"]


def direct_records():
    """[(source, record)] of #1088's valid direct solves, source "<file>:<line>" relative to RAW. A record that another
    names in its supersedes field (#1235: the same solve with a recomputed err_tail) is left out"""
    out = []
    files = [f for d in DIRECT_DIRS for f in glob.glob(os.path.join(RAW, d, "**", "direct_s.jsonl"), recursive=True)]
    for f in sorted(set(files)):
        rel = os.path.relpath(f, RAW).replace(os.sep, "/")
        for n, line in enumerate(open(f), 1):
            if not line.strip():
                continue
            r = json.loads(line)
            if r.get("valid") is False or r.get("method") == "fine":
                continue                                   # the fine mesh's wrong-Delta solves (#1088), never data
            out.append((f"{rel}:{n}", r))
    gone = {r["supersedes"] for _, r in out if r.get("supersedes")}
    return [(src, r) for src, r in out if src not in gone]


def direct_delta(r):
    """the record's Delta: its eight parts summed exactly, as four"""
    with mp.workprec(1200):
        return parts4(mp.fsum(mp.mpf(float(p)) for p in r["Delta_parts"]))


def direct_state(src, r):
    """the record's state file in RAW: the file of its basename under its task folder whose git blob is state_blob (for a
    record that supersedes another, under that record's task folder, which holds the state)"""
    import hashlib
    top = (r.get("supersedes") or src).split("/")[0]
    for p in sorted(glob.glob(os.path.join(RAW, top, "**", r["state"]), recursive=True)):
        data = open(p, "rb").read()
        if hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest() == r.get("state_blob"):
            return os.path.relpath(p, RAW).replace(os.sep, "/")
    return ""


def release_change(src):
    """Delta's change in the last release_ls.py harmonic of a full solve: the sum of dDelta_full over that harmonic's
    accepted outer steps in the release_ls.jsonl beside the record (None without one). The record's own
    held_to_full_dDelta is not used: it is the last harmonic's change at D 1000 and the whole held-to-full change at
    D 2000 (--held_delta), so it is no err."""
    f = src.rsplit(":", 1)[0]
    log = os.path.join(os.path.dirname(f if os.path.isabs(f) else os.path.join(RAW, f)), "release_ls.jsonl")
    if not os.path.exists(log):
        return None
    rows = [json.loads(x) for x in open(log) if x.strip()]
    rows = [x for x in rows if x.get("accepted") and x.get("dDelta_full") is not None]
    if not rows:
        return None
    h = max(x["harm"] for x in rows)
    return sum(x["dDelta_full"] for x in rows if x["harm"] == h)


DIRECT_TERMS = {}       # D_str -> (terms, rule, missing) of the direct record direct_err last read
LADDER_TERMS = ("err_resid", "err_tail", "err_xcheck_horizon", "err_xcheck_M", "err_xcheck_machine", "err_xcheck_kernel",
                "err_steps", "err_ks", "err_kc", "err_kt", "err_arith")


def direct_err(r, src, recs):
    """(err, err_kind) of a direct record: the largest of its terms (the module's docstring, kind direct); a #1098
    ladder record (method "ladder") carries its own err_sum, a sum of a first-order term to kfree k*, an estimator past
    it and empirical cross-checks, which is taken as it is"""
    DIRECT_TERMS.pop(r["D_str"], None)
    if r.get("method") == "ladder" and r.get("err_sum") is not None:
        # the record's terms, summed (ladder_record.py): the present checks, the measured constants; the absent checks are missing
        t = {n: float(r[n]) for n in LADDER_TERMS if r.get(n) is not None}
        DIRECT_TERMS[r["D_str"]] = (t, "sum", [n for n in LADDER_TERMS if r.get(n) is None])
        return f"{r['err_sum']:.1e}", "ladder err_sum (first order to k*, estimator past it, cross-checks)"
    D = float(r["D_str"])
    terms = []
    if r.get("delta_bound_first_order") is not None:
        terms.append((abs(r["delta_bound_first_order"]), "residual first order"))
    disc = [r["disc"][k]["dDelta_bound"] for k in ("kc+20", "ks+200", "steps halved")
            if r.get("disc") and isinstance(r["disc"].get(k), dict) and r["disc"][k].get("dDelta_bound") is not None]
    if disc:
        terms.append((max(disc), "discretization"))
    if r["system"] == "full" and r.get("released_from"):
        last = release_change(src)
        if last is not None:
            terms.append((abs(last), "last release"))
    if r["system"] == "held":
        own = r.get("full_dDelta_first_order")
        same = [x.get("full_dDelta_first_order") for _, x in recs if abs(float(x["D_str"]) - D) < TOL_D
                and x.get("full_dDelta_first_order") is not None]
        lower = sorted(((float(x["D_str"]), x["full_dDelta_first_order"]) for _, x in recs
                        if D / DIRECT_BORROW - TOL_D <= float(x["D_str"]) < D - TOL_D
                        and x.get("full_dDelta_first_order") is not None), key=lambda t: t[0])
        if own is not None:
            terms.append((abs(own), "held bias, first order"))
        elif same:
            terms.append((max(abs(v) for v in same), "held bias, first order"))
        elif lower:
            Dl = lower[-1][0]
            terms.append((max(abs(v) for d, v in lower if d == Dl), f"held bias, first order at D {Dl:g}"))
        else:
            DIRECT_TERMS[r["D_str"]] = ({}, "max", ["held bias, first order"])
            return "", "held bias not estimated"
    dropped = [k for e, k in terms if not np.isfinite(e)]
    terms = [(e, k) for e, k in terms if np.isfinite(e)]      # a check that did not run is recorded as NaN
    if not terms:
        DIRECT_TERMS[r["D_str"]] = ({}, "max", dropped)
        return "", "none recorded"
    e, k = max(terms)
    DIRECT_TERMS[r["D_str"]] = ({n: float(v) for v, n in terms}, "max", dropped)
    return f"{e:.1e}", k


def direct_rows():
    """the direct rows of the table, one per D: full, then a partial release, then held, each by the lowest check
    residual"""
    recs = direct_records()
    tier = lambda r: (-1 if r.get("method") == "ladder" else 0 if r["system"] == "full"  # noqa: E731
                      else 2 if r["system"] == "held" else 1)
    best = {}
    for src, r in recs:
        k = round(float(r["D_str"]), 9)
        key = (tier(r), r.get("F_check") if r.get("F_check") is not None else r.get("F_solve") or 1.0)
        if k not in best or key < best[k][0]:
            best[k] = (key, src, r)
    out = []
    for k in sorted(best):
        _, src, r = best[k]
        q = direct_delta(r)
        err, ek = direct_err(r, src, recs)
        terms, rule, missing = DIRECT_TERMS.get(r["D_str"], (None, "max", []))
        out.append(dict(D=r["D_str"], Delta_q0=q[0], Delta_q1=q[1], Delta_q2=q[2], Delta_q3=q[3], kind="direct",
                        err=err, err_kind=ek, source=src, state=direct_state(src, r),
                        _terms=terms or None, _rule=rule, _missing=missing))
    return out


def interp_check(var="1/n"):
    """the interpolation's control: at CONTROL_D each comparison fit's chain interpolated from its other states against
    its state there; True when every difference is within CONTROL_TOL"""
    states, by_dir = chain_states()
    held = {d: held_of(d) for d in by_dir}
    chains = fit_chains(states, by_dir, held)
    bad, n = 0, 0
    for f, lab in FITS.items():
        for D in CONTROL_D:
            at = [p for p in chains.get(f, []) if abs(p[0] - D) < TOL_D]
            ip = interp(chains.get(f, []), D, var)
            n += 1
            if not at or ip is None:
                bad += 1
                print(f"DIFFERS: {lab} D {D}: {'no state' if not at else 'not bracketed'}")
                continue
            d = float(ip[0] - at[0][1])
            ok = abs(d) <= CONTROL_TOL
            bad += not ok
            print(f"  {'ok  ' if ok else 'DIFFERS:'} {lab} D {D}: interpolated ({var}, {ip[1]} .. {ip[2]}) - state"
                  f" = {d:+.3e}")
    print(f"verify: {n - bad} of {n} interpolated values within {CONTROL_TOL:g} of their states")
    return bad == 0


def held_of(folder):
    """how a run holds the harmonics: ("fit", its file) for --held_fit, else ("trend", its trend; None: held constant,
    the runs before --trend)"""
    f = os.path.join(RAW, folder, "anm_run.jsonl")
    r = json.loads(open(f).readline()) if os.path.exists(f) else {}
    return ("fit", r["held_fit"]) if r.get("held_fit") else ("trend", r.get("trend"))


def lineage_check(folder, seg, src, states):
    """each state of the segment is an accepted step of the folder's anm_run.jsonl from the state before it (the
    first from the run's start state)"""
    f = os.path.join(RAW, folder, "anm_run.jsonl")
    if not os.path.exists(f):
        sys.exit(f"chain: {folder} has no anm_run.jsonl")
    steps = []
    for r in records(os.path.relpath(f, RAW)):
        for a in r.get("attempts", []):
            if a.get("accepted"):
                steps.append((r["D0"], a["D"]))
    prev = mp.mpf(json.loads(str(np.load(os.path.join(RAW, src))["meta"]))["D"]) if os.path.exists(os.path.join(RAW, src)) else None
    for rel in seg:
        D = states[rel][0]["D"]
        ok = any(abs(d1 - D) < TOL_D and (prev is None or abs(d0 - prev) < TOL_D) for d0, d1 in steps)
        if not ok:
            sys.exit(f"chain: {rel} is not an accepted step from D {prev} in {f}")
        prev = D


def published():
    """data/published_delta.csv by D (6 decimals): its rows (reference, value as printed, stated uncertainty)"""
    pub = defaultdict(list)
    for line in open(os.path.join(HERE, "data", "published_delta.csv")):
        if line.startswith("#") or line.startswith("D,"):
            continue
        d, v, u, ref = line.strip().split(",")
        pub[round(float(d), 6)].append((ref, v, float(u)))
    return pub


def published_cols(r, pub):
    """the most precise published value at the row's D: reference, value, and this row's Delta minus it"""
    hit = pub.get(round(float(r["D"]), 6))
    if not hit:
        return dict(published_ref="", published_Delta="", published_diff="")
    ref, v, _ = min(hit, key=lambda t: t[2])
    diff = total([r[f"Delta_q{i}"] for i in range(4)]) - mp.mpf(v)
    return dict(published_ref=ref, published_Delta=v, published_diff=format(float(diff), ".2e"))


def fit_span(rows):
    """the D range of the chain_fit rows"""
    fit = [float(r["D"]) for r in rows if r["kind"] == "chain_fit"]
    return (min(fit), max(fit)) if fit else (np.inf, -np.inf)


def replaced(r, span):
    """a row that chain_fit replaces: the chain's at or below its frontier, and FIT_REPLACES' inside its span"""
    D = float(r["D"])
    if r["kind"] == "chain":
        return D <= span[1] + TOL_D
    return r["source"].startswith(FIT_REPLACES) and span[0] - TOL_D <= D <= span[1] + TOL_D


def row_M(r):
    """the angular resolution M of a row: its state's meta M when the row names a state (qd, pinned, chain_fit, chain,
    direct), the M of a dd row's run name (lowD-M384), else empty (the other dd runs' sources do not state it, and a
    series row is a fit)"""
    if r.get("state"):
        z = np.load(os.path.join(RAW, r["state"]))
        return str(json.loads(str(z["meta"])).get("M", ""))
    m = re.search(r"M(\d+)", r["source"].partition(":")[2]) if r["kind"] == "dd" else None
    return m.group(1) if m else ""


_RECS = {}


def _recs(f):
    """the records of a raw jsonl file, read once"""
    if f not in _RECS:
        _RECS[f] = records(f)
    return _RECS[f]


def _wall(r):
    """a record's wall time in seconds, as text with one decimal, or empty"""
    v = r.get("seconds") if r else None
    return "" if v is None else f"{float(v):.1f}"


def chain_wall(r):
    """an anm_run.py step's wall time: its series coefficients (t_coef) and every corrector attempt (t_corr, with the
    attempt's re-seed seconds), or empty when the record states none"""
    if r.get("t_coef") is None:
        return ""
    t = float(r["t_coef"])
    for a in r.get("attempts") or []:
        t += float(a.get("t_corr") or 0.0) + float((a.get("reseed") or {}).get("seconds") or 0.0)
    return f"{t:.1f}"


def row_seconds(r):
    """the wall-clock seconds of the solve that produced a row's value, from its source record: a dd row's from
    delta_dd.csv (export_dd.py carries its record's seconds; the cloud runs' records are lost); a qd row's from the raw
    record its source names (file:state); a pinned row's from its pin file's record at that D; a chain_fit or chain
    row's from its state's anm_run.py step (chain_wall); a ladder record's direct row from data/ladder_seconds.csv (its
    stage logs' finished steps, ladder_seconds.py); empty for #1088's other direct rows (form S's records state clock
    times, not durations) and a series row (a fit). One solve from its predecessor in D, not the continuation that led
    there"""
    k, src = r["kind"], r["source"]
    if k == "dd":
        if not DD_SECONDS:                                  # --verify reads delta_dd.csv here, not by dd_rows()
            for x in csv.DictReader(open(os.path.join(HERE, "data", "delta_dd.csv"))):
                DD_SECONDS[(round(float(x["D"]), 6), x["run"])] = x.get("seconds") or ""
        run = src.partition(":")[2]
        return DD_SECONDS.get((round(float(r["D"]), 6), run), "")
    if k == "qd":
        f, _, st = src.partition(":")[2].partition(":")
        recs = _recs(f)
        hit = [x for x in recs if st and x.get("state") == st] or ([] if st else recs[-1:])
        return _wall(hit[-1]) if hit else ""
    if k == "pinned":
        f, _, d = src.rpartition(":D")
        hit = [x for x in _recs(f) if round(x["D"], 6) == round(float(d), 6)]
        return _wall(hit[-1]) if hit else ""
    if k in ("chain_fit", "chain") and r.get("state"):
        d = os.path.dirname(r["state"])
        m = json.loads(str(np.load(os.path.join(RAW, r["state"]))["meta"]))
        # the step that produced the state: its accepted attempt reached the state's D (D0 is where the step began)
        if not os.path.exists(os.path.join(RAW, d, "anm_run.jsonl")):
            return ""                       # a state outside an anm_run.py folder (the --mutate=rank control hands a ladder record's row this kind)
        hit = [x for x in _recs(os.path.join(d, "anm_run.jsonl"))
               if any(a.get("accepted") and (a.get("D_str") == m.get("D_str")
                                             or round(float(a.get("D", -1)), 9) == round(float(m["D"]), 9))
                      for a in x.get("attempts") or [])]
        return chain_wall(hit[-1]) if hit else ""
    if k == "direct" and "/ladder_records/" in src:
        if not LADDER_SECONDS:
            for x in csv.DictReader(open(os.path.join(HERE, "data", "ladder_seconds.csv"))):
                LADDER_SECONDS[round(float(x["D"]), 6)] = x["seconds"]
        return LADDER_SECONDS.get(round(float(r["D"]), 6), "")
    return ""


LADDER_RANK = 2.5       # a ladder record's direct row (err_sum, first order to k*) outranks the chain_fit rows at its D (their weak pivot err is 1e-6 to 1.5)


def row_rank(r):
    return LADDER_RANK if r["kind"] == "direct" and r["err_kind"].startswith("ladder err_sum") else RANK[r["kind"]]


LADDER_BAND = os.path.join(HERE, "data", "ladder_fit_band.csv")
REPLACED_OUT = os.path.join(HERE, "data", "delta_replaced.csv")   # the chain_fit rows a ladder row outranks at their D, as the table had them
REPLACED = []                                                      # build() fills it


def ladder_band():
    """data/ladder_fit_band.csv's rows ([] where it does not exist): the ladder fit's Delta and E at each D, written by
    i1087/ladder_band.py from i1087/predict.py's output; use "row" is a weak row of the band it replaces, "check" a D with a direct solve"""
    return list(csv.DictReader(open(LADDER_BAND))) if os.path.exists(LADDER_BAND) else []


def ladder_input(rows):
    """the fingerprint of the ladder records the band file was predicted from: the table's direct rows of I1098-mac-a/ladder_records"""
    import hashlib
    sel = sorted((float(r["D"]), r["D"], r["Delta"], r["err"]) for r in rows
                 if r["kind"] == "direct" and r["source"].startswith("I1098-mac-a/ladder_records/"))
    return hashlib.sha1("\n".join(f"{D}|{x}|{e}" for _, D, x, e in sel).encode()).hexdigest()[:12]


def ladder_fit_rows():
    """the ladder_fit rows of the table (use "row" of data/ladder_fit_band.csv): Delta the ladder fit's value, err its E at that D"""
    out = []
    for r in ladder_band():
        if r["use"] == "row":
            with mp.workprec(1200):
                q = parts4(mp.mpf(r["Delta"]))
            out.append(dict(D=r["D"], Delta_q0=q[0], Delta_q1=q[1], Delta_q2=q[2], Delta_q3=q[3], kind="ladder_fit",
                            err=f"{float(r['E']):.1e}", err_kind="ladder fit", source="data/ladder_fit_band.csv:predict", state="",
                            _terms={"ladder fit": float(r["E"])}, _rule="max"))
    return out


LADDER_D_ROWS = ("400.0", "2828.4271247461903", "5656.854249492381")   # the held-bias rows, which --verify re-evaluates beside the check D


def replaceable(old, new, in_band=False):
    """a row the ladder fit takes over, which delta_replaced.csv keeps: a chain_fit row under any better row, a series row under a ladder_fit
    row or, at a D of data/ladder_fit_band.csv, a direct one (a check), a held-bias direct row under a ladder_fit row"""
    return old["kind"] == "chain_fit" or (old["kind"] == "series" and in_band and new["kind"] in ("ladder_fit", "direct")) or (
        new["kind"] == "ladder_fit" and old["kind"] == "direct" and old["err_kind"].startswith("held bias"))


def build():
    dd = dd_rows()
    dmax = max(float(r["D"]) for r in dd)
    chain, fits = chain_rows()
    span = fit_span(chain)
    rows, lost, lost_D = {}, [], set()
    band_D = {round(float(x["D"]), 9) for x in ladder_band()}
    for r in (qd_rows() + dd + [r for r in pinned_rows(dmax) if not replaced(r, span)] + chain + direct_rows()
              + ladder_fit_rows() + series_rows()):
        k = round(float(r["D"]), 9)
        if k not in rows or row_rank(r) < row_rank(rows[k]):
            if k in rows and replaceable(rows[k], r, k in band_D):
                lost.append((rows[k], r["kind"]))
                lost_D.add(k)
            rows[k] = r
        elif replaceable(r, rows[k], k in band_D) and k not in lost_D:       # one replaced row per D: the one the table had
            lost.append((r, rows[k]["kind"]))
            lost_D.add(k)
    sc = series_csv()
    lost_rows = [r for r, by in lost if by in ("ladder_fit", "direct")]        # D 245.6366's chain_fit row is in track C's data, a direct row now holds its D
    if sc and sc[0]["input"] != series_input(rows.values(), lost_rows):
        print(f"series: data/delta_series.csv was fitted on other rows (input {sc[0]['input']}, the table's"
              f" {series_input(rows.values(), lost_rows)}); rerun track_c.py csv, then this export", flush=True)
    pub = published()
    full = lambda r: {**{c: v for c, v in r.items() if not c.startswith("_")}, **err_columns(r), **published_cols(r, pub),   # noqa: E731
                      "M": row_M(r), "seconds": row_seconds(r), "Delta": delta_str(r)}
    REPLACED[:] = sorted(({**full(r), "replaced_by": by} for r, by in lost if by in ("ladder_fit", "direct")), key=lambda r: float(r["D"]))
    return [full(rows[k]) for k in sorted(rows)], fits


def verify(rows, mutate=""):
    """each row against the source it names, read anew; the chains' err and data/delta_fits.csv rebuilt"""
    ftab = list(csv.DictReader(open(FITS_OUT))) if os.path.exists(FITS_OUT) else []
    if mutate in ("fits", "fits_table"):
        # the first row with an interpolated fit and another fit's direct difference: that difference only, as an
        # export comparing at equal D only writes it
        hit = next(((r, t) for r in rows if r["kind"] == "chain_fit" and r["err_kind"].endswith(" interp")
                    for t in ftab if t["D"] == r["D"] and "direct" in (t[f"how_{x}"] for x in FITS.values())), None)
        if hit is None:
            print("no interpolated fits rows, so nothing to mutate")
            sys.exit(2)
        r, t = hit
        lab = r["err_kind"].split()[1]
        if mutate == "fits":
            other = next(x for x in FITS.values() if x != lab and t[f"how_{x}"] == "direct")
            r["err"], r["err_kind"] = f"{abs(float(t[f'diff_{other}'])):.1e}", f"fits {other}"
            print(f"mutated: the chain_fit row at D {r['D']} given err {r['err']} ({r['err_kind']}), {lab} left out")
        else:
            t.update({f"{c}_{lab}": "" for c in ("diff", "how", "states")})
            print(f"mutated: the {lab} entry of delta_fits.csv at D {r['D']} dropped")
    elif mutate == "unconverged":
        # the first continuation row whose err is the unconverged rule's: given the checks' size alone, as before #1178 M4
        r = next((r for r in rows if r["kind"] == "dd" and r["err_kind"] == "unconverged"), None)
        if r is None:
            print("no unconverged rows, so nothing to mutate")
            sys.exit(2)
        import err_rules
        r["err"], r["err_kind"] = format(err_rules.check_size(float(r["D"])), ".0e"), "check"
        print(f"mutated: the dd row at D {r['D']} given the checks' size alone")
    elif mutate == "projector":
        # the first row whose err is the projector's: given its old err (the runs' or none), as without the shift
        r = next((r for r in rows if r["err_kind"].startswith("projector")), None)
        if r is None:
            print("no projector rows, so nothing to mutate")
            sys.exit(2)
        r["err"], r["err_kind"] = "", ""
        print(f"mutated: the chain_fit row at D {r['D']} without its projector err")
    elif mutate in ("pinned_qd", "gap", "neighbours", "qd_neighbours", "dm_neighbours", "one_sided"):
        # a quad-double pinned row as its first two parts only; a dd-qd gap or pins neighbours row without its err
        # (as before #756 and #759); a qd row with one start, a dd row at one M without its err (as before #764)
        test = {"pinned_qd": lambda r: r["kind"] == "pinned" and r["Delta_q2"],
                "gap": lambda r: base_kind(r["err_kind"]) == "dd-qd gap",
                "neighbours": lambda r: r["kind"] == "pinned" and base_kind(r["err_kind"]).endswith(" neighbours"),
                "qd_neighbours": lambda r: r["err_kind"] == "starts neighbours",
                "dm_neighbours": lambda r: r["err_kind"] == "dM neighbours",
                "one_sided": lambda r: r["err_kind"] == "dM neighbours one-sided"}[mutate]
        r = next((r for r in rows if test(r)), None)
        if r is None:
            print(f"no {mutate} rows, so nothing to mutate")
            sys.exit(2)
        if mutate == "pinned_qd":
            r["Delta_q2"] = r["Delta_q3"] = ""
        else:
            r["err"] = r["err_kind"] = ""
        print(f"mutated: the {mutate} row at D {r['D']}")
    elif mutate in ("cut_qd", "cut_pinned"):
        # the first qd or pinned row with the freezing cut in its err, as an export before #1176 wrote it
        kind = mutate[4:]
        r = next((r for r in rows if r["kind"] == kind and r["err_kind"].endswith(freezing_cut.SUFFIX)), None)
        if r is None:
            print(f"no {kind} rows with the cut, so nothing to mutate")
            sys.exit(2)
        was = max(float(r["err"]) - freezing_cut.at(float(r["D"])), 0.0)
        r["err"], r["err_kind"] = f"{was:.1e}", base_kind(r["err_kind"])
        print(f"mutated: the {kind} row at D {r['D']} without the freezing cut")
    elif mutate == "cut_back":
        # the first kfreeze 21 row with the freezing cut in its err again, the err the qd rows had before they took it
        r = next(r for r in rows if r["kind"] == "qd" and r["source"].startswith("data/delta_kf21.csv:"))
        r["err"], r["err_kind"] = f"{float(r['err']) + freezing_cut.at(float(r['D'])):.1e}", r["err_kind"] + freezing_cut.SUFFIX
        print(f"mutated: the kfreeze 21 row at D {r['D']} given the freezing cut in its err")
    elif mutate == "kf21":
        # the first row that takes the kfreeze 21 value with the kfreeze 13 value and err that data/delta_qd.csv gives it
        q = {x["D"]: x for x in csv.DictReader(open(os.path.join(HERE, "data", "delta_qd.csv")))}
        r = next(r for r in rows if r["source"].startswith("data/delta_kf21.csv:") and r["D"] in q)
        r.update({f"Delta_q{i}": q[r["D"]][f"Delta_q{i}"] for i in range(4)}, err=cut(r["D"], q[r["D"]]["err"], "kernel")[0],
                 err_kind="kernel + cut")
        print(f"mutated: the kfreeze 21 row at D {r['D']} with its kfreeze 13 value")
    elif mutate == "onestep":
        r = next(r for r in rows if base_kind(r["err_kind"]) == kf21_rows.ONESTEP)
        r["err_kind"] = "kernel" + freezing_cut.SUFFIX
        print(f"mutated: the one-step row at D {r['D']} labelled kernel + cut")
    elif mutate == "cross":
        # the first shared waypoint of T75's pin 7 and T73's pin 5 as T73's pin 5 alone, as before #759
        p7, p5 = PINNED[0][0][1], PINNED[0][1][0]
        r = next((r for r in rows if r["source"].startswith(p7 + ":") and base_kind(r["err_kind"]) == "pins"
                  and any(abs(x["D"] - float(r["D"])) < TOL_D for x in records(p5) if "Delta_full1" in x)), None)
        if r is None:
            print("no cross-run waypoints, so nothing to mutate")
            sys.exit(2)
        s = next(x for x in records(p5) if "Delta_full1" in x and abs(x["D"] - float(r["D"])) < TOL_D)
        r.update(Delta_q0=fmt(s["Delta_full1"]), Delta_q1=fmt(s["Delta_full1_lo"]), err="", err_kind="",
                 source=f"{p5}:D{s['D']}", state=pinned_state(p5, s))
        print(f"mutated: the cross-run waypoint at D {r['D']} as {r['source']} without an err")
    elif mutate == "half":
        # the first chain_fit row whose fits are all interpolated (a half step of the backbone) without its err, as an
        # export interpolating only from D 191.5 writes it
        half = {t["D"] for t in ftab if all(t[f"how_{x}"] == "interp" for x in FITS.values())}
        r = next((r for r in rows if r["kind"] == "chain_fit" and r["D"] in half), None)
        if r is None:
            print("no half-step rows, so nothing to mutate")
            sys.exit(2)
        r["err"] = r["err_kind"] = ""
        print(f"mutated: the chain_fit row at D {r['D']} without its err")
    elif mutate == "weak_pivot":
        # K halved: every weak-pivot row's err halved (WP_K / p_min exceeds twice the fits term at every such row)
        wp = [r for r in rows if r["err_kind"] == "weak pivot"]      # none are left in the table once the ladder fit holds their D: delta_replaced.csv's, below
        for r in wp:
            r["err"] = f"{float(r['err']) / 2:.1e}"
        print(f"mutated: the {len(wp)} weak pivot rows' err halved (K {WP_K / 2:.1e}), and those of data/delta_replaced.csv")
    elif mutate == "ladder_fit":
        # the first ladder_fit row's err ten times too small, as a file written with another E would give
        r = next((r for r in rows if r["kind"] == "ladder_fit"), None)
        if r is None:
            print("no ladder_fit rows, so nothing to mutate")
            sys.exit(2)
        r["err"] = f"{float(r['err']) / 10:.1e}"
        print(f"mutated: the ladder_fit row at D {r['D']} given err {r['err']}")
    elif mutate == "rank":
        # a ladder record's D held by a chain_fit row, as an export without LADDER_RANK writes it
        ld = {round(float(x["D_str"]), 9) for _, x in direct_records() if x.get("method") == "ladder" and x.get("err_sum") is not None}
        r = next((r for r in rows if r["kind"] == "direct" and round(float(r["D"]), 9) in ld), None)
        if r is None:
            print("no ladder rows, so nothing to mutate")
            sys.exit(2)
        r["kind"] = "chain_fit"
        print(f"mutated: the ladder record's row at D {r['D']} given the kind chain_fit")
    elif mutate == "supersede":
        # a superseded record's row, as an export that ignores the supersedes field writes it (#1235)
        new = {src: x for src, x in direct_records() if x.get("supersedes")}
        r = next((r for r in rows if r["kind"] == "direct" and r["source"] in new), None)
        if r is None:
            print("no superseding records, so nothing to mutate")
            sys.exit(2)
        old = new[r["source"]]["supersedes"]
        f, n = old.rsplit(":", 1)
        x = json.loads(open(os.path.join(RAW, f)).readlines()[int(n) - 1])
        r["source"], r["err"] = old, f"{x['err_sum']:.1e}"
        print(f"mutated: the direct row at D {r['D']} given the superseded record {old} (err {r['err']})")
    elif mutate == "held":
        r = [r for r in rows if r["kind"] == "chain_fit"][-1]
        r["kind"] = "chain"
        print(f"mutated: the chain_fit row at D {r['D']} labelled chain")
    elif mutate == "t85":
        r = next(r for r in rows if r["kind"] == "chain_fit")
        r["source"] = f"{FIT_REPLACES[0]}x80.jsonl:D{r['D']}"
        print(f"mutated: the chain_fit row at D {r['D']} given the source {r['source']}")
    elif mutate == "frontier" and any(r["kind"] == "chain" for r in rows):
        r = next(r for r in rows if r["kind"] == "chain")
        r["D"] = fmt(max(float(x["D"]) for x in rows if x["kind"] == "chain_fit") - 1)
        print(f"mutated: the first chain row moved to D {r['D']}")
    elif mutate == "frontier":
        # chain_fit replaces every chain row, so the chain's last row is put back
        r = [x for x in chain_rows(keep=True, quiet=True)[0] if x["kind"] == "chain"][-1]
        rows.append({**r, **published_cols(r, published())})
        print(f"mutated: the chain row at D {r['D']}, below the frontier, put back")
    elif mutate == "M":
        r = next(r for r in rows if r.get("M"))
        r["M"] = str(int(r["M"]) + 1)
        print(f"mutated: the M of the {r['kind']} row at D {r['D']}")
    elif mutate == "seconds":
        r = next(r for r in rows if r.get("seconds"))
        r["seconds"] = f"{float(r['seconds']) + 1.0:.1f}"
        print(f"mutated: the seconds of the {r['kind']} row at D {r['D']}")
    elif mutate == "Delta":
        r = rows[0]
        ps = [float(r[f"Delta_q{i}"]) for i in range(4) if r[f"Delta_q{i}"] != ""]
        with mp.workprec(1200):
            last = next(p for p in reversed(ps) if p != 0.0)
            r["Delta"] = mp.nstr(mp.mpf(r["Delta"]) + 4 * mp.mpf(float(np.spacing(abs(last)))), len(r["Delta"]),
                                 strip_zeros=False)
        print(f"mutated: the Delta of the {r['kind']} row at D {r['D']} by four ulps of its last part")
    elif mutate == "columns":
        # the first term of the first dd row's err_terms ten times as large: the columns no longer follow from the source
        r = next(r for r in rows if r["kind"] == "dd" and r["err_terms"])
        name, cls, v = r["err_terms"].split(";")[0].rsplit(":", 2)
        r["err_terms"] = r["err_terms"].replace(f"{name}:{cls}:{v}", f"{name}:{cls}:{float(v) * 10:.1e}", 1)
        print(f"mutated: the err_terms of the dd row at D {r['D']}, {name} ten times as large")
    elif mutate == "missing":
        # the missing entry of the first row that has one dropped (a continuation row's, "unconverged")
        r = next(r for r in rows if ";missing:" in r["err_terms"])
        r["err_terms"] = r["err_terms"].partition(";missing:")[0]
        print(f"mutated: the missing entry of the {r['kind']} row at D {r['D']} dropped")
    elif mutate == "tau_gamma":
        pass    # the best row's gamma of gamma_tau_lowD.csv, shifted in verify_tau
    elif mutate == "replaced_file":
        pass    # the first row of data/delta_replaced.csv dropped, below
    elif mutate == "ladder_D":
        pass    # the band's rows re-evaluated at the double of D, not its decimal, below
    elif mutate == "series":
        pass    # the Delta of the first series row of data/delta_replaced.csv moved, below (no series row is left in the table)
    elif mutate and not any(r["kind"] == mutate for r in rows):
        print(f"no {mutate} rows, so nothing to mutate")
        sys.exit(2)
    elif mutate:
        r = next(r for r in rows if r["kind"] == mutate)
        r["Delta_q1"] = fmt(float(r["Delta_q1"]) + np.spacing(float(r["Delta_q1"])))
        print(f"mutated: {mutate} row at D {r['D']}")
    bad = 0
    pub = published()
    dd = {r["D"]: r for r in csv.DictReader(open(os.path.join(HERE, "data", "delta_dd.csv")))}
    qd = {r["D"]: r for r in csv.DictReader(open(os.path.join(HERE, "data", "delta_qd.csv")))}
    kf21 = kf21_rows.qd_rows()
    # the err of the qd rows and of the low-D dd rows rebuilt from delta_qd.csv and the per-M rows of delta_dd_lowD.csv:
    # the change from the next lower M, or the rule for a D solved at one M (#764)
    qerr = qd_err(list(qd.values()))
    import export_lowD
    lowd = list(csv.DictReader(open(os.path.join(HERE, "data", "delta_dd_lowD.csv"))))
    lerr = {k: (f"{v:.1e}", ek) for k, (v, ek) in export_lowD.neighbour_err(lowd).items()}
    lerr.update({float(r["D"]): (format(abs(float(r["change_from_lower_M"])), ".1e"), "dM") for r in lowd
                 if r["best"] == "1" and r["change_from_lower_M"]})
    # the pinned rows rebuilt, for their err (rules (a) and (b)); where two runs share a D, the first, as build() keeps
    pin = {}
    for r in pinned_rows(max(float(x) for x in dd)):
        pin.setdefault(r["D"], r)
    recs = {}
    drecs = drows = None
    sc = series_csv()
    ser = {r["D"]: r for r in sc if r["use"] == "row"}
    lfb = {r["D"]: r for r in ladder_band() if r["use"] == "row"}
    for r in rows:
        parts = [r[f"Delta_q{i}"] for i in range(4)]
        if r["kind"] in ("dd", "qd"):
            s = dd[r["D"]] if r["kind"] == "dd" else kf21.get(r["D"]) or qd[r["D"]]
            want = [s["Delta_hi"], s["Delta_lo"], "", ""] if r["kind"] == "dd" else [s[f"Delta_q{i}"] for i in range(4)]
            w = (((s["err"], s["err_kind"]) if r["D"] in kf21 else qerr[r["D"]]) if r["kind"] == "qd"
                 else lerr.get(float(r["D"]), ("", "")) if s["run"].startswith("lowD-") else (s["Delta_err"], s["err_kind"]))
            if (r["err"], r["err_kind"]) != w:
                bad += 1
                print(f"DIFFERS: {r['kind']} D {r['D']}: err {r['err']} ({r['err_kind']}) against {w}")
        elif r["kind"] == "pinned":
            f, _, d = r["source"].partition(":D")
            if f not in recs:
                recs[f] = {repr(x["D"]): x for x in records(f) if "Delta_full1" in x or "correction_q" in x}
            s = recs[f][repr(float(d))]
            want = parts4(full1_qd(s)) if "correction_q" in s else \
                [fmt(s["Delta_full1"]), fmt(s["Delta_full1_lo"]), "", ""]
            w = pin.get(r["D"])
            if w is None or (r["err"], r["err_kind"], r["source"]) != (w["err"], w["err_kind"], w["source"]):
                bad += 1
                print(f"DIFFERS: pinned D {r['D']}: err {r['err']} ({r['err_kind']}) from {r['source']} against"
                      f" {w and (w['err'], w['err_kind'], w['source'])}")
        elif r["kind"] == "direct":
            if drows is None:
                drecs = dict(direct_records())
                drows = {x["D"]: x for x in direct_rows()}
            s = drecs.get(r["source"])
            want = direct_delta(s) if s else ["?"] * 4
            w = drows.get(r["D"])
            if not s or w is None or (r["err"], r["err_kind"], r["source"], r["state"]) != (
                    w["err"], w["err_kind"], w["source"], w["state"]) or (r["state"] and direct_state(
                    r["source"], s) != r["state"]):
                bad += 1
                print(f"DIFFERS: direct D {r['D']}: err {r['err']} ({r['err_kind']}) from {r['source']}, state"
                      f" {r['state']} against {w and (w['err'], w['err_kind'], w['source'], w['state'])}")
        elif r["kind"] == "ladder_fit":
            s = lfb.get(r["D"])
            with mp.workprec(1200):
                want = parts4(mp.mpf(s["Delta"])) if s else ["?"] * 4
            if not s or (r["err"], r["err_kind"], r["source"]) != (f"{float(s['E']):.1e}", "ladder fit", "data/ladder_fit_band.csv:predict"):
                bad += 1
                print(f"DIFFERS: ladder_fit D {r['D']}: err {r['err']} ({r['err_kind']}) against {s and s['E']}")
        elif r["kind"] == "series":
            s = ser.get(r["D"])
            want = [s["Delta_q0"], s["Delta_q1"], "", ""] if s else ["?"] * 4
            if not s or (r["err"], r["err_kind"], r["source"]) != (s["E"], s["err_kind"], "data/delta_series.csv:track_c"):
                bad += 1
                print(f"DIFFERS: series D {r['D']}: err {r['err']} ({r['err_kind']}) against {s and (s['E'], s['err_kind'])}")
        else:
            want = load_state(r["state"])[1]
            h = held_of(os.path.dirname(r["state"]))[0]
            if h != HELD[r["kind"]]:
                bad += 1
                print(f"DIFFERS: {r['kind']} D {r['D']}: its run holds the harmonics on a {h}")
        pc = published_cols({**r, **{f"Delta_q{i}": want[i] for i in range(4)}}, pub)
        if parts != want or any(r[k] != v for k, v in pc.items()):
            bad += 1
            print(f"DIFFERS: {r['kind']} D {r['D']}: {parts} against {want}, published {pc}")
    # chain_fit replaces the chain up to its frontier, and FIT_REPLACES' rows inside its span
    span = fit_span(rows)
    low = [f"{r['kind']} {r['D']} {r['source']}" for r in rows if replaced(r, span)]
    if low:
        bad += len(low)
        print(f"DIFFERS: {len(low)} rows that chain_fit replaces (span {span}): {low[:3]}")
    # the chains' err and err_kind, and every row of data/delta_fits.csv, rebuilt from the states
    crow, cfits = chain_rows(quiet=True)
    want = {r["D"]: r for r in crow}
    for r in rows:
        w = want.get(r["D"]) if r["kind"] in HELD else None
        if w and (r["err"], r["err_kind"]) != (w["err"], w["err_kind"]):
            bad += 1
            print(f"DIFFERS: {r['kind']} D {r['D']}: err {r['err']} ({r['err_kind']}) against {w['err']}"
                  f" ({w['err_kind']})")
    # the err_terms columns of every row, rebuilt from its source with the err above (#1178 section 6)
    if drows is None and any(r["kind"] == "direct" for r in rows):
        drows = {x["D"]: x for x in direct_rows()}
    again = {}
    for rr in dd_rows() + qd_rows() + list(pin.values()) + crow + list((drows or {}).values()) + ladder_fit_rows() + series_rows():
        again.setdefault((rr["kind"], rr["D"]), err_columns(rr))
    for r in rows:
        w = again.get((r["kind"], r["D"]))
        if w is None or any(r.get(c) != w[c] for c in ERR_COLS):
            bad += 1
            print(f"DIFFERS: {r['kind']} D {r['D']}: err_terms {r.get('err_terms')!r} against {w and w['err_terms']!r}")
    have = {t["D"]: t for t in ftab}
    for t in cfits:
        if have.pop(t["D"], None) != t:
            bad += 1
            print(f"DIFFERS: delta_fits.csv D {t['D']}: against {t}")
    for d in have:
        bad += 1
        print(f"DIFFERS: delta_fits.csv D {d}: no chain_fit row has it")
    # the series rows: each of data/delta_series.csv's in the table, fitted on the table's rows up to SERIES_DMAX
    if sc:
        # a series row is left out only where a row of higher rank holds its D (a direct solve)
        miss = sorted((d for d in ser if not any(abs(float(r["D"]) - float(d)) < TOL_D for r in rows)), key=float)
        if miss:
            bad += len(miss)
            print(f"DIFFERS: {len(miss)} series rows of data/delta_series.csv not in the table: {miss[:3]}")
        repl = list(csv.DictReader(open(REPLACED_OUT))) if os.path.exists(REPLACED_OUT) else []      # compared with its sources below
        if sc[0]["input"] != series_input(rows, repl):
            bad += 1
            print(f"DIFFERS: data/delta_series.csv was fitted on other rows (input {sc[0]['input']}, the table's"
                  f" {series_input(rows, repl)}): rerun track_c.py csv")
    # the ladder_fit rows: each "row" of data/ladder_fit_band.csv holds its D in the table (its own row, or a direct solve's), and the file was
    # predicted from the ladder records the table holds
    band = ladder_band()
    if band:
        miss = [x["D"] for x in band if x["use"] == "row" and not any(r["D"] == x["D"] and r["kind"] in ("ladder_fit", "direct") for r in rows)]
        if miss:
            bad += len(miss)
            print(f"DIFFERS: {len(miss)} ladder_fit rows of data/ladder_fit_band.csv not in the table: {miss[:3]}")
        if band[0]["input"] != ladder_input(rows):
            bad += 1
            print(f"DIFFERS: data/ladder_fit_band.csv was predicted from other ladder records (input {band[0]['input']}, the table's"
                  f" {ladder_input(rows)}): rerun i1087/predict.py and ladder_band.py")
        # Delta is the fit's value at the exact decimal of the D string, where the direct solves are made: the check D and the held-bias rows are
        # re-evaluated there (the whole file: i1087/band_check.py), and at the double of D under --mutate=ladder_D, which must differ
        import subprocess
        pick = [x["D"] for x in band if x["use"] == "check" or x["D"] in LADDER_D_ROWS]
        at = "double" if mutate == "ladder_D" else "decimal"
        p = subprocess.run([sys.executable, os.path.join(HERE, "i1087", "band_check.py"), os.path.join(RAW, "I1098-mac-a", "ladder_records"),
                            f"--rows={','.join(pick)}", f"--at={at}"], capture_output=True, text=True)
        lines = p.stdout.splitlines()
        out = [l for l in lines if l.startswith("DIFFERS")]
        if p.returncode and not out:
            out = [f"DIFFERS: i1087/band_check.py failed: {(p.stderr.strip().splitlines() or ['no output'])[-1]}"]
        bad += len(out)
        print("\n".join(out or lines[-1:]))
        print(f"  ladder_fit: {sum(r['kind'] == 'ladder_fit' for r in rows)} rows, {sum(x['use'] == 'check' for x in band)} check D of the file hold direct solves")
    # the weak pivot's coverage (#806): past WP_FROM each chain_fit row with a series value within its err of it, and
    # every row in WP_CHECK with one
    cov = {r["D"]: total([r["Delta_q0"], r["Delta_q1"]]) for r in sc if r["use"] == "chain"}
    # the rows past WP_FROM are the table's and data/delta_replaced.csv's: the ladder fit holds their D, their err is the chain's own
    repl_wp = list(csv.DictReader(open(REPLACED_OUT))) if os.path.exists(REPLACED_OUT) else []
    for r in repl_wp:
        if mutate == "weak_pivot" and r["err_kind"] == "weak pivot":
            r["err"] = f"{float(r['err']) / 2:.1e}"
    past = [r for r in rows + repl_wp if r["kind"] == "chain_fit" and float(r["D"]) > WP_FROM + TOL_D]
    ncov, worst = 0, (0.0, None)
    for r in past:
        if r["D"] not in cov:
            if WP_CHECK[0] - TOL_D <= float(r["D"]) <= WP_CHECK[1] + TOL_D:
                bad += 1
                print(f"DIFFERS: chain_fit D {r['D']}: no series value to check its err against")
            continue
        d = abs(float(total([r[f"Delta_q{i}"] for i in range(4)]) - cov[r["D"]]))
        q = d / float(r["err"]) if r["err"] else float("inf")
        worst = max(worst, (q, r["D"]))
        if q > 1:
            bad += 1
            print(f"DIFFERS: chain_fit D {r['D']}: |chain - series| {d:.2e} above its err {r['err']} ({r['err_kind']})")
        else:
            ncov += 1
    if past:
        print(f"  weak pivot: {ncov} of {len(past)} chain_fit rows past {WP_FROM} within their err of the series;"
              f" largest |chain - series|/err {worst[0]:.3f} at D {worst[1]}")
    nM = 0
    for r in rows:
        want = row_M(r)
        nM += bool(want)
        if r.get("M", "") != want:
            bad += 1
            print(f"DIFFERS: {r['kind']} D {r['D']}: M {r.get('M', '')!r} against its source's {want!r}")
    print(f"  M: {nM} of {len(rows)} rows carry it from their source")
    nS = 0
    for r in rows:
        want = row_seconds(r)
        nS += bool(want)
        if r.get("seconds", "") != want:
            bad += 1
            print(f"DIFFERS: {r['kind']} D {r['D']}: seconds {r.get('seconds', '')!r} against its source's {want!r}")
    print(f"  seconds: {nS} of {len(rows)} rows carry it from their source")
    # Delta: the decimal of the parts' exact sum, equal to delta_str's and within half an ulp of the last part
    nD = 0
    for r in rows:
        ps = [r[f"Delta_q{i}"] for i in range(4)]
        last = next(float(p) for p in reversed(ps) if p != "" and float(p) != 0.0)
        with mp.workprec(1200):
            off = abs(mp.mpf(r["Delta"]) - total(ps)) if r.get("Delta") else mp.inf
            ok = r.get("Delta") == delta_str(r) and off <= mp.mpf(float(np.spacing(abs(last)))) / 2
        nD += ok
        if not ok:
            bad += 1
            print(f"DIFFERS: {r['kind']} D {r['D']}: Delta {r.get('Delta', '')!r} against its parts' sum")
    print(f"  Delta: {nD} of {len(rows)} rows carry the decimal of their parts' sum")
    # a ladder record's D holds its direct row: the chain_fit row there, if any, is outranked (LADDER_RANK)
    ladder_D = {round(float(x["D_str"]), 9) for _, x in direct_records() if x.get("method") == "ladder" and x.get("err_sum") is not None}
    nL = 0
    for r in rows:
        if round(float(r["D"]), 9) in ladder_D:
            nL += 1
            if r["kind"] != "direct":
                bad += 1
                print(f"DIFFERS: D {r['D']} has a ladder record and the row is {r['kind']}, not direct")
    print(f"  ladder: {nL} of {len(ladder_D)} ladder records' D hold their direct row")
    # data/delta_replaced.csv: the chain_fit, series and held-bias rows a ladder row outranks, rebuilt from the chains, the series file and the solves
    build()
    keys = ("D", "Delta", "err", "err_kind", "source", "state", "replaced_by")
    got = list(csv.DictReader(open(REPLACED_OUT))) if os.path.exists(REPLACED_OUT) else []
    if mutate == "replaced_file":
        got = got[1:]
        print("mutated: the first row of data/delta_replaced.csv dropped")
    if mutate == "weak_pivot":
        for g in got:
            if g["err_kind"] == "weak pivot":
                g["err"] = f"{float(g['err']) / 2:.1e}"
    if mutate == "series":
        g = next(g for g in got if g["source"].endswith("delta_series.csv:track_c"))
        g["Delta"] = g["Delta"][:-1] + ("1" if g["Delta"][-1] != "1" else "2")
        print(f"mutated: the Delta of the series row at D {g['D']} in data/delta_replaced.csv")
    want = [{c: str(r.get(c, "")).replace("\\", "/") if c in ("source", "state") else str(r.get(c, "")) for c in keys} for r in REPLACED]
    if [{c: g[c] for c in keys} for g in got] != want:
        bad += 1
        print(f"DIFFERS: data/delta_replaced.csv holds {len(got)} rows, the chains' {len(want)} (or one differs)")
    print(f"  replaced: {len(got)} chain_fit, series and held-bias rows under a ladder row, as their sources give them")
    tbad, tn = export_lowD.verify_tau(RAW, mutate if mutate == "tau_gamma" else "")
    print(f"verify: {len(rows) - bad} of {len(rows)} rows equal their sources, {len(cfits)} rows of delta_fits.csv"
          f" rebuilt, {tn - tbad} of {tn} cells of gamma_tau_lowD.csv equal theirs")
    return bad == 0 and tbad == 0


def lam_screen(mutate=""):
    """lam_g of each chain_fit backbone state against the polynomial of degree SCREEN_DEG in 1/(D - 2) through its
    SCREEN_N nearest other backbone states; True when none departs by more than SCREEN_TOL. Other chain_fit-held states are listed against the
    backbone's polynomial at their D (information)."""
    import lam_gauge as LG
    states, by_dir = chain_states()
    held = {d: held_of(d) for d in by_dir}
    bb = backbone(states, by_dir, held, "chain_fit")

    def lam(rel):
        parts, meta = LG.load(os.path.join(RAW, rel))
        return mp.mpf(LG.lam_g(parts, meta)), mp.mpf(meta.get("D_str", repr(float(meta["D"]))))
    pts = [(rel,) + lam(rel) for rel in bb]
    if mutate == "lam":
        k = min(range(len(pts)), key=lambda i: abs(pts[i][2] - 240))
        pts[k] = (pts[k][0], pts[k][1] + mp.mpf("1e-10"), pts[k][2])
        print(f"mutated: lam_g of {pts[k][0]} + 1e-10")

    def cubic(others, D):
        near = sorted(others, key=lambda p: abs(p[2] - D))[:SCREEN_N]
        t = [1 / (p[2] - 2) for p in near]
        c = np.polyfit([float(x - 1 / (D - 2)) for x in t], [float(p[1] - near[0][1]) for p in near], SCREEN_DEG)
        return near[0][1] + mp.mpf(float(c[-1]))
    if mutate == "lam_pred":
        k = min(range(len(pts)), key=lambda i: abs(pts[i][2] - 255))
        pts[k] = (pts[k][0], pts[k][1] + mp.mpf("1e-10"), pts[k][2])
        print(f"mutated: lam_g of {pts[k][0]} + 1e-10")
    bad, npred = 0, 0
    for i, (rel, lg, D) in enumerate(pts):
        pred = os.path.join(RAW, os.path.dirname(rel), f"pred_pin3_D{float(D):.4f}.npz")
        if D > PRED_FROM and os.path.exists(pred):
            # past PRED_FROM: the state against the prediction it was corrected from, the series of the state before
            npred += 1
            d = float(lg - lam(os.path.relpath(pred, RAW))[0])
            if abs(d) > PRED_TOL:
                bad += 1
                print(f"  DEPARTS: backbone {rel} D {float(D):.4f}: lam_g - its prediction's = {d:+.2e}")
            continue
        d = float(lg - cubic(pts[:i] + pts[i + 1:], D))
        if abs(d) > SCREEN_TOL:
            bad += 1
            print(f"  DEPARTS: backbone {rel} D {float(D):.4f}: lam_g - local polynomial = {d:+.2e}")
    on = set(bb)
    flagged = []
    for rel in sorted(states, key=lambda r: states[r][0]["D"]):
        if rel in on or held[os.path.dirname(rel)] != held[os.path.dirname(bb[0])]:
            continue
        lg, D = lam(rel)
        if not pts[0][2] < D < min(pts[-1][2], PRED_FROM):
            continue
        d = float(lg - cubic(pts, D))
        if abs(d) > SCREEN_TOL:
            flagged.append((float(D), d, rel))
    for D, d, rel in flagged:
        print(f"  off the backbone (not in the table): {rel} D {D:.4f}: {d:+.2e}")
    print(f"verify: lam screen, {len(pts) - bad} of {len(pts)} backbone states within {SCREEN_TOL:.0e} of their neighbours' polynomial"
          f" or, {npred} past D {PRED_FROM}, {PRED_TOL:.0e} of their prediction's; {len(flagged)} other chain_fit-held states off"
          " the polynomial")
    return bad == 0


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict((a[2:] + "=").split("=")[:2] for a in sys.argv[1:] if a.startswith("--"))
    if not args:
        sys.exit(__doc__)
    RAW = os.path.abspath(args[0])
    if "lam_screen" in opts:
        sys.exit(0 if lam_screen(opts.get("mutate", "")) else 1)
    if "interp_check" in opts:
        sys.exit(0 if interp_check("D" if opts.get("mutate") == "interp" else "1/n") else 1)
    if "verify" in opts or "mutate" in opts:
        rows, pairing = load_table(drop=opts.get("mutate") == "companion")
        for b in pairing:
            print("DIFFERS:", b)
        ok = verify(rows, "" if opts.get("mutate") == "companion" else opts.get("mutate", ""))
        sys.exit(0 if ok and not pairing else 1)
    rows, fits = build()
    for r in rows:                      # a path in the table is a repository path: "/" on every system (Windows joins with "\\")
        for c in ("source", "state"):
            if r.get(c):
                r[c] = r[c].replace("\\", "/")
    for path, cols, rs in ((OUT, COLS, rows), (ERR_OUT, ERR_OUT_COLS, rows), (FITS_OUT, FITS_COLS, fits)):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
            w.writeheader()
            w.writerows(rs)
    with open(REPLACED_OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS + ERR_COLS + ["replaced_by"], extrasaction="ignore")
        w.writeheader()
        w.writerows({**r, **{c: r.get(c, "").replace("\\", "/") for c in ("source", "state")}} for r in REPLACED)
    print(f"{len(REPLACED)} rows -> {REPLACED_OUT}")
    print(f"{len(fits)} rows -> {FITS_OUT}")
    n = defaultdict(int)
    for r in rows:
        n[r["kind"]] += 1
    print(f"{len(rows)} rows -> {OUT} and {ERR_OUT}: " + ", ".join(f"{k} {n[k]}" for k in RANK))
    for k in RANK:
        ks = [r for r in rows if r["kind"] == k]
        if ks:
            print(f"  {k:7s} D {ks[0]['D']} to {ks[-1]['D']}")
