"""The directed-rounding argument of notes/SECOND_EXISTENCE_PROOF_STEPS.md 9 (`exgaps_round.py`, parts A to E), run with the chain u2 of
`exb_split.py` in place of `cone_tail.terms`.

    python3 exb_round.py [--mutate=NAME]        the mutations of exgaps_round.py (up, cumsum, exact32, const, lowprec); exits 1 on a miss

`cone_tail.terms` is replaced by the chain u2 (`exb_split.terms_rec`), and `exgaps_round.py` runs as a script: its part A tracks the
relative error of one evaluation of B-bar through the chain on the class `Tr` (nonnegative operands only; a subtraction of two tracked
values is refused), its part B compares the chain's float64 evaluation with exact rational arithmetic. The chain u2 has no subtraction
and fewer links than the old chain, and the same operators, so the argument is the same; this run gives its numbers.
"""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cone_tail as ct  # noqa: E402
import exb_split as es  # noqa: E402

es.CHAIN = "u2"


def terms_u2(c, q, W, A, V, I, sg):
    r = es.terms_rec(c, q, W, A, V, I, sg)
    return r["nq"], r["nw"]


ct.terms = terms_u2
sys.argv[0] = os.path.join(HERE, "exgaps_round.py")
runpy.run_path(sys.argv[0], run_name="__main__")
