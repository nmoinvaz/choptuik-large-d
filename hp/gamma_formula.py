"""The README's rational formula for gamma(D) (solver/formula_all.py), with no dependency on hpkernel: gamma_dd.py takes it as the starting
guess of its root search, and gamma_compare.py prints its difference from the double-double gamma."""
E = [0.5, 1.8083629635e1, 1.5241588758e2, -5.2341588541e1, 9.9259594505, -9.8386450353e1, 7.4529506074e1,
     -4.8272358903e1]
FQ = [1, 3.7683686025e1, 3.4245505235e2]


def gamma_formula(D):
    x = 1.0 / (D - 2)
    return sum(c * x ** i for i, c in enumerate(E)) / sum(c * x ** i for i, c in enumerate(FQ))
