"""Checks, symbolically (sympy), the identity behind the chain `u2` of exb_split.py.

Along a ray s of the cone (derivatives in s), the coefficient functions of DN satisfy (cone_core.py, D = 4)
    (s beta)' = chi - 2 c beta,   chi' = kappa chi,   kappa = W - 2 chat,   c = s chat,
and a variation (delta) of them satisfies
    (s dbeta)' = dchi - 2 c dbeta - 2 beta dc,   dchi' = kappa dchi + chi dkappa,   dc = s dchat,   dkappa = dW - 2 dchat.
With u = dbeta - (beta / chi) dchi the claim is
    (s u)' = -2 c u - s beta dW,    so    dbeta = u + beta (dchi / chi),    dF = 2 (Psi beta / chi) dPsi + (Psi^2 / chi) u,
where F = Psi^2 beta / chi, and the terms in dchi and dchat of the old chain cancel.

    python3 exb_identity.py [--mutate=NAME]      prints the residual of the claim; exits 1 when it is not 0

Mutations (each must exit 1): source (the source -s beta dW replaced by -beta dW), sign (the damping +2 c u replaced by -2 c u).
"""
import sys

import sympy as sp

s = sp.symbols("s", positive=True)
beta, chi, W, chat, dW, dchat, Psi, dPsi = (sp.Function(n)(s) for n in ("beta", "chi", "W", "chat", "dW", "dchat", "Psi", "dPsi"))
dbeta, dchi = sp.Function("dbeta")(s), sp.Function("dchi")(s)
c, kappa, dc, dkappa = s * chat, W - 2 * chat, s * dchat, dW - 2 * dchat

mut = sys.argv[1].split("=")[1] if len(sys.argv) > 1 and sys.argv[1].startswith("--mutate=") else None
rules = {
    sp.Derivative(beta, s): (chi - 2 * c * beta - beta) / s,
    sp.Derivative(chi, s): kappa * chi,
    sp.Derivative(dbeta, s): (dchi - 2 * c * dbeta - 2 * beta * dc - dbeta) / s,
    sp.Derivative(dchi, s): kappa * dchi + chi * dkappa,
}
u = dbeta - beta / chi * dchi
src = beta * dW if mut == "source" else s * beta * dW
lhs = sp.diff(s * u, s).subs(rules)
rhs = (2 * c * u if mut == "sign" else -2 * c * u) - src
res = sp.simplify(lhs - rhs)
print("(s u)' + 2 c u + s beta dW =", res)

F = Psi ** 2 * beta / chi
dF_chain = 2 * Psi * beta / chi * dPsi + Psi ** 2 / chi * dbeta - Psi ** 2 * beta / chi ** 2 * dchi
dF_new = 2 * Psi * beta / chi * dPsi + Psi ** 2 / chi * u
res2 = sp.simplify(dF_chain - dF_new)
print("dF (old chain) - dF (u) =", res2)
sys.exit(0 if res == 0 and res2 == 0 else 1)
