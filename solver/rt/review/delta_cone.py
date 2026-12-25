"""delta_cone.py STATE.rts ... : Delta two ways from a state, 40 digits. Centre: 2K, K = 2 pi mu - int w3-(t,0) dt with w3- = -d3/2.
Cone: K = 2 pi mu - int w3-(t,1) dt (D^- = -d/dt at xi = 1). Own reader: sums the parts of each value in mpfr."""
import struct, sys
import gmpy2
gmpy2.get_context().precision = 200
mpf = gmpy2.mpfr
for path in sys.argv[1:]:
    L = open(path).read().split("\n")
    M = int(L[2].split()[1]); nn = len(L[3].split()) - 1
    rows = [l.split() for l in L[6:] if l.strip()]
    z = [sum((mpf(struct.unpack(">d", bytes.fromhex(v))[0]) for v in r), mpf(0)) for r in rows]
    assert len(z) == 3 * M + 7 * M * nn + 4 * M + 1
    mu = z[-1]
    pi = gmpy2.const_pi()
    d3 = z[M:2 * M]
    bn = 3 + 7 * nn
    w3c = z[(bn + 2) * M:(bn + 3) * M]
    Dc = 2 * (2 * pi * mu + pi * sum(d3, mpf(0)) / M)
    Dk = 2 * (2 * pi * mu - 2 * pi * sum(w3c, mpf(0)) / M)
    print(f"{path.split('/')[-1]:28s} M {M} Delta centre {format(Dc, '.27e')} cone {format(Dk, '.27e')} diff {format(abs(Dc - Dk), '.2e')}")
