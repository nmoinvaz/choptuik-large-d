#!/usr/bin/env python3
"""Do python-flint's ball functions return the same bits on every platform? (#1159)

Evaluates arb and acb functions at several precisions on fixed arguments and prints, for each result, the exact midpoint and
radius as integers (mantissa and exponent). Run it on two platforms and diff the outputs:
    python3 flint_probe.py > PLATFORM.txt          diff mac.txt linux.txt          (exit 0 only if the files are equal)
Arguments include those of the M = 1 certificate's path (the ray angle 3 pi / 8 and the arc's exp(i phi0 (1 - t)) on the
grid t = k 2^-30, which is where audit_1159_t.sh found the first difference). `--selftest` checks that a changed argument
changes the output, so a diff of equal files means something.
"""
import sys

from flint import acb, arb, ctx

I = acb(0, 1)


def bits(x):
    """mid and radius of an arb as exact integers"""
    m, e = x.mid().man_exp()
    r = x.rad()
    rm, re_ = r.mid().man_exp() if r != 0 else (0, 0)
    return f"{int(m)}*2^{int(e)} +- {int(rm)}*2^{int(re_)}"


def cbits(z):
    return bits(z.real) + " | " + bits(z.imag)


def probe():
    out = []
    phi0 = arb(3) * arb.pi() / 8
    ts = [0.0, 2.0 ** -30, 0.25, 0.5 + 2.0 ** -30, 0.8991 - (0.8991 % 2.0 ** -30), 1.0 - 2.0 ** -30]
    for prec in (53, 128, 256, 320, 512, 1024):
        ctx.prec = prec
        out.append(f"prec {prec} pi {bits(arb.pi())}")
        out.append(f"prec {prec} phi0 {bits(phi0)}")
        for t in ts:
            z = I * phi0 * (1 - t)
            out.append(f"prec {prec} t {t.hex()} exp(I phi0 (1-t)) {cbits(z.exp())}")
            out.append(f"prec {prec} t {t.hex()} sin {bits(z.imag.sin())} cos {bits(z.imag.cos())}")
        for x in ("0.3", "1.7", "12.25", "-0.5"):
            a = arb(x)
            out.append(f"prec {prec} x {x} exp {bits(a.exp())}")
        for x in ("0.3", "1.7", "12.25"):
            a = arb(x)
            out.append(f"prec {prec} x {x} log {bits(a.log())} atan {bits(a.atan())} sqrt {bits(a.sqrt())} "
                       f"pow0.37 {bits(a ** arb('0.37'))}")
        w = acb("0.123", "0.456")
        out.append(f"prec {prec} acb exp {cbits(w.exp())} log {cbits(w.log())} sqrt {cbits(w.sqrt())}")
    return out


def main():
    if "--selftest" in sys.argv:
        a = "\n".join(probe())
        ctx.prec = 53
        import flint
        b = a.replace("exp(I phi0 (1-t))", "EXP")
        print("selftest:", "PASS" if a != b and a == "\n".join(probe()) else "FAIL")
        return 0
    ctx.prec = 53
    import flint
    print(f"# python-flint {flint.__version__}, FLINT {flint.__FLINT_VERSION__}")
    print("\n".join(probe()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
