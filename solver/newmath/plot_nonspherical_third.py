"""plot_nonspherical_third.py [--check]: nonspherical_third.svg, the growth rates of the nonspherical modes found on solutions 2 and 3 against D
(nonspherical_second_verdict.csv, nonspherical_third_verdict.csv; notes/NONSPHERICAL_THIRD.md).  Prints the plotted numbers; --check compares
the file with the one this would write.

The tables are made from the raw folder I1335-sph3-dh610 of choptuik-large-d-raw2 ($R; its dh170 subfolder holds the runs of solution 3
made before the crash and the stored solution 2 runs):
  python3 nonspherical_second.py collect nonspherical_third_rows.csv scalar:D4.1_x0.0005:$R/r3/s/sc_D4.1nt2048x0005_l2.csv
      scalar:D4.1_x0.0005:$R/r3/s/sc_D4.1nt2048x0005_l3.csv scalar:D4.1_x0.0005:$R/r3/s/sc_D4.1nt2048x0005_l4.csv
      scalar:D4.55_x0.0008:$R/r3/s/sc_D4.55x0008_l2.csv scalar:D4.55_x0.0016:$R/dh170/r2/s/sc_D4.55_l3.csv
      scalar:D4.55_x0.0008:$R/r3/s/sc_D4.55x0008_l4.csv scalar:D5_x0.0016:$R/r3/s/sc_D5_l2.csv scalar:D5_x0.0016:$R/dh170/r2/s/sc_D5_l3.csv
      scalar:D5_x0.0016:$R/dh170/r2/s/sc_D5_l4.csv scalar:D6_x0.0016:$R/dh170/r2/s/sc_D6_l2.csv scalar:D6_x0.0016:$R/r3/s/sc_D6_l3.csv
      scalar:D6_x0.0016:$R/r3/s/sc_D6_l4.csv vector:D4.1_x0.0025:$R/r3/v/vec_D4.1x0.0025b_l2.csv
      vector:D4.1_x0.0025:$R/r3/v/vec_D4.1x0.0025_l3.csv vector:D4.1_x0.0025:$R/r3/v/vec_D4.1x0.0025nmap400_l4.csv
      test:D4.1_x0.0025:$R/r3/v/tes_D4.1x0.0025_l2.csv test:D4.1_x0.0025:$R/r3/v/tes_D4.1x0.0025_l3.csv
      test:D4.1_x0.0025:$R/r3/v/tes_D4.1x0.0025nmap400_l4.csv test:D4.1_x0.0025:$R/r3/v/tes_D4.1x0.0025_l16.csv
      test:D4.1_x0.0025:$R/r3/v/tes_D4.1x0.0025diss100_l32.csv test:D4.22_x0.0025:$R/r3/v/tes_D4.22x0.0025diss100nmap400_l4.csv
      test:D4.22_x0.0025:$R/r3/v/tes_D4.22x0.0025diss100nmap800_l8.csv test:D4.22_x0.0025:$R/r3/v/tes_D4.22x0.0025diss100nmap1600_l16.csv
      vector:D4.55_x0.0025:$R/r3/v/vec_D4.55x0.0025_l2.csv vector:D4.55_x0.0025:$R/r3/v/vec_D4.55x0.0025_l3.csv
      vector:D4.55_x0.0025:$R/r3/v/vec_D4.55x0.0025diss100_l4.csv test:D4.55_x0.0025:$R/r3/v/tes_D4.55x0.0025_l2.csv
      test:D4.55_x0.0025:$R/r3/v/tes_D4.55x0.0025_l3.csv test:D4.55_x0.0025:$R/r3/v/tes_D4.55x0.0025diss100_l4.csv
  python3 nonspherical_second.py verdict nonspherical_third_rows.csv --out=nonspherical_third_verdict.csv
  python3 nonspherical_second.py collect nonspherical_third_ladder.csv scalar:D4.1_x0.0016:$R/dh170/r2/s/sc_D4.1nt1536_l2.csv
      scalar:D4.1_x0.0005:$R/r3/s/sc_D4.1nt2048x0005_l2.csv scalar:D4.1_x0.0005B28:$R/r3/s/sc_D4.1nt2048x0005B28_l2.csv
      scalar:D4.1_x0.0016:$R/dh170/r2/s/sc_D4.1nt1536_l3.csv scalar:D4.1_x0.0005:$R/r3/s/sc_D4.1nt2048x0005_l3.csv
      scalar:D4.1_x0.0016:$R/dh170/r2/s/sc_D4.1nt1536_l4.csv scalar:D4.1_x0.0005:$R/r3/s/sc_D4.1nt2048x0005_l4.csv
      scalar:D4.1_x0.0005B28:$R/r3/s/sc_D4.1nt2048x0005B28_l4.csv scalar:D4.13125_x0.0016B28:$R/r3/s/sc_S2D4.13B28_l2.csv
      scalar:D4.13125_x0.0016B28:$R/r3/s/sc_S2D4.13B28_l4.csv scalar:D4.55_x0.0016:$R/dh170/r2/s/sc_D4.55_l2.csv
      scalar:D4.55_x0.0008:$R/r3/s/sc_D4.55x0008_l2.csv scalar:D4.55_x0.0016:$R/dh170/r2/s/sc_D4.55_l4.csv
      scalar:D4.55_x0.0008:$R/r3/s/sc_D4.55x0008_l4.csv
(one TYPE:STATE:CSV argument per run; scripts/collect3.sh in $R holds the same list, and the D of a row is read from its state name;
the x_min 0.00025 run of D 4.1 at l = 2 was stopped before it ended and is not in the tables)
The ladder file pairs each coarse x_min run with the fine one."""
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402
import solution_colors  # noqa: E402

OUT = os.path.join(HERE, "nonspherical_third.svg")
RAMP = solution_colors.ramp([2, 3, 4])
KINDS = (("scalar", "circle", "gravity with the field"), ("vector", "square", "gravity alone, vector type"), ("test", "diamond", "a test field"))
SOLUTIONS = ((2, "nonspherical_second_verdict.csv"), (3, "nonspherical_third_verdict.csv"))
YMAX = 0.8


def main():
    svg = G.Svg(1000)
    y = G.caption(svg, 16, 26, "Solutions 2 and 3 are unstable to disturbances that are not round",
                  "Growth rate of each nonspherical mode found, with l = 2, 3 or 4 lobes (the small number beside a mark is l). Above the line at 0 the mode grows. Found, not counted.")
    x = 22
    for k, _ in SOLUTIONS:
        svg.add(f'<circle cx="{x}" cy="{y + 16}" r="6" fill="{RAMP[k]}"/>')
        svg.text(x + 11, y + 20, f"solution {k}", size=13, fill=G.INK)
        x += 110
    x += 24
    for _, shape, name in KINDS:
        G.marker(svg, shape, x, y + 16, G.INK_SOFT, name)
        svg.text(x + 11, y + 20, name, size=13, fill=G.INK)
        x += 40 + 7 * len(name)
    top = y + 52
    X, Y = G.axes(svg, 76, top, 880, 460, (3.85, 6.0), (-0.4, YMAX), "dimension D", "growth rate per unit of similarity time", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.line(X(3.85), Y(0), X(6.0), Y(0), G.INK, 1.5)
    svg.add(f'<line x1="{X(4):.1f}" y1="{top}" x2="{X(4):.1f}" y2="{top + 460}" stroke="{G.INK}" stroke-width="1.5" stroke-dasharray="6 4"/>')
    svg.text(X(4) + 6, top + 16, "four dimensions", size=12, fill=G.INK)
    print("solution, type, D, l, rate")
    for k, name in SOLUTIONS:
        with open(os.path.join(HERE, name)) as f:
            rows = list(csv.DictReader(f))
        for kind, shape, kname in KINDS:
            for r in rows:
                if r["type"] != kind:
                    continue
                D, l = float(r["D"]), int(r["l"])
                if kind != "scalar" and D > 4.7:            # these runs did not converge
                    continue
                if l > 4:                                   # the test field's high l are in the notes' table
                    continue
                rates = [float(v) for v in re.findall(r"([+-][\d.]+)[+-][\d.]+i", r["rates_kept"])]
                if not rates and r["leading_kept"]:
                    rates = [float(r["leading_kept"])]
                for v in sorted(set(rates)):
                    print(k, kind, r["D"], l, f"{v:+.5f}")
                    if -0.4 <= v <= YMAX:
                        G.marker(svg, shape, X(D), Y(v), RAMP[k], f"solution {k}, {kname}, l {l}, D {D:g}: {v:+.4f}")
                        svg.text(X(D) + 8, Y(v) - 6, str(l), size=9)
    h = G.footnote(svg, ["solver/newmath/nonspherical_second_verdict.csv, nonspherical_third_verdict.csv, #1335"], None,
                   ["numerical evidence", "only modes that pass the constraint test (scalar) or converge (vector, test) are drawn"], top + 520, "https://github.com/nmoinvaz/choptuik-large-d")
    text = svg.finish(h)
    if "--check" in sys.argv:
        with open(OUT) as f:
            same = f.read() == text
        print("nonspherical_third.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(OUT, "w") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
