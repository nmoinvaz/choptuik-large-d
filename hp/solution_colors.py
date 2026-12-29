"""One color per solution for the graphs, blended between six colors of the palette in data_graphs.py, in light and in dark mode"""
import data_graphs as G


def ramp(ks):
    """ks, the list of solutions drawn, to {solution: color}: purple, blue, green, yellow, orange, red"""
    anchors = [G.SERIES[i] for i in (6, 0, 2, 3, 1, 7)]
    rgb = lambda c: [int(c[i:i + 2], 16) for i in (1, 3, 5)]
    out = {}
    for i, k in enumerate(ks):
        t = i / (len(ks) - 1) * (len(anchors) - 1); a = min(int(t), len(anchors) - 2)
        mix = lambda f: "#%02x%02x%02x" % tuple(round(u + (t - a) * (v - u)) for u, v in zip(rgb(f(anchors[a])), rgb(f(anchors[a + 1]))))
        out[k] = mix(lambda c: c)
        G.DARK.setdefault(out[k], mix(lambda c: G.DARK.get(c, c)))
    return out
