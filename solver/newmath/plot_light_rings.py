#!/usr/bin/env python3
"""plot_light_rings.py: the light rings of solution 1 below D = 3.5 (notes/LIGHT_RAYS.md section 3a)

    plot_light_rings.py paths D10.npz D4.npz D3.4.npz    writes light_rays_ring_paths.csv from three samples of `light_rays.py sample`
    plot_light_rings.py plot [--out=light_rays_rings.svg]    draws light_rays_ring_paths.csv, light_rays_turns.csv and light_rays_rings.csv
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
ARGS, KW = [v for v in sys.argv[1:] if not v.startswith("--")], dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
PATHS, TURNS, RINGS = (os.path.join(HERE, f"light_rays_{n}.csv") for n in ("ring_paths", "turns", "rings"))
SHOWN = {"10": 1.0, "4": 1.0, "3.4": 0.13}


def path(L, b, x0, y, t0, halves, rot, scale, steps=200):
    t = np.array([t0]); X = np.array([[x0], [0.0]]); p = np.array([[y], [1.0]]); p = p / np.sqrt((p ** 2).sum(0)); dt = b["T"] / steps; P = [X[:, 0].copy()]
    for _ in range(halves * steps):
        k1 = L.flow(b, t, X, p); k2 = L.flow(b, t + dt / 2, X + dt / 2 * k1[0], p + dt / 2 * k1[1]); k3 = L.flow(b, t + dt / 2, X + dt / 2 * k2[0], p + dt / 2 * k2[1]); k4 = L.flow(b, t + dt, X + dt * k3[0], p + dt * k3[1])
        X = X + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); p = p + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]); p = p / np.sqrt((p ** 2).sum(0)); t = t + dt; Y = X[:, 0].copy()
        if np.hypot(*(Y - P[-1])) > 0.014 * scale: P.append(Y)
        if (X ** 2).sum() >= 1: P.append(Y); break
    c, s = np.cos(rot), np.sin(rot); return np.array(P) @ np.array([[c, s], [-s, c]])


def cmd_paths(files):
    import light_rays_check as L
    out = []; far, near, ringed = [L.state(f) for f in files]
    for b, aim, phase in ((far, 0.002, 0.15), (near, 0.0014, 0.2405)):
        t0 = phase * 2 * b["T"]; th = np.pi - aim; y = np.cos(th) * b["a"].ev(np.array([0.995]), np.array([t0]))[0] / np.sin(th)
        out += [(f"{b['D']:g}", "ray", *q) for q in path(L, b, 0.995, y, t0, 14, 0.4, 1.0)]
    for r in csv.DictReader(open(RINGS)):
        if r["state"] == os.path.basename(files[2])[:-4]: out += [(r["D"], r["kind"], *q) for q in path(L, ringed, float(r["x"]), float(r["y"]), 0.0, 12 if r["kind"] == "stable" else 3, 0.0, SHOWN["3.4"])]
    with open(KW.get("out", PATHS), "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(["D", "ray", "px", "py"]); w.writerows([a, b, f"{c:.5f}", f"{d:.5f}"] for a, b, c, d in out)
    print(len(out), "points")


def cmd_plot():
    import data_graphs as G
    BL, OR = G.SERIES[0], G.SERIES[1]
    svg=G.Svg(1000,surface="#ffffff"); y=G.caption(svg,16,26,"Solution 1 gets light rings between D = 3.5 and D = 3.4","Paths of light, drawn in the frame that shrinks with the solution. From D = 3.5 up every ray leaves. At D = 3.4 two rays go around for ever.")
    R=140; cx=[165,500,835]; cy=y+64+R
    def frame(i,a,b,edge):
        svg.text(cx[i],y+18,a,size=16,fill=G.INK,anchor="middle",weight=700); svg.text(cx[i],y+39,b,size=12.5,fill=G.INK_SOFT,anchor="middle"); svg.add(f'<circle cx="{cx[i]}" cy="{cy}" r="{R}" fill="none" stroke="{G.INK_SOFT}" stroke-width="1.4"/>'); svg.text(cx[i],cy+R+20,edge,size=12,fill=G.INK_SOFT,anchor="middle")
    def draw(i,P,c,scale=1.0,w=2.2,dot=True):
        d=np.hypot(*(np.diff(P,axis=0).T))/scale; keep=[0]; acc=0
        for j,v in enumerate(d,1):
            acc+=v
            if acc>0.014: keep.append(j); acc=0
        keep.append(len(P)-1); svg.add(f'<polyline fill="none" stroke="{c}" stroke-width="{w}" stroke-linejoin="round" points="'+" ".join(f"{cx[i]+R*a/scale:.1f},{cy-R*b/scale:.1f}" for a,b in P[keep])+'"/>')
        if dot: svg.add(f'<circle cx="{cx[i]+R*P[0][0]/scale:.1f}" cy="{cy-R*P[0][1]/scale:.1f}" r="5.5" fill="{c}" stroke="{G.SURFACE}" stroke-width="1.5"/>')
    frame(0,"D = 10","light runs almost straight through","edge: the light cone")
    frame(1,"D = 4","light bends, at most 1.37 turns, and leaves","edge: the light cone")
    Z = SHOWN["3.4"]; frame(2,"D = 3.4","two rings: one steady (blue), one unsteady (orange)",f"edge: {Z:g} of the way to the light cone")
    P = {}
    for r in csv.DictReader(open(PATHS)): P.setdefault((r["D"], r["ray"]), []).append((float(r["px"]), float(r["py"])))
    for (D, kind), q in sorted(P.items(), key=lambda v: v[0][1] == "stable"): draw(list(SHOWN).index(D), np.array(q), OR if kind == "unstable" else BL, SHOWN[D], 2.2 if kind == "ray" else 1.6, kind == "ray")
    y2=cy+R+62
    T = sorted({(float(r["D"]), float(r["level_7"])) for r in csv.DictReader(open(TURNS)) if r["state"] not in ("flat", "ring") and 3.45 < float(r["D"]) < 10.1}, reverse=True); T4 = dict(T)
    svg.text(30,y2,"Most turns a ray makes before it leaves",size=14,fill=G.INK,weight=700)
    X,Y=G.axes(svg,64,y2+22,400,250,(3,10.4),(0,5),"number of dimensions D","turns",xfmt=lambda v:f"{v:g}",yfmt=lambda v:f"{v:g}")
    svg.add(f'<polyline fill="none" stroke="{BL}" stroke-width="2" points="'+" ".join(f"{X(d):.1f},{Y(v):.1f}" for d,v in T)+'"/>')
    for d,v in T: svg.add(f'<circle cx="{X(d):.1f}" cy="{Y(v):.1f}" r="6" fill="{BL}" stroke="{G.SURFACE}" stroke-width="1.5"><title>D {d}: {v:.4f} turns</title></circle>')
    svg.text(X(3.5)+12,Y(4.1)+4,"D 3.5: 4.1 turns",size=12.5,fill=G.INK); svg.text(X(4)+12,Y(1.37)-6,"D 4: 1.37",size=12.5,fill=G.INK); svg.text(X(9.9),Y(.5)-12,"half a turn: a straight line",size=12.5,fill=G.INK_SOFT,anchor="end")
    svg.text(545,y2,"The two rings, by dimension",size=14,fill=G.INK,weight=700)
    X,Y=G.axes(svg,580,y2+22,390,250,(3.1,3.7),(0,0.12),"number of dimensions D","ring's place x at the start of an echo",xfmt=lambda v:f"{v:.1f}",yfmt=lambda v:f"{v:g}")
    Q={"stable":[],"unstable":[]}
    for r in csv.DictReader(open(RINGS)):
        if r["x"]: Q[r["kind"]].append((float(r["D"]), float(r["x"])))
    for k,c in (("unstable",OR),("stable",BL)):
        svg.add(f'<polyline fill="none" stroke="{c}" stroke-width="2" points="'+" ".join(f"{X(d):.1f},{Y(v):.1f}" for d,v in Q[k])+'"/>')
        for d,v in Q[k]: svg.add(f'<circle cx="{X(d):.1f}" cy="{Y(v):.1f}" r="6.5" fill="{c}" stroke="{G.SURFACE}" stroke-width="1.5"><title>D {d}: x {v:.6f}</title></circle>')
    svg.text(X(3.13),Y(0.107),"unsteady: light leaves it",size=12.5,fill=OR,weight=600); svg.text(X(3.2)-8,Y(Q["stable"][-1][1])+24,"steady: light stays",size=12.5,fill=BL,weight=600)
    for d in (3.5,): svg.add(f'<path d="M{X(d):.1f} {Y(0):.1f}V{Y(.12):.1f}" stroke="{G.INK_SOFT}" stroke-width="1.4" stroke-dasharray="4 4"/>'); svg.text(X(d)+8,Y(.105),"no ring at",size=12.5,fill=G.INK_SOFT); svg.text(X(d)+8,Y(.105)+17,"3.5 and above",size=12.5,fill=G.INK_SOFT)
    h=G.footnote(svg,["light_rays_turns.csv, light_rays_rings.csv"],None,[],y2+342,"https://github.com/nmoinvaz/choptuik-large-d"); open(KW.get("out", os.path.join(HERE, "light_rays_rings.svg")), "w").write(svg.finish(h)); print(int(h))


if __name__ == "__main__":
    if ARGS[:1] == ["paths"] and len(ARGS) == 4: cmd_paths(ARGS[1:])
    elif ARGS == ["plot"]: cmd_plot()
    else: sys.exit(__doc__)
