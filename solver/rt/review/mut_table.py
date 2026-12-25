import json, sys, os
os.chdir(os.path.expanduser("~/Source/out-1328rev/turn/out"))
def row(tag, label):
    try: d = json.load(open(f"{tag}.json"))
    except Exception: return f"| {label} | (no result) |"
    f = lambda v: [float(y) for x in v for y in (x if isinstance(x, list) else [x])]
    c = max(f(d["centre_to_node0"])); k = max(f(d["cone_to_last_node"]))
    sm = max(f(d["segments"])); cm = max(f(d["constraints"]))
    return f"| {label} | {c:.1e} | {k:.1e} | {sm:.1e} | {cm:.1e} |"
print("| state | mutation | centre meets | cone meets | segments | constraints |\n|---|---|---|---|---|---|")
for st in sys.argv[1:]:
    for m in ["", "dtau", "mu", "nolin", "shift", "kk1"]:
        tag = f"{st}_kt60" if not m else f"{st}_mut_{m}"
        r = row(tag, f"{st} | {m or 'none'}")
        print(r)
