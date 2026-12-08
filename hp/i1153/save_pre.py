#!/usr/bin/env python3
"""#1153: keep the state every Newton call of a pilot.py run starts from.

    python3 save_pre.py CKPT PREFIX [--poll 20]
    python3 save_pre.py --selftest [--mutate=off1|nocopy]

pilot.py overwrites CKPT after each accepted call k (its meta's `it` is k). This copies a settled CKPT to PREFIX<k+1>.npz, the
state call k+1 starts from, so a later stop can be replayed from the call that led to it (the first call's state is the run's
own start file). A file counts as settled when its size and mtime are unchanged over one poll; a copy is kept only if it loads
with the same zh as the source. --mutate=off1 names the copy PREFIX<k>, nocopy copies nothing: each makes the selftest exit 1.
"""
import json
import os
import shutil
import sys
import tempfile
import time

import numpy as np


def settle(path, prev):
    """(signature, settled): the file's (size, mtime) and whether it equals the previous poll's"""
    try:
        st = os.stat(path)
    except FileNotFoundError:
        return None, False
    sig = (st.st_size, st.st_mtime_ns)
    return sig, sig == prev


def keep(ckpt, prefix, mutate=""):
    """copy a loadable CKPT to its PREFIX<it+1>.npz unless that exists; returns the name or None"""
    with np.load(ckpt, allow_pickle=False) as z:
        it = int(json.loads(str(z["meta"]))["it"])
        zh = np.array(z["zh"])
    dst = f"{prefix}{it if mutate == 'off1' else it + 1}.npz"
    if os.path.exists(dst) or mutate == "nocopy":
        return None
    tmp = dst + ".tmp"
    shutil.copyfile(ckpt, tmp)
    with np.load(tmp, allow_pickle=False) as z:
        ok = np.array_equal(zh, z["zh"])
    if not ok:
        os.remove(tmp)
        return None
    os.replace(tmp, dst)
    return dst


def watch(ckpt, prefix, poll):
    prev = None
    done = None
    while True:
        sig, settled = settle(ckpt, prev)
        if settled and sig != done:
            try:
                name = keep(ckpt, prefix)
            except Exception as e:  # a file read mid-write: the next poll tries again
                print(f"{time.strftime('%H:%M:%S', time.gmtime())} UTC {type(e).__name__}: {e}", flush=True)
            else:
                done = sig
                if name:
                    print(f"{time.strftime('%H:%M:%S', time.gmtime())} UTC kept {name}", flush=True)
        prev = sig
        time.sleep(poll)


def selftest(mutate=""):
    ok = True
    with tempfile.TemporaryDirectory() as d:
        ckpt, prefix = os.path.join(d, "ck.npz"), os.path.join(d, "pre")
        for it in (1, 2):
            zh = np.arange(5.0) + it
            np.savez(ckpt, zh=zh, zl=zh * 0, meta=json.dumps(dict(it=it)))
            name = keep(ckpt, prefix, mutate)
            want = f"{prefix}{it + 1}.npz"
            good = name == want and os.path.exists(want) and np.array_equal(np.load(want)["zh"], zh)
            ok &= good
            print(f"{'ok  ' if good else 'FAIL'} call {it}: kept {os.path.basename(name or '-')}, want {os.path.basename(want)}")
        again = keep(ckpt, prefix, mutate)
        good = again is None
        ok &= good
        print(f"{'ok  ' if good else 'FAIL'} the same call again keeps nothing")
        with open(ckpt, "wb") as f:  # a truncated file does not load: no copy, no stray file
            f.write(b"PK")
        try:
            keep(ckpt, prefix, mutate)
            good = False
        except Exception:
            good = not any(n.endswith(".tmp") for n in os.listdir(d))
        ok &= good
        print(f"{'ok  ' if good else 'FAIL'} a truncated checkpoint raises and leaves no .tmp")
    print("save_pre selftest", "passed" if ok else "FAILED", f"(mutate {mutate or 'none'})")
    return 0 if ok else 1


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        sys.exit(selftest(next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")))
    argv = sys.argv[1:]
    poll = 20.0
    if "--poll" in argv:
        i = argv.index("--poll")
        poll = float(argv[i + 1])
        del argv[i:i + 2]
    if len(argv) != 2:
        sys.exit(__doc__)
    watch(argv[0], argv[1], poll)
