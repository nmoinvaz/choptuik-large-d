# Setup

The scripts need Python 3.13 or 3.14 with the packages in [requirements.txt](requirements.txt). The double-double solver
and the f64 solver's residual are Rust kernels built on the machine that runs them. Everything else is optional.

## System requirements

| | needed | notes |
|---|---|---|
| OS | macOS, Windows 10/11 or Linux | the runners: macOS 27 on Apple M3 and M5, Windows 11 on Intel x86_64 |
| CPU | x86_64 or aarch64 | the kernels use AVX-512, AVX2+FMA or NEON when present, else a portable path; every path gives bitwise identical results ([SOFTWARE.md](SOFTWARE.md)) |
| Memory | 8 GB for the Python scripts | building `hp` takes more: rustc peaked at 15.2–15.8 GB with LTO off and 16 codegen units, and the default fat-LTO build needs more again. Long runs grow with M and the process count: #82's three amplitude nodes took 55–70 GB together |
| Disk | about 0.6 GB, and 9.1 GiB more for a full raw-data clone | the repository clone is 0.28 GB (history 123 MiB, files 152 MB) and the venv 0.28 GB. The full raw-data clone is 9.1 GiB: 3.3 GiB of history and 5.8 GiB in 65,758 files (measured 2026-12-03 at raw `df2b89aa`; it grows with every run). The sparse clone below is 61 MB |
| Network | crates.io and GitHub | for the Rust builds and multidouble's Python package |

## Software requirements

| | version | used by |
|---|---|---|
| Python | 3.13 or 3.14; 3.10 and later parse every script | everything |
| [uv](https://docs.astral.sh/uv/) | any recent | the steps below. pip and venv work too |
| numpy, scipy, mpmath, sympy, python-flint | pinned in [requirements.txt](requirements.txt) | everything; python-flint (FLINT 3.6.0) for `check_numbers.py`, `solver/proof/`, `solver/inner_amp/` and `solver/inner_borel/`. The certificates of `solver/proof/` are bit for bit equal on x86-64 Linux, arm64 macOS and Windows with python-flint 0.9.0 and FLINT 3.6.0 (`solver/proof/step5_compare.py`); another FLINT version is untested |
| gmpy2 | pinned in [requirements.txt](requirements.txt) | mpmath's integer arithmetic: mpmath 1.3.0 uses GMP through gmpy2 whenever it can import it, and `MPMATH_NOGMPY` set to any value turns that off. `check_numbers.py` and the scripts that read mpmath's mantissas give the same output on both (`tests/gmpy2_backend/`, #1298); `check_numbers.py` prints which one ran |
| Rust (stable, via [rustup](https://rustup.rs)) and maturin | maturin 1.16 | `pip install .` (rustkernel) and `hp/build.sh` (hpkernel and multidouble's Python package) |
| git | any | cloning the two repositories |
| [gh](https://cli.github.com) | logged in with access to this repository | runners only: tasks are issues (AGENTS.md) |
| bash | any | `hp/build.sh`, `reproduce.sh`; on Windows, Git Bash |

Optional:

| | used by |
|---|---|
| MPFR and GMP development headers, a C++ compiler | CAPD, `solver/proof/capd_check/build.sh` |
| tectonic | the papers, `make` in `paper/` |
| cairosvg | `paper/svg2pdf.py` |
| numba | `solver/inner_stokes/inner_nb.py`, `solver/matter/ell_collapse.py` |
| matplotlib | `solver/plot_convergence.py` |

## Steps

macOS and Linux:

```sh
git clone https://github.com/nmoinvaz/choptuik-large-d && cd choptuik-large-d
git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw   # raw output to 2026-12-26, 7.7 GB, read by some scripts
git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2 # from then to 2027-01-02, 5 GB
git clone https://github.com/nmoinvaz/choptuik-large-d-raw3 ../choptuik-large-d-raw3 # raw output from then on
uv python install 3.14                     # the newest 3.14 this uv offers
uv venv --seed --python 3.14 .venv         # --seed puts pip in the venv, which hp/build.sh calls
source .venv/bin/activate
uv pip install -r requirements.txt
pip install .                              # rustkernel, the f64 solver's residual (optional)
hp/build.sh                                # hpkernel and multidouble's Python package (optional)
```

The double-double fits of `solver/proof/la.py` (`la.lstsq`, `la.polyfit`, `la.dd_solve`, `la.dd_inv`, `la.eigh`) need
multidouble's Python package from 6.7.0 on, which [requirements-dd.txt](requirements-dd.txt) pins at its 10.8.0 tag.
`hp/pyproject.toml` names the same commit, so `hp/build.sh` reinstalls the same package and one venv serves both. The
package needs Rust, like hpkernel. These need only the package, with no hpkernel: `check_numbers.py`,
`hp/gamma_compare.py`, `hp/values_table.py`, `hp/lowD_max.py`, `hp/dd_fits.py`, `solver/matter/css_fit.py`,
`hp/near_amp.py` (with a raw-data clone) and `solver/inner_amp/pade_twin_peak.py`; they run as they are in the venv
below. Without the package `check_numbers.py` stops with an ImportError, since its fits go through `la.lstsq`.

```sh
uv venv --seed --python 3.14 .venv-dd && source .venv-dd/bin/activate
uv pip install -r requirements.txt -r requirements-dd.txt
```

Most commands need none of the raw data. `hp/export_delta_all.py` scans the whole raw clone (a recursive search for
every state and record), so it needs the full clone. `solver/plot_delta.py --raw` and `I200-mac/identity_check.py` read
four folders, and a sparse clone of those replaces the raw clone line above with 61 MB (clone 3 s, checkout 3 s; the SVG
it gives is byte-identical to the one from the full clone, and a clone without `T85-mac` stops with "missing"):

```sh
git clone --depth 1 --filter=blob:none --sparse https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw
git -C ../choptuik-large-d-raw sparse-checkout set T73 T75 T85-mac I200-mac
```

Windows, in PowerShell for the venv and Git Bash for `hp/build.sh`:

```powershell
uv python install 3.14
uv venv --seed --python 3.14 .venv
.venv\Scripts\Activate.ps1
uv pip install -r requirements.txt
```

`uv python install` adds an interpreter beside any existing one and changes no system Python, PATH entry or launcher.
The patch level does not matter: the runners use 3.14.3, 3.14.7 and 3.14.10, and their results agree bit for bit
(#179).

## Checking the setup

```sh
python3 check_numbers.py --selftest   # every quoted number against its source; exit 0 (needs requirements-dd.txt)
./reproduce.sh                        # the headline numbers, PASS / FAIL / SKIP per check
```

Before a push to main, `.githooks/pre-push` runs the fast lints of the Lint workflow on the commit being pushed, in
about 15 s. Enable it once per clone; it takes the venv's Python from `.venv`, or from `choptuik.python` when the venv
is elsewhere:

```sh
git config core.hooksPath .githooks
git config choptuik.python ~/venv-314/bin/python   # only when the venv is not .venv
```

A new build of `hp` is checked against the stored reference files with `hp/highm_check.py ref`, `scaled` and `jets`, as
AGENTS.md describes.

## Known issues

- `hp/build.sh` keeps an installed multidouble Python package of the same version number, so it reinstalls it every
  time. Uninstall multidouble first when moving to a new venv.
- On macOS 27, a release-stripped Rust extension can fail to load with "mis-aligned LINKEDIT string pool". Build with
  `CARGO_PROFILE_RELEASE_STRIP=false`.
