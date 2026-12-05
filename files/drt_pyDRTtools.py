# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Soorathep Kheawhom (SKH Research Group)
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.
"""
drt_pyDRTtools.py — a real DRT from EIS data with pyDRTtools (L-curve λ).
========================================================================
A worked pipeline: load an EIS spectrum → compute the distribution of relaxation
times with pyDRTtools, choosing the regularisation λ by the L-curve → find the
peaks (τ and the process resistance) → plot the L-curve and γ(τ). This is the
*real* DRT, not the illustrative one in eis.py.

Install
-------
    pip install pyDRTtools cvxopt scikit-learn
    # pyDRTtools ships a GUI (launchGUI). We only use the compute core here, so the
    # few lines below stub the GUI modules — that lets the script run headless
    # (servers, notebooks, CI) without PyQt5. Delete them if you have PyQt5 and
    # prefer the GUI.

Choosing λ
----------
The inversion is ill-posed, so λ trades resolution vs noise. This script chooses
λ with the **L-curve**, evaluated explicitly:

  1. solve the DRT with pyDRTtools on a grid of λ (4 values per decade, 1e-7 … 1);
  2. for each λ record the residual norm  ρ = ‖Z_fit − Z‖  and the roughness of
     the solution  η = √(xᵀ M x)  — the penalty that λ multiplies;
  3. plot η against ρ on log–log axes (the "L") and take its corner, located here
     as the grid point where the product ρ·η is smallest, i.e. where the log–log
     curve has slope −1 (T. Regińska, SIAM J. Sci. Comput. 17, 740 (1996)).

Why not pyDRTtools' built-in search (cv_type="LC", "GCV", …)? It starts a local
optimiser from `reg_param` (default 1e-3). With pyDRTtools 0.2 and the demo
spectrum it returned that starting value unchanged, and a different λ for each
other starting value. A grid scan has no starting value.

The corner is a guide, not a proof. The figure therefore also shows the DRT at
λ/10 and 10·λ: trust the features that survive, and report λ and the method.
Use `--lambda` to set λ by hand. Feed the script Kramers–Kronig-valid data.

Quick start
-----------
    python drt_pyDRTtools.py                 # synthetic demo -> drt-real-example.png
    python drt_pyDRTtools.py myspectrum.csv  # columns: freq[Hz], Z_re[Ω], Z_im[Ω]
    python drt_pyDRTtools.py myspectrum.csv --lambda 1e-4

Tested with pyDRTtools 0.2, NumPy 2.5, SciPy 1.18.
"""
import sys, types, io, contextlib, argparse
import numpy as np

# --- make pyDRTtools importable headless (skip its PyQt5 GUI) ---
for _m in ("pyDRTtools.GUI", "pyDRTtools.cli", "pyDRTtools.layout"):
    sys.modules.setdefault(_m, types.ModuleType(_m))

# NumPy renamed trapz -> trapezoid; recent releases have only the new name.
_trapz = np.trapezoid if hasattr(np, "trapezoid") else np.trapz

LAMBDA_GRID = np.logspace(-7, 0, 29)          # 4 per decade, 1e-7 … 1
MIN_PEAK_FRACTION = 0.02                      # ignore peaks below 2 % of the total resistance


def _solve(freq, Z_re, Z_im, lam):
    """One pyDRTtools run at a fixed λ. Returns the pyDRTtools result object."""
    with contextlib.redirect_stdout(io.StringIO()):        # hush the import/solver chatter
        from pyDRTtools import runs
        entry = runs.EIS_object(np.asarray(freq, float),
                                np.asarray(Z_re, float), np.asarray(Z_im, float))
        entry = runs.simple_run(entry, rbf_type="Gaussian",
                                data_used="Combined Re-Im Data", induct_used=1,
                                der_used="1st order", cv_type="custom", reg_param=float(lam))
    return entry


def scan_lambda(freq, Z_re, Z_im, lams=LAMBDA_GRID):
    """Solve the DRT for every λ in `lams` and return the points of the L-curve.

    Returns a dict with arrays `lams`, `rho` (residual norm, Ω), `eta` (roughness
    √(xᵀMx) of the solution) and the list `drt` of (tau, gamma) for each λ.
    """
    rho, eta, drt = [], [], []
    for lam in lams:
        e = _solve(freq, Z_re, Z_im, lam)
        try:
            x, M = np.asarray(e.x, float), np.asarray(e.M_temp, float)
            res = np.concatenate([e.res_re, e.res_im])
        except AttributeError as err:                      # internal names of pyDRTtools 0.2
            raise RuntimeError("this pyDRTtools version stores its results differently; "
                               "the L-curve scan was written for pyDRTtools 0.2") from err
        rho.append(float(np.sqrt(res @ res)))
        eta.append(float(np.sqrt(max(x @ M @ x, 0.0))))
        drt.append((np.asarray(e.out_tau_vec, float), np.asarray(e.gamma, float)))
    return dict(lams=np.asarray(lams, float), rho=np.array(rho), eta=np.array(eta), drt=drt)


def lcurve_corner(scan):
    """Index of the L-curve corner: the grid point with the smallest ρ·η.

    Prints a warning when the minimum sits on the edge of the grid — then the
    L-curve has no corner inside the scanned range and λ must be chosen another
    way (wider grid, GCV, or by inspecting the sensitivity to λ).
    """
    k = int(np.argmin(scan["rho"] * scan["eta"]))
    if k in (0, len(scan["lams"]) - 1):
        print("WARNING: no L-curve corner inside the scanned λ range — do not trust this λ.")
    return k


def compute_drt(freq, Z_re, Z_im, lam=None):
    """Return (tau, gamma, lambda_value). With lam=None, λ is the L-curve corner."""
    if lam is None:
        scan = scan_lambda(freq, Z_re, Z_im)
        k = lcurve_corner(scan)
        tau, gamma = scan["drt"][k]
        return tau, gamma, float(scan["lams"][k])
    e = _solve(freq, Z_re, Z_im, lam)
    return np.asarray(e.out_tau_vec, float), np.asarray(e.gamma, float), float(lam)


def find_drt_peaks(tau, gamma, min_fraction=MIN_PEAK_FRACTION):
    """Peaks of γ(τ): list of (tau_peak, f_peak, R_area), with R = ∫γ dln τ over the peak.

    Neighbouring peaks are split at the minimum between them, so for overlapping
    processes the two areas are approximate. Peaks whose area is below
    `min_fraction` of the total (default 2 %) are dropped: features that small are
    usually regularisation artefacts and should not be interpreted.
    """
    try:
        from scipy.signal import find_peaks
    except Exception:
        return []
    lnt = np.log(tau)
    idx, _ = find_peaks(gamma, prominence=0.02 * gamma.max())
    if len(idx) == 0:
        return []
    # split at the minima between consecutive peaks to integrate each peak's area (=R)
    edges = [0]
    for a, b in zip(idx[:-1], idx[1:]):
        edges.append(a + int(np.argmin(gamma[a:b])))
    edges.append(len(tau) - 1)
    total = abs(_trapz(gamma, lnt))
    out = []
    for k, p in enumerate(idx):
        lo, hi = edges[k], edges[k + 1]
        R = abs(_trapz(gamma[lo:hi + 1], lnt[lo:hi + 1]))
        if R >= min_fraction * total:
            out.append((tau[p], 1.0 / (2 * np.pi * tau[p]), R))
    return out


def _sci(x, digits=1):
    """Format a number for a plot label: 1e-4 becomes 10⁻⁴, 3.2e-4 becomes 3.2×10⁻⁴ (mathtext)."""
    m, e = f"{x:.{digits}e}".split("e")
    m = m.rstrip("0").rstrip(".")
    return rf"$10^{{{int(e)}}}$" if m == "1" else rf"${m}\times10^{{{int(e)}}}$"


def _eng(x, unit):
    """Two significant figures with an SI prefix: (1.6e3, "Hz") becomes 1.6 kHz, (1e-4, "s") 100 µs."""
    for scale, prefix in ((1e6, "M"), (1e3, "k"), (1.0, ""), (1e-3, "m"), (1e-6, "µ"), (1e-9, "n")):
        if abs(x) >= scale:
            return f"{float(f'{x / scale:.2g}'):g} {prefix}{unit}"
    return f"{x:.1e} {unit}"


def plot_drt(tau, gamma, lam, peaks, scan=None, k=None, how="L-curve", save="drt-real-example.png"):
    """Left: the L-curve with the chosen λ. Right: γ(τ) at λ, with λ/10 and 10·λ for comparison.

    Without a scan (λ set by hand) only the DRT panel is drawn.
    """
    import matplotlib.pyplot as plt
    try:
        import labpalette as lp; lp.apply()
        teal, amber, ink, slate = lp.C["teal"], lp.C["amber"], lp.C["ink"], lp.C["slate"]
    except Exception:
        teal, amber, ink, slate = "#0F6E6B", "#C98617", "#1C242B", "#66727C"

    if scan is None:
        fig, ax = plt.subplots(figsize=(5.4, 3.6))
    else:
        fig, (axL, ax) = plt.subplots(1, 2, figsize=(9.0, 3.5), gridspec_kw={"width_ratios": [1, 1.35]})
        axL.loglog(scan["rho"], scan["eta"], "-o", color=slate, lw=1.0, ms=3)
        axL.loglog(scan["rho"][k], scan["eta"][k], "o", color=amber, ms=9, mec=ink, mew=0.8, zorder=3)
        axL.annotate(f"corner\nλ = {_sci(lam)}", (scan["rho"][k], scan["eta"][k]),
                     textcoords="offset points", xytext=(16, 6), va="bottom", fontsize=8, color=ink)
        axL.annotate("small λ:\nfits the noise", (scan["rho"][0], scan["eta"][0]),
                     textcoords="offset points", xytext=(-12, 0), ha="right", va="top", fontsize=7, color=slate)
        axL.annotate("large λ:\noversmoothed", (scan["rho"][-1], scan["eta"][-1]),
                     textcoords="offset points", xytext=(-12, 4), ha="right", va="top", fontsize=7, color=slate)
        axL.set_xlim(scan["rho"].min() / 2.6, scan["rho"].max() * 1.4)   # room for the labels
        axL.set_ylim(scan["eta"].min() / 1.25, scan["eta"].max() * 1.08)
        if scan["eta"].max() / scan["eta"].min() < 30:                  # narrow range: plain tick labels
            from matplotlib.ticker import FuncFormatter
            for axis in (axL.yaxis,):
                axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
                axis.set_minor_formatter(FuncFormatter(lambda v, _: f"{v:g}" if str(f"{v:e}")[0] in "235" else ""))
        axL.set_xlabel("residual norm  ρ = ‖Z_fit − Z‖  (Ω)")
        axL.set_ylabel("roughness  η = √(xᵀMx)")
        axL.set_title("L-curve (one point per λ)", pad=10)
        for dk, ls, lab in ((-4, ":", "λ/10"), (4, "--", "10·λ")):   # 4 grid points = one decade
            if 0 <= k + dk < len(scan["lams"]):
                t2, g2 = scan["drt"][k + dk]
                ax.plot(t2, g2, ls, color=slate, lw=1.0, label=lab)

    ax.plot(tau, gamma, color=teal, lw=1.8, label=f"λ = {_sci(lam)}")
    ax.fill_between(tau, gamma, color=teal, alpha=0.12)
    ax.set_xscale("log"); ax.set_xlabel("τ (s)"); ax.set_ylabel("γ(τ)  (Ω)")
    ax.set_ylim(0, gamma.max() * 1.5)
    ax.set_title(f"DRT (pyDRTtools, {how} λ = {_sci(lam)})", pad=10)
    for (tp, fp, R) in peaks:
        gp = gamma[np.argmin(np.abs(tau - tp))]
        ax.annotate(f"τ ≈ {_eng(tp, 's')}\nf ≈ {_eng(fp, 'Hz')}\nR ≈ {R:.0f} Ω",
                    (tp, gp), textcoords="offset points", xytext=(0, 6),
                    ha="center", va="bottom", fontsize=7, color=ink)
    ax.legend(fontsize=7, loc="upper right", frameon=False)
    fig.tight_layout(); fig.savefig(save, dpi=150)
    return save


def main():
    ap = argparse.ArgumentParser(description="DRT of an EIS spectrum with pyDRTtools; λ from the L-curve.")
    ap.add_argument("file", nargs="?", help="CSV or text file with columns freq[Hz], Z_re[Ω], Z_im[Ω]")
    ap.add_argument("--lambda", dest="lam", type=float, default=None,
                    help="set λ by hand instead of using the L-curve corner")
    args = ap.parse_args()

    if args.file:                               # load a real spectrum
        data = np.loadtxt(args.file, delimiter="," if args.file.endswith(".csv") else None)
        f, Zr, Zi = data[:, 0], data[:, 1], data[:, 2]
    else:                                       # synthetic demo: two ZARC arcs, no Warburg tail
        import eis
        f, Z, arcs = eis.synthetic_eis(Aw=0.0, noise=0.03); Zr, Zi = Z.real, Z.imag
        print("demo spectrum: " + " and ".join(f"{R:.0f} Ω at τ = {t:.0e} s" for R, t, _ in arcs)
              + " (ZARC arcs; their distributions overlap)")

    scan = k = None
    if args.lam is None:
        scan = scan_lambda(f, Zr, Zi)
        k = lcurve_corner(scan)
        (tau, gamma), lam, how = scan["drt"][k], float(scan["lams"][k]), "L-curve"
        print(f"L-curve scan: {len(scan['lams'])} values of λ from {scan['lams'][0]:.0e} to {scan['lams'][-1]:.0e}")
        print(f"L-curve λ = {lam:.2e}   (corner = smallest ρ·η)")
    else:
        tau, gamma, lam = compute_drt(f, Zr, Zi, args.lam); how = "user-set"
        print(f"user-set λ = {lam:.2e}")

    peaks = find_drt_peaks(tau, gamma)
    for (tp, fp, R) in peaks:
        print(f"  peak: τ = {tp:.2e} s  (f = {fp:.0f} Hz)   R ≈ {R:.1f} Ω")
    print(f"  total polarisation resistance ∫γ dln τ ≈ {abs(_trapz(gamma, np.log(tau))):.1f} Ω")
    if scan is not None:
        for dk, lab in ((-4, "λ/10"), (4, "10·λ")):
            if 0 <= k + dk < len(scan["lams"]):
                print(f"  peaks at {lab}: {len(find_drt_peaks(*scan['drt'][k + dk]))}")
    print("wrote", plot_drt(tau, gamma, lam, peaks, scan, k, how))


if __name__ == "__main__":
    main()
