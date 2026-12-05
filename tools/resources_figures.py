#!/usr/bin/env python3
"""resources_figures.py: draws the "how to read it" figures of the Resources page.

Run from the repository root (needs numpy and matplotlib):

    python3 tools/resources_figures.py              # every figure
    python3 tools/resources_figures.py gitt cv      # only the named ones

Every curve is computed from a small physical model, not sketched by hand, and the
script prints a numerical check for each figure (for example the D recovered from
the drawn GITT step against the D that was put into the model). If a check fails
the script stops, so a figure that contradicts the page text cannot be written.

Output: img/resources/<name>.png, in the lab palette (files/labpalette.py).
The figures are schematics for teaching. They are not measured data.
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "img" / "resources"
sys.path.insert(0, str(ROOT / "files"))
import labpalette as lp  # noqa: E402

lp.apply()
TEAL, AMBER = lp.C["teal"], lp.C["amber"]
INK, GRAPHITE, SLATE, MIST = lp.C["ink"], lp.C["graphite"], lp.C["slate"], lp.C["mist"]
DPI = 200
FARADAY, RGAS = 96485.33212, 8.314462618


# ───────────────────────── small drawing helpers ─────────────────────────
def span(ax, p, q, color=INK, lw=0.9, style="<->"):
    """Dimension arrow between two data points."""
    ax.annotate("", xy=q, xytext=p,
                arrowprops=dict(arrowstyle=style, color=color, lw=lw, shrinkA=0, shrinkB=0,
                                mutation_scale=8))


def note(ax, text, xy, color=INK, size=7.5, ha="left", va="center", **kw):
    return ax.text(xy[0], xy[1], text, color=color, fontsize=size, ha=ha, va=va, **kw)


def dot(ax, x, y, ms=5.5):
    ax.plot([x], [y], "o", color=AMBER, mec=INK, mew=0.7, ms=ms, zorder=5)


def check(label, value, target, tol):
    """Print a numerical check and stop if the drawn figure would contradict the text."""
    err = abs(value - target) / abs(target)
    print(f"    check  {label}: {value:.4g}  (expected {target:.4g}, {100 * err:.2f} % off)")
    if err > tol:
        raise SystemExit(f"check failed: {label}")


def save(fig, name):
    path = OUT / name
    fig.savefig(path, dpi=DPI)
    plt.close(fig)
    print(f"  wrote {path.relative_to(ROOT)}")


# ───────────────────────── 1. GITT: one pulse-and-rest step ─────────────────────────
def slab_flux_rise(theta, nterms=400):
    """Surface-concentration rise of a planar film (blocking back) under a constant flux.

    u(θ) = θ + 1/3 − (2/π²) Σ exp(−n²π²θ)/n²,  θ = D·t/L².   Short time: u → 2·√(θ/π).
    """
    theta = np.asarray(theta, float)
    n = np.arange(1, nterms + 1)[:, None]
    th = np.clip(theta.ravel(), 0, None)
    u = th + 1 / 3 - (2 / np.pi**2) * np.sum(np.exp(-n**2 * np.pi**2 * th) / n**2, axis=0)
    return np.where(theta > 0, u.reshape(theta.shape), 0.0)


def fig_gitt():
    """Numbers follow the worked example on the page: τ = 600 s, ΔE_s = 8 mV, ΔE_τ = 40 mV."""
    tau, L, D = 600.0, 2.77e-4, 6.5e-12          # s, cm (= m_B·V_M/(M_B·S)), cm² s⁻¹
    dEs, IR, E1 = 8.0e-3, 15.0e-3, 3.800         # V
    th_tau = D * tau / L**2
    k = dEs / th_tau                             # V per unit of dimensionless concentration

    def E(t):
        t = np.asarray(t, float)
        return (E1 + k * (slab_flux_rise(D * t / L**2) - slab_flux_rise(D * (t - tau) / L**2))
                + IR * ((t > 0) & (t <= tau)))

    t_rest = 7200.0
    t = np.r_[np.linspace(-1500, 0, 40), np.linspace(1e-3, tau, 400),
              np.linspace(tau + 1e-3, tau + t_rest, 900)]
    V = E(t)
    E2 = E1 + IR
    E3 = float(E(tau))
    E4 = float(E(tau + t_rest))
    dEt = E3 - E2
    D_read = 4 / (np.pi * tau) * L**2 * ((E4 - E1) / dEt) ** 2
    print("  GITT step")
    check("ΔE_τ (mV)", 1e3 * dEt, 40.0, 0.01)
    check("ΔE_s (mV)", 1e3 * (E4 - E1), 8.0, 0.01)
    check("D read from the drawn step (cm²/s)", D_read, D, 0.02)

    fig = plt.figure(figsize=(9.0, 3.7))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.6, 1], height_ratios=[3.6, 1], hspace=0.12, wspace=0.26)
    ax = fig.add_subplot(gs[0, 0])
    axI = fig.add_subplot(gs[1, 0], sharex=ax)
    axs = fig.add_subplot(gs[:, 1])
    tm = t / 60

    for a in (ax, axI):
        a.axvspan(0, tau / 60, color=AMBER, alpha=0.13, lw=0)
    ax.plot(tm, V, color=TEAL, lw=1.7)
    ax.plot([0, (tau + t_rest) / 60], [E1, E1], ":", color=SLATE, lw=0.8)
    for x, y, lab, dx, dy, ha in ((0, E1, "E₁", 2.0, -0.0035, "left"), (0, E2, "E₂", 1.6, -0.0030, "left"),
                                  (tau / 60, E3, "E₃", -1.8, 0.0030, "right"),
                                  ((tau + t_rest) / 60, E4, "E₄", 0, 0.0045, "center")):
        dot(ax, x, y)
        note(ax, lab, (x + dx, y + dy), size=8.5, ha=ha)
    # ΔE_τ, read between the levels of E₂ and E₃
    xa = 31.0
    ax.plot([0, xa + 1.5], [E2, E2], ":", color=SLATE, lw=0.8)
    ax.plot([tau / 60, xa + 1.5], [E3, E3], ":", color=SLATE, lw=0.8)
    span(ax, (xa, E2), (xa, E3))
    note(ax, "ΔE$_τ$ = E₃ − E₂\n(the I·R jump is not part of it)", (xa + 2.5, (E2 + E3) / 2 + 0.004))
    note(ax, "I·R", (-1.6, (E1 + E2) / 2), color=SLATE, ha="right")
    note(ax, "I·R", (tau / 60 + 1.6, E3 - IR / 2), color=SLATE)
    # ΔE_s, read at the end of the rest
    xb = (tau + t_rest) / 60 - 7
    span(ax, (xb, E1), (xb, E4))
    note(ax, "ΔE$_s$ = E₄ − E₁", (xb - 2.0, (E1 + E4) / 2), ha="right")
    ytop = E3 + 0.011
    note(ax, "pulse τ", (tau / 120, ytop), ha="center", va="top", color=GRAPHITE)
    note(ax, "rest, until dE/dt ≈ 0", (70, ytop), ha="center", va="top", color=GRAPHITE)
    ax.set_xlim(-27, (tau + t_rest) / 60 + 4)
    ax.set_ylim(E1 - 0.008, ytop + 0.001)
    ax.set_ylabel("E (V)")
    ax.set_title("One GITT step: current pulse, then rest", pad=8)
    plt.setp(ax.get_xticklabels(), visible=False)

    axI.plot(tm, np.where((t > 0) & (t <= tau), 1.0, 0.0), color=GRAPHITE, lw=1.3, drawstyle="steps-post")
    axI.set_ylim(-0.25, 1.45)
    axI.set_yticks([0, 1], ["0", "I"])
    axI.set_ylabel("current")
    axI.set_xlabel("time (min)")

    # E against √t during the pulse
    tp = np.linspace(15, tau, 40)
    axs.plot(np.sqrt(tp), E(tp), "o", color=TEAL, ms=3.2, label="E during the pulse")
    rt = np.array([0, np.sqrt(tau)])
    axs.plot(rt, E2 + dEt * rt / np.sqrt(tau), color=AMBER, lw=1.3, zorder=1, label="straight line through E₂ and E₃")
    axs.plot([0, 0], [E1, E2], ":", color=SLATE, lw=1.0)
    dot(axs, 0, E1); dot(axs, 0, E2); dot(axs, np.sqrt(tau), E3)
    note(axs, "E₁", (0.9, E1 + 0.0005), size=8.5)
    note(axs, "E₂", (0.9, E2 - 0.0028), size=8.5)
    note(axs, "E₃", (np.sqrt(tau) - 0.9, E3 + 0.0005), size=8.5, ha="right", va="bottom")
    note(axs, "I·R", (0.9, (E1 + E2) / 2 + 0.001), color=SLATE)
    note(axs, "linear in √t:\nthe pulse is short enough\n(τ ≪ L²/D)", (12.5, E1 + 0.0125), color=GRAPHITE)
    axs.set_xlim(-1.2, np.sqrt(tau) + 1.5)
    axs.set_ylim(E1 - 0.004, E3 + 0.009)
    axs.set_xlabel("√t  (s$^{1/2}$), t from the start of the pulse")
    axs.set_ylabel("E (V)")
    axs.set_title("During the pulse: E against √t", pad=8)
    axs.legend(fontsize=7, loc="upper left", frameon=False, handlelength=1.6)
    save(fig, "gitt-step-annotated.png")


# ───────────────────────── 2. PITT: staircase and one current decay ─────────────────────────
def film_step_current(t, Q, D, L, nterms=300):
    """Current after a small potential step into a planar film (blocking back, fixed surface).

    I(t) = (2QD/L²) Σ exp(−(2n+1)²π²Dt/(4L²)).  Short time: Cottrell, I = Q·√(D/πt)/L.
    Long time: one exponential, so ln I falls on a line of slope s = −π²D/(4L²).
    """
    t = np.asarray(t, float)
    n = np.arange(nterms)[:, None]
    series = np.sum(np.exp(-(2 * n + 1) ** 2 * np.pi**2 * D * t.ravel() / (4 * L**2)), axis=0)
    return (2 * Q * D / L**2) * series.reshape(t.shape)


def fig_pitt():
    D, L, Q = 1.0e-10, 2.0e-4, 2.0e-3            # cm² s⁻¹, cm (film thickness), C per step
    hold, I_bg, noise = 1200.0, 1.0e-8, 1.5e-9   # s, A, A
    rng = np.random.default_rng(7)
    t1 = np.linspace(1.0, hold, 1200)
    I_clean = film_step_current(t1, Q, D, L)
    I1 = I_clean + I_bg + noise * rng.standard_normal(t1.size)
    win = (t1 >= 150) & (t1 <= 500)
    s, c = np.polyfit(t1[win], np.log(I1[win]), 1)
    D_fit = -4 * L**2 * s / np.pi**2
    print("  PITT step")
    check("D from the long-time slope (cm²/s)", D_fit, D, 0.05)
    check("Cottrell limit at t = 2 s (A)", float(film_step_current(2.0, Q, D, L)), Q * np.sqrt(D / (np.pi * 2.0)) / L, 0.01)

    fig = plt.figure(figsize=(9.0, 3.7))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 1], height_ratios=[1, 2.4], hspace=0.14, wspace=0.26)
    axE = fig.add_subplot(gs[0, 0])
    axI = fig.add_subplot(gs[1, 0], sharex=axE)
    axL = fig.add_subplot(gs[:, 1])

    E0, dE, nstep = 3.740, 0.010, 3
    tE = np.r_[-4, np.repeat(np.arange(nstep) * hold / 60, 2), nstep * hold / 60]
    VE = np.r_[E0, E0, np.repeat(E0 + dE * np.arange(1, nstep + 1), 2)]
    axE.plot(tE, VE, color=GRAPHITE, lw=1.3)
    xs = 2 * hold / 60 - 3.0
    span(axE, (xs, E0 + dE), (xs, E0 + 2 * dE))
    note(axE, "step ΔE", (xs - 1.0, E0 + 1.5 * dE), ha="right")
    axE.set_ylabel("E (V)")
    axE.set_ylim(E0 - 0.004, E0 + 3 * dE + 0.004)
    axE.set_yticks([E0, E0 + dE, E0 + 2 * dE, E0 + 3 * dE])
    axE.set_title("PITT: potential staircase and current decays", pad=8)
    plt.setp(axE.get_xticklabels(), visible=False)

    axI.plot([-4, 0], [0, 0], color=TEAL, lw=1.5)
    for j in range(nstep):
        tj = (j * hold + t1) / 60
        axI.plot(np.r_[j * hold / 60, tj], 1e6 * np.r_[60e-6, I_clean + I_bg], color=TEAL, lw=1.5)
        if j == 1:
            axI.fill_between(tj, 1e6 * (I_clean + I_bg), color=AMBER, alpha=0.30, lw=0)
    note(axI, "area = ∫I dt = ΔQ of this step\n(ΔQ/ΔE against E gives dQ/dE)", (hold / 60 + 3.2, 21), color=INK)
    note(axI, "hold until I reaches\nthe cut-off current", (2 * hold / 60 + 3.2, 40), color=GRAPHITE)
    axI.set_ylim(-2, 58)
    axI.set_xlim(-4, nstep * hold / 60 + 1)
    axI.set_xlabel("time (min)")
    axI.set_ylabel("I (µA)")

    axL.axvspan(0, 45, color=MIST, alpha=0.45, lw=0)
    axL.axvspan(880, hold, color=MIST, alpha=0.45, lw=0)
    axL.plot(t1, np.log(np.abs(I1)), color=TEAL, lw=1.0, label="ln|I|")
    tf = np.array([150, 500])
    axL.plot(tf, s * tf + c, color=AMBER, lw=2.6, solid_capstyle="round", label="long-time fit, slope s")
    tx = np.array([40, 860])
    axL.plot(tx, s * tx + c, "--", color=AMBER, lw=0.9)
    note(axL, "short time:\n|I| ∝ t$^{-1/2}$\n(Cottrell)", (60, np.log(I1[0]) - 0.35), color=GRAPHITE, va="top")
    note(axL, "background\nand noise:\nend the fit\nbefore this", (hold - 12, s * 560 + c), color=GRAPHITE, ha="right", va="center")
    note(axL, "planar film, thickness L:\ns = −π²D/(4L²)\nD = −4L²s/π²", (470, s * 470 + c + 2.0), color=INK, va="center")
    axL.set_xlim(0, hold)
    axL.set_xlabel("time after the step (s)")
    axL.set_ylabel("ln |I|  (I in A)")
    axL.set_title("One step: ln|I| against time", pad=8)
    axL.legend(fontsize=7, loc="lower left", frameon=False)
    save(fig, "pitt-step-annotated.png")


# ───────────────────────── 3. GCD: what to read from one cycle ─────────────────────────
def fig_gcd():
    # battery-type cycle: numbers of the worked example on the page (3600 s charge, 3560 s discharge)
    t_ch, t_dis = 3600.0, 3560.0
    v_hi, v_lo, eta = 4.30, 2.70, 0.06           # cut-offs and overpotential (V)

    def v_eq(x):                                  # smooth sloping profile, SOC x in (0, 1)
        return 3.50 + 0.55 * (2 * x - 1) + 0.055 * np.log(x / (1 - x))

    xg = np.linspace(1e-4, 1 - 1e-4, 200001)
    x_lo = xg[np.argmin(np.abs(v_eq(xg) - (v_lo + eta)))]
    x_hi = xg[np.argmin(np.abs(v_eq(xg) - (v_hi - eta)))]
    tc = np.linspace(0, t_ch, 600)
    td = np.linspace(0, t_dis, 600)
    Vc = v_eq(x_lo + (x_hi - x_lo) * tc / t_ch) + eta
    Vd = v_eq(x_hi - (x_hi - x_lo) * td / t_dis) - eta
    I, m = 1.5e-3, 15e-3                           # A, g (worked example)
    q = I * t_dis / (3.6 * m)
    trapz = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    e = I * trapz(Vd, td) / (3.6 * m)
    print("  GCD")
    check("CE (%)", 100 * t_dis / t_ch, 98.9, 0.001)
    check("q (mAh/g)", q, 98.9, 0.001)
    check("charge ends at the upper cut-off (V)", Vc[-1], v_hi, 0.001)
    check("discharge ends at the lower cut-off (V)", Vd[-1], v_lo, 0.001)
    print(f"    average discharge voltage V̄ = E/q = {e / q:.3f} V")

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(9.0, 3.7), gridspec_kw={"width_ratios": [1.45, 1], "wspace": 0.24})
    ax.fill_between((t_ch + td) / 60, Vd, v_lo - 0.4, color=AMBER, alpha=0.13, lw=0)
    ax.plot(tc / 60, Vc, color=TEAL, lw=1.7)
    ax.plot((t_ch + td) / 60, Vd, color=AMBER, lw=1.7)
    ax.plot([t_ch / 60] * 2, [Vc[-1], Vd[0]], ":", color=SLATE, lw=1.0)
    for y, lab in ((v_hi, "upper cut-off"), (v_lo, "lower cut-off")):
        ax.axhline(y, ls=":", color=SLATE, lw=0.8)
    note(ax, "upper cut-off", (1.0, v_hi + 0.045), color=SLATE, size=7)
    note(ax, "lower cut-off", (1.0, v_lo - 0.06), color=SLATE, size=7)
    ya = v_hi + 0.38
    span(ax, (0, ya), (t_ch / 60, ya))
    span(ax, (t_ch / 60, ya), ((t_ch + t_dis) / 60, ya))
    note(ax, "Δt$_{ch}$", (t_ch / 120, ya + 0.075), ha="center")
    note(ax, "Δt$_{dis}$", ((t_ch + t_dis / 2) / 60, ya + 0.075), ha="center")
    note(ax, "drop at current reversal\n(I·R and polarisation)", (t_ch / 60 + 2.5, v_hi + 0.15), color=GRAPHITE, size=7)
    note(ax, "charge", (27, 3.36), color=TEAL, size=8, ha="left")
    note(ax, "discharge", (t_ch / 60 + 27, 3.95), color=INK, size=8, ha="left")
    note(ax, "q = I·Δt$_{dis}$ / (3.6·m)\nCE = Δt$_{dis}$ / Δt$_{ch}$\n(same I in both halves)", (3, 4.06), size=7.5)
    note(ax, "area down to 0 V = ∫V dt\nE = I·∫V dt / (3.6·m)\nV̄ = E / q", (t_ch / 60 + 9, 2.98), size=7.5)
    note(ax, "with I in A, Δt in s, m in g:\nq in mAh g⁻¹, E in mWh g⁻¹", (11.5, 2.93), color=SLATE, size=7)
    ax.set_xlim(-3, (t_ch + t_dis) / 60 + 4)
    ax.set_ylim(v_lo - 0.22, ya + 0.20)
    ax.set_xlabel("time (min)")
    ax.set_ylabel("voltage (V)")
    ax.set_title("Battery-type cell: one cycle at constant current", pad=8)

    # capacitor-type cell: V = q/C ± I·ESR
    Ic, C, ESR, vmax = 1.0e-3, 0.10, 40.0, 1.0     # A, F, Ω, V
    t_c = (vmax - Ic * ESR) * C / Ic               # time to reach vmax
    t_d = (vmax - 2 * Ic * ESR) * C / Ic           # time from the reversal down to 0 V
    tcc = np.linspace(0, t_c, 50)
    tdd = np.linspace(0, t_d, 50)
    Vcc = Ic * ESR + Ic * tcc / C
    Vdd = vmax - 2 * Ic * ESR - Ic * tdd / C
    slope = np.polyfit(tdd, Vdd, 1)[0]
    print("  GCD, capacitor")
    check("C = I/|dV/dt| (F)", Ic / abs(slope), C, 0.001)
    check("ESR = ΔV_IR/(2I) (Ω)", (Vcc[-1] - Vdd[0]) / (2 * Ic), ESR, 0.001)
    ax2.plot(np.r_[0, tcc], np.r_[0, Vcc], color=TEAL, lw=1.7)
    ax2.plot(t_c + np.r_[0, tdd], np.r_[Vcc[-1], Vdd], color=AMBER, lw=1.7)
    xr = t_c + 9
    ax2.plot([t_c, xr + 2], [Vcc[-1]] * 2, ":", color=SLATE, lw=0.8)
    ax2.plot([t_c, xr + 2], [Vdd[0]] * 2, ":", color=SLATE, lw=0.8)
    span(ax2, (xr, Vdd[0]), (xr, Vcc[-1]))
    note(ax2, "ΔV$_{IR}$ = 2·I·ESR", (xr + 3.5, (Vcc[-1] + Vdd[0]) / 2))
    ta, tb = t_c + 0.30 * t_d, t_c + 0.62 * t_d
    va, vb = np.interp([ta - t_c, tb - t_c], tdd, Vdd)
    ax2.plot([ta, tb, tb], [va, va, vb], color=INK, lw=0.9)
    note(ax2, "Δt", ((ta + tb) / 2, va + 0.045), ha="center")
    note(ax2, "ΔV", (tb + 3, (va + vb) / 2))
    note(ax2, "C = I / |ΔV/Δt|\n(straight part only,\nafter the drop)", (t_c + 34, 0.82), size=7.5, va="center")
    ax2.set_xlim(-4, t_c + t_d + 14)
    ax2.set_ylim(0, 1.16)
    ax2.set_xlabel("time (s)")
    ax2.set_ylabel("voltage (V)")
    ax2.set_title("Capacitor-type cell", pad=8)
    save(fig, "gcd-annotated.png")


# ───────────────────────── 4. CV: reading a reversible voltammogram ─────────────────────────
def reversible_cv(v, e_start, e_switch, e0, n=1, area=1.0, conc=1.0e-6, D=1.0e-6, T=298.15, dE=2.5e-4, back=True):
    """Voltammogram of a reversible couple with planar diffusion (only the reduced form present at the start).

    Nernst fixes the semi-integral of the current, m(t) = nFA·√D·C / (1 + exp(−nF(E − E°)/RT));
    the current is its semi-derivative (Grünwald–Letnikov sum). Units: V, V/s, cm², mol/cm³, cm²/s → A.
    back=False keeps sweeping forward, which gives the decaying baseline for the reverse peak.
    """
    up = np.arange(e_start, e_switch + dE / 2, dE)
    E = np.r_[up, up[-2::-1]] if back else np.r_[up, up[-1] + dE * np.arange(1, up.size)]
    m = n * FARADAY * area * np.sqrt(D) * conc / (1 + np.exp(-n * FARADAY * (E - e0) / (RGAS * T)))
    w = np.ones(E.size)
    for j in range(1, E.size):
        w[j] = w[j - 1] * (j - 1.5) / j
    i = np.convolve(m, w)[: E.size] / np.sqrt(dE / v)
    return E, i, up.size


def fig_cv():
    n, area, conc, D, e0, T = 1, 1.0, 1.0e-6, 1.0e-6, 0.200, 298.15   # worked example on the page
    e_start, e_switch, v = -0.10, 0.50, 0.050
    E, i, k = reversible_cv(v, e_start, e_switch, e0, n, area, conc, D, T)
    _, i_fwd, _ = reversible_cv(v, e_start, e_switch, e0, n, area, conc, D, T, back=False)
    ja = int(np.argmax(i[:k]))
    jc = k + int(np.argmin(i[k:]))
    i_pa, e_pa, e_pc = i[ja], E[ja], E[jc]
    i_pc = i_fwd[jc] - i[jc]                      # measured from the extrapolated forward baseline
    rs = 2.69e5 * n**1.5 * area * np.sqrt(D) * conc * np.sqrt(v)
    print("  CV")
    check("i_pa against Randles–Ševčík (A)", i_pa, rs, 0.01)
    check("ΔE_p (mV)", 1e3 * (e_pa - e_pc), 59.0, 0.04)
    check("i_pc/i_pa with the extrapolated baseline", i_pc / i_pa, 1.0, 0.03)
    check("E½ = (E_pa + E_pc)/2 (V)", (e_pa + e_pc) / 2, e0, 0.01)

    rates = np.array([0.005, 0.010, 0.020, 0.050, 0.100, 0.200])
    ip = np.array([reversible_cv(r, e_start, e_switch, e0, n, area, conc, D, T)[1].max() for r in rates])
    b = np.polyfit(np.log10(rates), np.log10(ip), 1)[0]
    check("b-value of the simulated couple", b, 0.5, 0.01)

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(9.0, 3.7), gridspec_kw={"width_ratios": [1.45, 1], "wspace": 0.25})
    uA = 1e6
    ax.axhline(0, color=MIST, lw=0.8)
    ax.plot(E, uA * i, color=TEAL, lw=1.7)
    ax.plot(E[k:], uA * i_fwd[k:], "--", color=SLATE, lw=1.0)
    note(ax, "baseline for i$_{pc}$: the forward\ncurrent, extrapolated in time", (-0.09, uA * i_fwd[-1] + 11), color=SLATE, size=7, ha="left")
    for j0, d in ((int(0.36 * k), 1), (k + int(0.80 * k), -1)):       # scan direction
        ax.annotate("", xy=(E[j0 + 12], uA * i[j0 + 12]), xytext=(E[j0], uA * i[j0]),
                    arrowprops=dict(arrowstyle="-|>", color=TEAL, lw=0, mutation_scale=13))
    ymin, ymax = uA * i.min() - 30, uA * i_pa + 16
    for e_p, y_p in ((e_pa, uA * i_pa), (e_pc, uA * i[jc])):
        ax.plot([e_p, e_p], [ymin + 13, y_p], ":", color=SLATE, lw=0.8)
    yb = ymin + 13
    span(ax, (e_pc, yb), (e_pa, yb))
    note(ax, "E$_{pc}$", (e_pc - 0.008, yb), ha="right")
    note(ax, "E$_{pa}$", (e_pa + 0.008, yb), ha="left")
    note(ax, "ΔE$_p$ = E$_{pa}$ − E$_{pc}$ ≈ 59/n mV\nE½ = (E$_{pa}$ + E$_{pc}$)/2", (e_pa + 0.062, yb + 2), ha="left", size=7.5)
    xa = e_pa + 0.012
    span(ax, (xa, 0), (xa, uA * i_pa))
    ax.plot([e_pa, xa + 0.004], [uA * i_pa] * 2, ":", color=SLATE, lw=0.8)
    note(ax, "i$_{pa}$", (xa + 0.008, uA * i_pa * 0.55))
    xc = e_pc - 0.012
    span(ax, (xc, uA * i_fwd[jc]), (xc, uA * i[jc]))
    ax.plot([xc - 0.004, e_pc], [uA * i[jc]] * 2, ":", color=SLATE, lw=0.8)
    note(ax, "i$_{pc}$", (xc - 0.008, uA * (i_fwd[jc] + i[jc]) / 2), ha="right")
    note(ax, "reversible couple:\ni$_{pa}$ / i$_{pc}$ ≈ 1,\nE$_p$ does not move with v", (-0.09, uA * i_pa * 0.80), size=7.5, va="center")
    ax.set_xlim(e_start - 0.01, e_switch + 0.01)
    ax.set_ylim(ymin, ymax)
    ax.set_xlabel("E (V vs reference)")
    ax.set_ylabel("i (µA)")
    ax.set_title("Reading one voltammogram (reversible couple, 50 mV s$^{-1}$)", pad=8)

    mv = 1e3 * rates
    ax2.loglog(mv, uA * ip, "o", color=TEAL, ms=5, zorder=3, label=f"diffusion-controlled: b = {b:.2f}")
    ax2.loglog(mv, uA * ip, color=TEAL, lw=1.2)
    ref = uA * ip[0] * (rates / rates[0])
    ax2.loglog(mv, ref, "--", color=AMBER, lw=1.4, label="surface-controlled: b = 1")
    ax2.set_xlabel("scan rate v (mV s$^{-1}$)")
    ax2.set_ylabel("i$_p$ (µA)")
    ax2.set_title("b-value: slope of log i$_p$ against log v", pad=8)
    ax2.legend(fontsize=7, loc="upper left", frameon=False)
    note(ax2, "i$_p$ = a·v$^b$\nfit b before using\nRandles–Ševčík", (30, uA * ip[0] * 1.15), size=7.5, va="center")
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
    ax2.xaxis.set_major_locator(FixedLocator([5, 10, 20, 50, 100, 200]))
    ax2.yaxis.set_major_locator(FixedLocator([20, 50, 100, 200, 500]))
    for axis in (ax2.xaxis, ax2.yaxis):
        axis.set_major_formatter(FuncFormatter(lambda val, _: f"{val:g}"))
        axis.set_minor_formatter(NullFormatter())
    save(fig, "cv-annotated.png")


# ───────────────────────── 5. EIS: reading a Nyquist plot ─────────────────────────
def randles(f, Rs, Rct, Cdl, sigma):
    """Z = R_s + 1 / ( jωC_dl + 1/(R_ct + Z_W) ),  Z_W = σ·ω^(−1/2)·(1 − j)."""
    w = 2 * np.pi * np.asarray(f, float)
    zw = sigma * (1 - 1j) / np.sqrt(w)
    return Rs + 1 / (1j * w * Cdl + 1 / (Rct + zw))


def fig_eis():
    Rs, Rct, tau, sigma = 8.0, 60.0, 0.050, 5.0   # Ω, Ω, s, Ω s^-1/2
    Cdl = tau / Rct
    f = np.logspace(5, -2, 8 * 7 + 1)             # 100 kHz to 10 mHz, 8 points per decade
    Z = randles(f, Rs, Rct, Cdl, sigma)
    ff = np.logspace(5, -2, 20001)
    Zf = randles(ff, Rs, Rct, Cdl, sigma)
    arc = ff > 0.4
    ja = np.flatnonzero(arc)[np.argmax(-Zf.imag[arc])]
    f_apex = ff[ja]
    print("  EIS")
    check("high-frequency intercept (Ω)", Zf.real[0], Rs, 0.01)
    check("apex frequency (Hz)", f_apex, 1 / (2 * np.pi * tau), 0.08)
    check("arc height against R_ct/2 (Ω)", -Zf.imag[ja], Rct / 2, 0.08)
    lowf = ff < 0.05
    slope = np.polyfit(Zf.real[lowf], -Zf.imag[lowf], 1)[0]
    check("low-frequency slope (1 = exactly 45°)", slope, 1.0, 0.12)

    fig = plt.figure(figsize=(9.0, 3.75))
    gs = fig.add_gridspec(1, 2, width_ratios=[2.05, 1], wspace=0.06)
    ax = fig.add_subplot(gs[0, 0])
    axc = fig.add_subplot(gs[0, 1])
    ax.plot(Zf.real, -Zf.imag, color=TEAL, lw=1.2)
    ax.plot(Z.real, -Z.imag, "o", color=TEAL, ms=3.2)
    for fd, lab, dx, dy, ha in ((1e2, "100 Hz", -1.8, 1.2, "right"), (1e1, "10 Hz", -2.2, 1.6, "right"),
                                (1e0, "1 Hz", 2.2, 2.2, "left"), (1e-1, "0.1 Hz", 2.2, -2.2, "left"),
                                (1e-2, "10 mHz", 2.4, -0.8, "left")):
        zd = randles(fd, Rs, Rct, Cdl, sigma)
        ax.plot([zd.real], [-zd.imag], "o", color=AMBER, mec=INK, mew=0.6, ms=5, zorder=4)
        note(ax, lab, (zd.real + dx, -zd.imag + dy), size=7, color=GRAPHITE, ha=ha)
    yd = -6.5
    span(ax, (0, yd), (Rs, yd))
    span(ax, (Rs, yd), (Rs + Rct, yd))
    for x in (Rs, Rs + Rct):
        ax.plot([x, x], [yd - 1.5, 0], ":", color=SLATE, lw=0.8)
    note(ax, "R$_s$", (Rs / 2, yd - 4.0), ha="center")
    note(ax, "R$_{ct}$ = diameter of the arc", (Rs + Rct / 2, yd - 4.0), ha="center")
    za = Zf[ja]
    ax.plot([za.real], [-za.imag], "o", color=AMBER, mec=INK, mew=0.7, ms=6.5, zorder=5)
    f_shown = round(float(f_apex), 1)             # the text shows one decimal; τ is computed from that value
    note(ax, f"apex of the arc: f = {f_shown:.1f} Hz\nτ = 1/(2πf) = {1e3 / (2 * np.pi * f_shown):.0f} ms\nC$_{{dl}}$ = τ / R$_{{ct}}$",
         (za.real + 1.5, -za.imag - 4.6), ha="center", va="top")
    note(ax, "diffusion (Warburg):\nline at about 45°", (77, 31.5), ha="center", va="center", color=INK)
    ax.annotate("", xy=(62, 38.5), xytext=(12, 38.5),
                arrowprops=dict(arrowstyle="-|>", color=SLATE, lw=0.9, mutation_scale=9))
    note(ax, "frequency decreases", (37, 41.3), color=SLATE, size=7, ha="center")
    ax.set_aspect("equal")
    ax.set_anchor("N")
    ax.set_xlim(-3, 100)
    ax.set_ylim(-13.5, 45)
    ax.set_yticks([0, 10, 20, 30, 40])
    ax.set_xlabel("Z′ (Ω)")
    ax.set_ylabel("−Z″ (Ω)")
    ax.set_title("Reading a Nyquist plot (equal axes)", pad=8)

    # circuit
    axc.set_xlim(0, 10); axc.set_ylim(0, 10); axc.axis("off")
    axc.set_title("The circuit behind it (Randles)", pad=8)
    lw = 1.2

    def wire(xs, ys):
        axc.plot(xs, ys, color=GRAPHITE, lw=lw, solid_capstyle="round")

    def box(x, y, w, h, label):
        axc.add_patch(Rectangle((x, y - h / 2), w, h, fc="white", ec=GRAPHITE, lw=lw, zorder=3))
        axc.text(x + w / 2, y, label, ha="center", va="center", fontsize=8, color=INK, zorder=4)

    ym, yt, yb = 7.0, 8.2, 5.8
    wire([0.2, 0.9], [ym, ym]); box(0.9, ym, 1.9, 0.9, "R$_s$"); wire([2.8, 3.7], [ym, ym])
    wire([3.7, 3.7], [yb, yt]); wire([9.3, 9.3], [yb, yt]); wire([9.3, 9.9], [ym, ym])
    wire([3.7, 6.3], [yt, yt]); wire([6.7, 9.3], [yt, yt])                 # capacitor branch
    wire([6.3, 6.3], [yt - 0.55, yt + 0.55]); wire([6.7, 6.7], [yt - 0.55, yt + 0.55])
    axc.text(6.5, yt + 0.85, "C$_{dl}$", ha="center", va="bottom", fontsize=8, color=INK)
    wire([3.7, 4.2], [yb, yb]); box(4.2, yb, 1.9, 0.9, "R$_{ct}$"); wire([6.1, 6.9], [yb, yb])
    box(6.9, yb, 1.7, 0.9, "W"); wire([8.6, 9.3], [yb, yb])
    rows = (("R$_s$", "electrolyte, contacts, wiring:\nhigh-frequency intercept"),
            ("R$_{ct}$ ∥ C$_{dl}$", "charge transfer: the arc,\napex at f = 1/(2π·R$_{ct}$·C$_{dl}$)"),
            ("W", "diffusion: the low-frequency line"))
    y = 4.1
    for sym, txt in rows:
        axc.text(0.2, y, sym, ha="left", va="top", fontsize=8, color=TEAL, fontweight="bold")
        axc.text(3.1, y, txt, ha="left", va="top", fontsize=7.3, color=INK, linespacing=1.25)
        y -= 1.45
    save(fig, "eis-nyquist-annotated.png")


# ───────────────────────── 6. From the question to the technique ─────────────────────────
def fig_map():
    """Each row repeats what the four technique guides on the page say they answer; nothing is added."""
    rows = (
        ("How much charge does the cell store, how efficiently,\nand for how many cycles?",
         "GCD",
         "capacity, Coulombic efficiency, energy and average voltage,\ncycle life, rate capability; C and ESR for capacitors"),
        ("At what potential does it react? Is the reaction reversible,\nand is it diffusion- or surface-controlled?",
         "CV",
         "redox potentials, reversibility, the b-value,\nan apparent D, capacitance"),
        ("How fast does the working ion move in the solid, and what\nis the equilibrium potential at each state of charge?",
         "GITT / PITT",
         "apparent D against SOC, the OCV curve,\noverpotential and resistance against SOC"),
        ("Which process limits the cell: ohmic, interfacial film,\ncharge transfer or diffusion?",
         "EIS + DRT",
         "R$_s$, R$_{ct}$ and the Warburg line; the DRT separates\noverlapping arcs by their time constants"),
    )
    fig, ax = plt.subplots(figsize=(9.0, 3.5))
    ax.set_xlim(0, 100); ax.set_ylim(0, 4.62); ax.axis("off")
    xq, wq, xt, wt, xr = 0.5, 41.0, 46.5, 12.5, 64.5
    for x, head, ha in ((xq + 1.2, "START FROM THE QUESTION", "left"), (xt + wt / 2, "TECHNIQUE", "center"),
                        (xr, "WHAT YOU READ FROM IT", "left")):
        ax.text(x, 4.42, head, fontsize=7, color=SLATE, ha=ha, va="center", fontweight="bold")
    for r, (q, tech, reads) in enumerate(rows):
        y = 3.62 - r * 1.06
        ax.add_patch(FancyBboxPatch((xq, y - 0.40), wq, 0.80, boxstyle="round,pad=0,rounding_size=0.12",
                                    fc="#F4F5F3", ec=MIST, lw=0.8, mutation_aspect=0.05))
        ax.text(xq + 1.2, y, q, fontsize=8, color=INK, ha="left", va="center", linespacing=1.3)
        ax.add_patch(FancyBboxPatch((xt, y - 0.27), wt, 0.54, boxstyle="round,pad=0,rounding_size=0.12",
                                    fc=TEAL, ec=TEAL, lw=0.8, mutation_aspect=0.05))
        ax.text(xt + wt / 2, y, tech, fontsize=8.5, color="white", ha="center", va="center", fontweight="bold")
        for x0, x1 in ((xq + wq + 0.6, xt - 0.6), (xt + wt + 0.6, xr - 1.6)):
            ax.annotate("", xy=(x1, y), xytext=(x0, y),
                        arrowprops=dict(arrowstyle="-|>", color=SLATE, lw=0.9, shrinkA=0, shrinkB=0, mutation_scale=9))
        ax.text(xr, y, reads, fontsize=8, color=INK, ha="left", va="center", linespacing=1.3)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
    save(fig, "technique-map.png")


# ───────────────────────── 7. Particle counting: what the shape filter keeps ─────────────────────────
def _flow(ax, boxes, y, h, x0=0.5, x1=99.5, gap=3.2, size=7.5, fc="#F4F5F3", highlight=None):
    """A row of text boxes joined by arrows, on an axis that runs 0–100 in x."""
    n = len(boxes)
    w = (x1 - x0 - gap * (n - 1)) / n
    for k, text in enumerate(boxes):
        x = x0 + k * (w + gap)
        hot = highlight is not None and k == highlight
        ax.add_patch(Rectangle((x, y - h / 2), w, h, fc="white" if hot else fc, ec=AMBER if hot else MIST,
                               lw=1.6 if hot else 0.8))
        ax.text(x + w / 2, y, text, fontsize=size, color=INK, ha="center", va="center", linespacing=1.3)
        if k < n - 1:
            ax.annotate("", xy=(x + w + gap - 0.3, y), xytext=(x + w + 0.3, y),
                        arrowprops=dict(arrowstyle="-|>", color=SLATE, lw=0.9, shrinkA=0, shrinkB=0, mutation_scale=8))
    return w


def fig_shapes():
    """Circularity of test shapes, measured with the same scikit-image call as cellpose_sem_count.py."""
    try:
        from skimage import measure
    except ImportError:
        print("  shape filter: scikit-image is not installed, figure skipped")
        return
    from matplotlib.colors import ListedColormap
    N, c = 200, 100
    yy, xx = np.mgrid[:N, :N]
    th, r = np.arctan2(yy - c, xx - c), np.hypot(xx - c, yy - c)
    rod = (np.abs(yy - c) <= 16) & (np.abs(xx - c) <= 60)
    rod |= ((xx - (c - 60)) ** 2 + (yy - c) ** 2 <= 16**2) | ((xx - (c + 60)) ** 2 + (yy - c) ** 2 <= 16**2)
    shapes = (
        ("disc", r <= 45),
        ("ellipse", ((xx - c) / 58) ** 2 + ((yy - c) / 42) ** 2 <= 1),
        ("long ellipse", ((xx - c) / 72) ** 2 + ((yy - c) / 33) ** 2 <= 1),
        ("two fused\nparticles", ((xx - (c - 27)) ** 2 + (yy - c) ** 2 <= 34**2) | ((xx - (c + 27)) ** 2 + (yy - c) ** 2 <= 34**2)),
        ("rod", rod),
        ("rough\nparticle", r <= 46 * (1 + 0.22 * np.sin(5 * th) + 0.10 * np.sin(11 * th + 1.0))),
    )

    def measure_shape(mask):                      # the two lines of the script that matter here
        p = measure.regionprops_table(mask.astype(int), properties=("area", "perimeter",
                                                                    "major_axis_length", "minor_axis_length"))
        return 4.0 * np.pi * p["area"][0] / p["perimeter"][0] ** 2, p["major_axis_length"][0] / p["minor_axis_length"][0]

    threshold = 0.7                               # the value in the script's own example
    results = [(name, mask) + measure_shape(mask) for name, mask in shapes]
    discs = [measure_shape(np.hypot(xx - c, yy - c) <= rad)[0] for rad in range(8, 91, 2)]
    print("  particle shape filter")
    print(f"    digitised discs of radius 8 to 90 px score {min(discs):.2f} to {max(discs):.2f}")
    if not (0.86 < min(discs) and max(discs) < 0.97):
        raise SystemExit("check failed: disc circularity outside the range quoted in the caption")
    kept = [circ >= threshold for _, _, circ, _ in results]
    print("    kept at 0.7:", ", ".join(n.replace("\n", " ") for (n, *_), k in zip(results, kept) if k))
    if kept != [True, True, True, False, False, False]:
        raise SystemExit("check failed: kept/removed pattern differs from the caption")

    fig = plt.figure(figsize=(9.0, 4.0))
    gs = fig.add_gridspec(2, 6, height_ratios=[1.0, 2.5], hspace=0.30, wspace=0.08,
                          left=0.02, right=0.98, top=0.93, bottom=0.03)
    axp = fig.add_subplot(gs[0, :])
    axp.set_xlim(0, 100); axp.set_ylim(0, 10); axp.axis("off")
    axp.set_title("What cellpose_sem_count.py does, step by step", pad=6)
    _flow(axp, ("SEM image; cut off the\ninfo banner (--crop-bottom)",
                "Cellpose-SAM draws one\nmask per particle",
                "filter by size and shape\n(--min-area, --min-circularity)",
                "measure each particle\nin nm (--pixel-size)",
                "CSV, outline overlay,\nsize histogram"), y=5, h=7.6, gap=2.2, size=7.2, highlight=2)
    for k, (name, mask, circ, aspect) in enumerate(results):
        ax = fig.add_subplot(gs[1, k])
        ax.imshow(np.where(mask, 1.0, np.nan), cmap=ListedColormap([TEAL if kept[k] else MIST]), interpolation="nearest")
        ax.set_xlim(0, N); ax.set_ylim(N + 150, -42); ax.axis("off")
        ax.text(c, -22, name, ha="center", va="center", fontsize=8, color=INK, linespacing=1.15)
        ax.text(c, N + 28, f"circularity {circ:.2f}", ha="center", va="center", fontsize=8, color=INK)
        ax.text(c, N + 66, f"aspect ratio {aspect:.1f}", ha="center", va="center", fontsize=7.5, color=SLATE)
        ax.text(c, N + 108, "kept" if kept[k] else "removed", ha="center", va="center", fontsize=8.5,
                color=TEAL if kept[k] else GRAPHITE, fontweight="bold")
    fig.text(0.5, 0.675, "The shape filter at --min-circularity 0.7   (circularity = 4πA / P², from the mask area A and perimeter P)",
             ha="center", va="center", fontsize=8.5, color=INK)
    save(fig, "sem-shape-filter.png")


# ───────────────────────── 8. Molecular simulation: the path through the validation gate ─────────────────────────
def fig_md():
    """A diagram of the workflow that the Molecular simulation panel describes; it adds nothing to that text."""
    fig, ax = plt.subplots(figsize=(9.0, 3.0))
    ax.set_xlim(0, 100); ax.set_ylim(1.0, 10); ax.axis("off")
    gap, yc, h = 2.4, 6.5, 5.8
    steps = (("QUESTION", "which descriptor\nlinks structure,\ntransport and\nthe measured\nresponse?"),
             ("BUILD THE MODEL", "simulation box\n(Packmol); every\nparameter traced\nto a primary\nsource"),
             ("VALIDATION GATE", "density,\nion–solvent\ndistances,\ncoordination, RDF,\ndiffusion, and\ncomparison with\nexperiment"),
             ("PRODUCTION", "GROMACS or\nLAMMPS on\ncloud GPUs"),
             ("DESCRIPTORS", "coordination,\ntransport,\ninterface:\nthe CTI chain"),
             ("COMPARE", "with EIS/DRT,\nRaman, XAS and\nelectrochemical\ndata"))
    w = _flow(ax, [""] * len(steps), y=yc, h=h, gap=gap, highlight=2)
    for k, (head, body) in enumerate(steps):       # same heading line and same first text line in every box
        xc = 0.5 + k * (w + gap) + w / 2
        ax.text(xc, yc + h / 2 - 0.80, head, fontsize=6.7, fontweight="bold", color=INK, ha="center", va="center")
        ax.text(xc, yc + h / 2 - 1.55, body, fontsize=6.9, color=INK, ha="center", va="top", linespacing=1.3)
    x0 = 0.5
    xb = x0 + 1 * (w + gap) + w / 2                # centre of "build the model"
    xg = x0 + 2 * (w + gap) + w / 2                # centre of the gate
    yb = yc - h / 2
    ax.plot([xg, xg, xb], [yb, yb - 1.25, yb - 1.25], color=AMBER, lw=1.3, solid_capstyle="butt")
    ax.annotate("", xy=(xb, yb), xytext=(xb, yb - 1.3),
                arrowprops=dict(arrowstyle="-|>", color=AMBER, lw=1.3, shrinkA=0, shrinkB=0, mutation_scale=9))
    ax.text(xb - w / 2, yb - 2.25, "not passed: revise the model. Only a model that passes goes on to production.",
            ha="left", va="center", fontsize=7.2, color=INK)
    save(fig, "md-validation-workflow.png")


# ───────────────────────── 9. Battery checklist: reporting several cells ─────────────────────────
def fig_cells():
    """The three plots that the Battery reporting checklist asks for, drawn for three synthetic cells."""
    Q = np.array([144.0, 148.0, 152.0])            # mAh/g at cycle 1: the page's example, 148 ± 4 (n = 3)
    mean, sd = Q.mean(), Q.std(ddof=1)
    rep = int(np.argmin(np.abs(Q - mean)))         # the cell closest to the mean
    v_cut = 2.80

    def v_dis(x):                                  # two plateaus, then a knee down to the cut-off at x = 1
        return 3.80 - 0.08 * x - 0.30 / (1 + np.exp(-(x - 0.5) / 0.002)) - 0.62 * np.exp((x - 1) / 0.025)

    q_all = np.linspace(0, Q.min(), 6000)          # the range that every cell covers
    v_avg = np.mean([v_dis(q_all / Qi) for Qi in Q], axis=0)
    win = (q_all > 70) & (q_all < 78)
    steep = -np.gradient(v_avg, q_all)[win] > 0.05                      # V per mAh/g
    n_steps = int(np.sum(np.diff(steep.astype(int)) == 1) + steep[0])
    print("  several cells")
    check("mean capacity (mAh/g)", mean, 148.0, 1e-6)
    check("SD for n = 3 (mAh/g)", sd, 4.0, 1e-6)
    check("each cell ends at the cut-off (V)", float(v_dis(1.0)), v_cut, 1e-6)
    check("steps in the point-by-point average", n_steps, 3, 1e-6)
    print(f"    the average stops at {q_all[-1]:.0f} mAh/g and {v_avg[-1]:.2f} V, above the {v_cut:.2f} V cut-off")
    if v_avg[-1] < v_cut + 0.1:
        raise SystemExit("check failed: the average was expected to stop above the cut-off")

    fig, (ax, ax2, ax3) = plt.subplots(1, 3, figsize=(9.0, 3.5),
                                       gridspec_kw={"width_ratios": [1.3, 1, 0.92], "wspace": 0.36})
    # (a) voltage curves
    for k, Qi in enumerate(Q):
        if k == rep:
            continue
        q = np.linspace(0, Qi, 3000)
        ax.plot(q, v_dis(q / Qi), color=MIST, lw=1.2, label="other cells (faint)" if k == 0 else None)
    q = np.linspace(0, Q[rep], 3000)
    ax.plot(q, v_dis(q / Q[rep]), color=TEAL, lw=1.8, label="closest to the mean:\nshow this one")
    ax.plot(q_all, v_avg, "--", color=AMBER, lw=1.5, label="point-by-point\naverage: do not use")
    ax.axhline(v_cut, ls=":", color=SLATE, lw=0.8)
    note(ax, "cut-off", (100, v_cut - 0.05), color=SLATE, size=7)
    ax.set_xlim(0, 172); ax.set_ylim(2.68, 4.02)
    ax.set_xlabel("specific capacity (mAh g$^{-1}$)"); ax.set_ylabel("voltage (V)")
    ax.set_title("Voltage curves", pad=8)
    ax.legend(loc="upper right", fontsize=6.6, frameon=False, handlelength=1.6, labelspacing=0.7,
              borderaxespad=0.0, handletextpad=0.5)
    axin = ax.inset_axes([0.09, 0.155, 0.43, 0.315])
    for k, Qi in enumerate(Q):
        qz = np.linspace(69, 79, 1500)
        axin.plot(qz, v_dis(qz / Qi), color=TEAL if k == rep else MIST, lw=1.6 if k == rep else 1.1)
    zoom = (q_all > 69) & (q_all < 79)
    axin.plot(q_all[zoom], v_avg[zoom], "--", color=AMBER, lw=1.5)
    axin.set_xlim(69, 79); axin.set_ylim(3.40, 3.80)
    axin.set_xticks([70, 74, 78]); axin.set_yticks([3.5, 3.7])
    axin.tick_params(labelsize=6, length=2, pad=1.5)
    axin.set_title("plateau change, enlarged", fontsize=6.6, pad=3, color=GRAPHITE)
    ax.add_patch(Rectangle((69, 3.40), 10, 0.40, fc="none", ec=SLATE, lw=0.7))

    # (b) capacity against cycle
    n = np.arange(1, 101)
    fade = np.array([9e-4, 6e-4, 5e-4])            # fraction per cycle, one value per cell
    Qn = Q[:, None] * (1 - fade[:, None] * (n - 1))
    m, s_ = Qn.mean(axis=0), Qn.std(axis=0, ddof=1)
    ax2.fill_between(n, m - s_, m + s_, color=TEAL, alpha=0.18, lw=0, label="± SD")
    for k in range(3):
        ax2.plot(n, Qn[k], color=SLATE, lw=0.8, label="each cell" if k == 0 else None)
    ax2.plot(n, m, color=TEAL, lw=1.9, label="mean")
    note(ax2, f"cycle 1:\n{m[0]:.0f} ± {s_[0]:.0f} mAh g$^{{-1}}$\n(n = 3)", (4, 160.5), size=7, va="center")
    note(ax2, f"cycle 100:\n{m[-1]:.0f} ± {s_[-1]:.0f}", (97, 124.5), size=7, ha="right")
    ax2.set_xlim(0, 101); ax2.set_ylim(118, 166)
    ax2.set_xlabel("cycle number"); ax2.set_ylabel("capacity (mAh g$^{-1}$)")
    ax2.set_title("Capacity against cycle", pad=8)
    ax2.legend(loc="lower left", fontsize=6.6, frameon=False, handlelength=1.6, borderaxespad=0.3)

    # (c) rate summary
    rates = ["0.2C", "0.5C", "1C", "2C"]
    base = np.array([1.00, 0.95, 0.88, 0.76])
    tilt = np.array([-0.012, 0.0, 0.008])          # how each cell departs from the others as the rate rises
    Qr = Q[:, None] * (base[None, :] + tilt[:, None] * np.arange(4)[None, :])
    mr, sr = Qr.mean(axis=0), Qr.std(axis=0, ddof=1)
    x = np.arange(4)
    ax3.bar(x, mr, width=0.62, color=TEAL, alpha=0.28, ec=TEAL, lw=0.9)
    ax3.errorbar(x, mr, yerr=sr, fmt="none", ecolor=INK, elinewidth=1.0, capsize=3, capthick=1.0, zorder=4)
    for k, dx in enumerate((-0.17, 0.0, 0.17)):
        ax3.plot(x + dx, Qr[k], "o", color=AMBER, mec=INK, mew=0.6, ms=4.2, zorder=5)
    ax3.set_xticks(x); ax3.set_xticklabels(rates)
    ax3.set_xlim(-0.6, 3.6); ax3.set_ylim(0, 178)
    ax3.set_xlabel("rate"); ax3.set_ylabel("capacity (mAh g$^{-1}$)")
    ax3.set_title("Rate summary", pad=8)
    note(ax3, "bar = mean, error bar = SD,\npoints = the three cells", (-0.45, 168), size=6.8, va="center")
    print(f"    cycle 100: {m[-1]:.1f} ± {s_[-1]:.1f} mAh/g;  2C: {mr[-1]:.1f} ± {sr[-1]:.1f} mAh/g")
    save(fig, "cells-reporting.png")


# ───────────────────────── 10. Lab palette: what it looks like in use ─────────────────────────
def fig_palette():
    """Three small plots drawn with labpalette.py only: the colour cycle, the teal ramp, the diverging ramp."""
    names = lp.CAT_NAMES[:4]
    print("  palette in use")
    for name, want in zip(names, ("teal", "amber", "rust", "skyblue")):
        if name != want:
            raise SystemExit("check failed: the order of the categorical colours has changed")
    cycle = plt.rcParams["axes.prop_cycle"].by_key()["color"][:4]
    if [c.upper() for c in cycle] != [lp.C[k].upper() for k in names]:
        raise SystemExit("check failed: lp.apply() does not cycle teal, amber, rust, skyblue")
    print("    check  colour cycle after lp.apply():", ", ".join(names))

    fig, (ax, ax2, ax3) = plt.subplots(1, 3, figsize=(9.0, 3.2),
                                       gridspec_kw={"width_ratios": [1.35, 1, 1], "wspace": 0.38})
    n = np.arange(0, 201, 25)
    nn = np.linspace(0, 200, 200)
    groups = (("control", 1.6e-3, "o"), ("effect of interest", 0.5e-3, "s"),
              ("3rd condition", 1.1e-3, "^"), ("4th condition", 2.3e-3, "D"))
    k0 = groups[0][1]
    ax.fill_between(nn, 100 * np.exp(-k0 * 1.25 * nn), 100 * np.exp(-k0 * 0.75 * nn),
                    color=lp.C["sand"], alpha=0.55, lw=0, label="band (sand)")
    for label, k, mk in groups:                    # no colour is named here: the cycle supplies them in order
        ax.plot(n, 100 * np.exp(-k * n), marker=mk, ms=4, lw=1.5, label=label)
    ax.set_xlabel("cycle number"); ax.set_ylabel("capacity retention (%)")
    ax.set_xlim(-5, 205); ax.set_ylim(55, 103)
    ax.set_title("Groups: colour cycle, in order", pad=8)
    ax.legend(loc="lower left", fontsize=6.6, frameon=False, handlelength=2.2, borderaxespad=0.3)

    # a diffraction peak that moves to lower angle during charge and back during discharge (synthetic)
    two_theta, hours = np.linspace(18.3, 19.7, 240), np.linspace(0, 10, 200)
    tt, hh = np.meshgrid(two_theta, hours)
    centre = 19.25 - 0.45 * np.sin(np.pi * hh / 10) ** 2
    inten = np.exp(-((tt - centre) ** 2) / (2 * 0.085**2))
    change = inten - inten[0]                      # every scan minus the first scan
    ext = (two_theta[0], two_theta[-1], hours[0], hours[-1])
    im = ax2.imshow(inten, cmap=lp.cmap("teal"), vmin=0, vmax=1, origin="lower", extent=ext, aspect="auto")
    ax2.set_title("Magnitude: teal ramp", pad=8)
    cb = fig.colorbar(im, ax=ax2, fraction=0.06, pad=0.04, ticks=[0, 0.5, 1])
    cb.set_label("normalised intensity", fontsize=7, labelpad=3)
    im3 = ax3.imshow(change, cmap=lp.cmap("diverging"), vmin=-1, vmax=1, origin="lower", extent=ext, aspect="auto")
    ax3.set_title("Signed: diverging ramp", pad=8)
    cb3 = fig.colorbar(im3, ax=ax3, fraction=0.06, pad=0.04, ticks=[-1, 0, 1])
    cb3.set_label("change from the first scan", fontsize=7, labelpad=1)
    for a in (ax2, ax3):
        a.set_xticks([18.5, 19.0, 19.5]); a.set_yticks([0, 5, 10])
        a.set_xlabel("2θ (°)")
    ax2.set_ylabel("time (h)")
    ax3.set_yticklabels([])
    if abs(float(change.max()) - 1.0) > 0.02 or abs(float(change.min()) + 1.0) > 0.02:
        raise SystemExit("check failed: the change map no longer spans −1 to 1")
    print(f"    check  change from the first scan spans {change.min():.2f} to {change.max():.2f}")
    save(fig, "palette-in-use.png")


FIGURES = {"gitt": fig_gitt, "pitt": fig_pitt, "gcd": fig_gcd, "cv": fig_cv, "eis": fig_eis, "map": fig_map,
           "shapes": fig_shapes, "md": fig_md, "cells": fig_cells, "palette": fig_palette}


def main():
    names = sys.argv[1:] or list(FIGURES)
    for name in names:
        if name not in FIGURES:
            raise SystemExit(f"unknown figure '{name}'; choose from: {', '.join(FIGURES)}")
        FIGURES[name]()


if __name__ == "__main__":
    main()
