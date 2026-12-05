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
gitt_pitt.py — compute the diffusion coefficient from GITT (and PITT) data.
============================================================================
Takes a galvanostatic-intermittent-titration run as arrays (time, current,
voltage; "Quick start" below shows how to load a CSV), finds each pulse+rest
step, and returns the chemical (apparent) diffusion coefficient D vs state of
charge using the Weppner–Huggins equation:

        4      ( m_B · V_M )²   ( ΔE_s )²
  D  =  ───  · (───────────)  · (──────)        valid for   τ ≪ L²/D
        π·τ    (  M_B · S  )     ( ΔE_τ )

    τ     pulse duration (s)
    m_B   active-material mass (g)         M_B  molar mass (g/mol)
    V_M   molar volume (cm³/mol)           S    electrode–electrolyte area (cm²)
    ΔE_s  equilibrium (OCV) change of the step  = E4 − E1
    ΔE_τ  transient change during the pulse (IR removed) = E3 − E2

Read the guide (gitt-pitt-guide.md) for the assumptions and caveats. The
absolute D is only a RELATIVE measure — S and L are the big uncertainties.

Quick start
-----------
    python gitt_pitt.py                 # runs a built-in synthetic demo + plot

    # with your own data:
    import numpy as np, gitt_pitt as gp
    t, I, V = np.loadtxt("mydata.csv", delimiter=",", unpack=True)   # s, A, V
    P = gp.PARAMS(m_B=1.5e-3, M_B=96.0, V_M=20.0, S=1.13)            # EDIT THESE
    soc, D, steps = gp.analyse_gitt(t, I, V, P)
    gp.plot_gitt(t, I, V, soc, D, save="gitt.png")

Tested with Python 3.13, NumPy 2.5 and Matplotlib 3.11.
"""
from dataclasses import dataclass
import numpy as np

PI = np.pi
# NumPy renamed trapz -> trapezoid; recent releases have only the new name.
_trapz = np.trapezoid if hasattr(np, "trapezoid") else np.trapz


@dataclass
class PARAMS:
    """Everything the Weppner–Huggins equation needs. EDIT for your electrode."""
    m_B: float   # active-material mass, g
    M_B: float   # molar mass, g/mol
    V_M: float   # molar volume, cm^3/mol  (= M_B / density)
    S:   float   # electrode–electrolyte contact area, cm^2 (geometric or BET — say which)


def D_weppner_huggins(tau, dEs, dEt, P):
    """Chemical diffusion coefficient (cm^2/s) for one GITT step.

    tau : pulse duration [s];  dEs, dEt : ΔE_s, ΔE_τ [V] (use magnitudes).
    """
    pref = 4.0 / (PI * tau)
    geom = (P.m_B * P.V_M) / (P.M_B * P.S)          # cm  (units: g·cm^3/mol / (g/mol·cm^2) = cm)
    return pref * geom**2 * (abs(dEs) / abs(dEt))**2   # cm^2/s


def _segments(I, thresh=None):
    """Split a run into alternating (pulse, rest) index ranges by |current|."""
    I = np.asarray(I, float)
    if thresh is None:
        thresh = 0.05 * np.max(np.abs(I))            # 5% of peak current
    on = np.abs(I) > thresh
    edges = np.flatnonzero(np.diff(on.astype(int)) != 0) + 1
    bounds = np.concatenate(([0], edges, [len(I)]))
    segs = []
    for a, b in zip(bounds[:-1], bounds[1:]):
        segs.append(("pulse" if on[a] else "rest", a, b))
    return segs


def analyse_gitt(t, I, V, P):
    """Return (soc_fraction, D_array, steps). One D per current pulse.

    Per step: E1 = end of the previous rest, E2 = first pulse point (with IR),
    E3 = last pulse point, E4 = end of the following rest. τ runs from the first
    pulse point to the first point of the rest. A pulse with no rest before it is
    skipped, because its E1 is not known. Each step also carries r2_sqrt,
    the R² of a straight-line fit of E against √t during the pulse: the equation
    assumes that line, so treat a step with R² well below 0.99 with suspicion.

    soc_fraction is the share of the charge passed in this run (0 to 1), counted
    from the start of the file. Analyse a charge run and a discharge run as two
    separate calls; for a discharge run the value is the depth of discharge.
    """
    t, I, V = map(lambda x: np.asarray(x, float), (t, I, V))
    segs = _segments(I)
    steps, Ds, cap = [], [], 0.0
    total_cap = _trapz(np.abs(I), t) / 3600.0      # A·h, for SOC scaling
    for k, (kind, a, b) in enumerate(segs):
        if kind != "pulse":
            continue
        step_cap = _trapz(np.abs(I[a:b]), t[a:b]) / 3600.0
        cap += step_cap
        if a == 0:                                   # no rest before the pulse: E1 is unknown
            continue
        tau = (t[b] if b < len(t) else t[b - 1]) - t[a]
        E2, E3 = V[a], V[b - 1]
        E1 = V[a - 1]                                # end of previous rest
        # E4 = end of the following rest (next segment if it is a rest)
        if k + 1 < len(segs) and segs[k + 1][0] == "rest":
            E4 = V[segs[k + 1][2] - 1]
        else:
            E4 = E3
        dEs, dEt = E4 - E1, E3 - E2
        if abs(dEt) > 1e-6 and tau > 0:
            r2 = np.nan
            if b - a >= 5:                               # is E linear in √t during the pulse?
                rt = np.sqrt(t[a + 1:b] - t[a])
                r2 = float(np.corrcoef(rt, V[a + 1:b])[0, 1] ** 2)
            Ds.append(D_weppner_huggins(tau, dEs, dEt, P))
            steps.append(dict(tau=tau, E1=E1, E2=E2, E3=E3, E4=E4,
                              dEs=dEs, dEt=dEt, soc=cap / total_cap, r2_sqrt=r2))
    soc = np.array([s["soc"] for s in steps])
    return soc, np.array(Ds), steps


def D_pitt_longtime(t, I, L):
    """PITT: D from the long-time slope of ln|I| vs t.  ln I = c − (π²D/4L²) t.

    Fits the exponential region that is above the noise floor (from where the
    current has decayed to ~e⁻¹ of its peak down to a few % of it). L in cm.
    Returns (D, slope, t_fit, lnI_fit) for plotting.
    """
    t, I = np.asarray(t, float), np.abs(np.asarray(I, float))
    Imax = I.max()
    m = (I > 0.03 * Imax) & (I < 0.6 * Imax)         # clean exponential, above noise
    if m.sum() < 5:
        m = I > 0.03 * Imax
    slope, c = np.polyfit(t[m], np.log(I[m]), 1)     # 1/s, -
    D = -slope * 4.0 * L**2 / PI**2                  # cm^2/s
    return D, slope, t[m], slope * t[m] + c


def analyse_pitt(t, I, V, L, dE_min=1e-3):
    """Full PITT pipeline: one D and one ΔQ per potential step.

    Splits the run into potential steps (V held constant, current decays), fits the
    long-time tail of each for D, and integrates the current for the incremental
    capacity ΔQ (→ dQ/dE and the OCV curve). Returns (E_step, D, dQ, steps).

    A new step starts wherever the potential (5-point running median, so that a
    single noisy sample is not mistaken for a step) jumps by more than dE_min (V).
    The default, 1 mV, sits above the noise of a held potential and below a
    normal PITT step (5–20 mV); lower it for smaller steps.
    """
    t, I, V = map(lambda x: np.asarray(x, float), (t, I, V))
    Vs = np.median(np.lib.stride_tricks.sliding_window_view(np.pad(V, 2, mode="edge"), 5), axis=1)
    edges = np.flatnonzero(np.abs(np.diff(Vs)) > dE_min) + 1
    bounds = np.concatenate(([0], edges, [len(V)]))
    E, D, dQ, steps = [], [], [], []
    for a, b in zip(bounds[:-1], bounds[1:]):
        if b - a < 8:
            continue
        ts, Is = t[a:b] - t[a], I[a:b]
        Dk, slope, tf, lnf = D_pitt_longtime(ts, Is, L)
        q = _trapz(np.abs(Is), ts) / 3600.0          # A·h
        Ek = float(np.median(V[a:b]))                # held potential of this step
        E.append(Ek); D.append(Dk); dQ.append(q)
        steps.append(dict(E=Ek, D=Dk, dQ=q, t=ts, I=Is, t_fit=tf, lnI_fit=lnf))
    return np.array(E), np.array(D), np.array(dQ), steps


def _synthetic_pitt(L, D_of_E, E1=3.3, E2=4.2, dE=0.02, dt=0.5):
    """Fabricate a PITT run: a staircase of small steps, each a decaying transient.

    Each hold lasts ~8 time-constants so the exponential is well captured.
    """
    t_all, I_all, V_all, clock = [], [], [], 0.0
    rng = np.random.default_rng(1)
    for E in np.arange(E1, E2 + dE / 2, dE):
        D = D_of_E(E)
        tau_c = 4 * L**2 / (PI**2 * D)               # time constant of the decay
        dQ = 3e-4 * (1 + 3 * np.exp(-0.5 * ((E - 3.75) / 0.06) ** 2))  # redox peak in capacity
        I0 = dQ / tau_c
        T = 8 * tau_c
        n = int(T / dt); tt = np.arange(n) * dt
        Istep = I0 * np.exp(-tt / tau_c) + rng.normal(0, I0 * 1e-3, n)
        for i in range(n):
            t_all.append(clock + tt[i]); I_all.append(Istep[i]); V_all.append(E)
        clock += T
    return np.array(t_all), np.array(I_all), np.array(V_all)


def _sci(x, digits=1):
    """Format a number for a plot label: 2.2e-11 becomes 2.2×10⁻¹¹ (matplotlib mathtext)."""
    m, e = f"{x:.{digits}e}".split("e")
    return rf"${m}\times10^{{{int(e)}}}$"


def plot_pitt(steps, E, D, save="pitt_example.png"):
    import matplotlib.pyplot as plt
    try:
        import labpalette as lp; lp.apply(); teal, amber = lp.C["teal"], lp.C["amber"]
    except Exception:
        teal, amber = "#0F6E6B", "#E29A2D"
    s = steps[len(steps) // 2]                       # a representative step
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    ax[0].plot(s["t"], np.log(np.abs(s["I"])), color=teal, lw=1, label="measured current")
    ax[0].plot(s["t_fit"], s["lnI_fit"], color=amber, lw=1.6, label="long-time fit")
    ax[0].set_xlabel("time (s)"); ax[0].set_ylabel("ln(|I| / A)")
    ax[0].set_title(f"PITT step at {s['E']:.2f} V: D = {_sci(s['D'])} cm² s⁻¹")
    ax[0].legend(fontsize=7, frameon=False)
    ax[1].semilogy(E, D, "o-", color=amber, ms=5, lw=1.1)
    ax[1].set_xlabel("potential (V)"); ax[1].set_ylabel("D (cm² s⁻¹)")
    ax[1].set_title("Apparent D against potential")
    fig.tight_layout(); fig.savefig(save, dpi=150)
    return save


# ─────────────────────────── synthetic demo ───────────────────────────
def _film_rise(theta, nterms=200):
    """Surface-concentration rise of a planar film (blocking back) under a constant flux.

    u(θ) = θ + 1/3 − (2/π²) Σ exp(−n²π²θ)/n²,  θ = D·t/L².  While θ ≪ 1, u ≈ 2·√(θ/π):
    the √t law behind the Weppner–Huggins equation.
    """
    theta = np.asarray(theta, float)
    n = np.arange(1, nterms + 1)[:, None]
    th = np.clip(theta, 0, None)
    u = th + 1 / 3 - (2 / PI**2) * np.sum(np.exp(-(n * PI) ** 2 * th) / n**2, axis=0)
    return np.where(theta > 0, u, 0.0)


def _demo_D(soc):
    """D put into the demo: 6.5e-12 cm²/s with a dip around 50 % SOC."""
    return 6.5e-12 * (1 - 0.6 * np.exp(-0.5 * ((soc - 0.5) / 0.12) ** 2))


def _synthetic_gitt(P, D_of_soc=_demo_D, n_steps=16, tau=600.0, rest=4 * 3600.0,
                    I0=1e-4, dt=5.0, dE_step=8e-3):
    """Fabricate a GITT run from a planar-diffusion model, so the script runs out of the box.

    Each step is the constant-flux response of a film of thickness L = m_B·V_M/(M_B·S):
    an I·R jump, a rise along √t during the pulse, then relaxation to the new equilibrium
    potential, which is dE_step higher. D follows D_of_soc, so the D that analyse_gitt
    returns can be compared with the D that was put in. Returns (t, I, V, soc, D_in).
    """
    L = (P.m_B * P.V_M) / (P.M_B * P.S)              # characteristic length (cm)
    R_ir = 15.0                                      # ohmic drop (V/A)
    rng = np.random.default_rng(0)
    tp = np.arange(int(tau / dt)) * dt               # pulse samples, 0 … τ − dt
    tr = tau + np.arange(int(rest / dt)) * dt        # rest samples, τ … τ + rest − dt
    ocv = 3.40
    t0 = np.arange(int(600.0 / dt)) * dt             # the run starts with a 10 min rest
    t_all, I_all, V_all, soc, D_in = [t0], [np.zeros(t0.size)], [np.full(t0.size, ocv)], [], []
    clock = 600.0
    for k in range(n_steps):
        D = float(D_of_soc((k + 0.5) / n_steps))
        gain = dE_step / (D * tau / L**2)            # V per unit of u, so the step ends dE_step higher
        Vp = ocv + I0 * R_ir + gain * _film_rise(D * tp / L**2)
        Vr = ocv + gain * (_film_rise(D * tr / L**2) - _film_rise(D * (tr - tau) / L**2))
        t_all += [clock + tp, clock + tr]
        I_all += [np.full(tp.size, I0), np.zeros(tr.size)]
        V_all += [Vp, Vr]
        clock += tau + rest
        ocv += dE_step
        soc.append((k + 1) / n_steps); D_in.append(D)
    t, I, V = (np.concatenate(x) for x in (t_all, I_all, V_all))
    V = V + rng.normal(0, 5e-5, V.size)              # 50 µV of noise
    return t, I, V, np.array(soc), np.array(D_in)


def plot_gitt(t, I, V, soc, D, save="gitt_example.png", soc_in=None, D_in=None):
    import matplotlib.pyplot as plt
    try:
        import labpalette as lp; lp.apply(); teal, amber = lp.C["teal"], lp.C["amber"]
    except Exception:
        teal, amber = "#0F6E6B", "#E29A2D"
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    ax[0].plot(t / 3600.0, V, color=teal, lw=1.2)
    ax[0].set_xlabel("time (h)"); ax[0].set_ylabel("voltage (V)")
    ax[0].set_title("GITT: pulses and rests")
    if D_in is not None:                             # demo only: the D that went into the model
        ax[1].semilogy(np.asarray(soc_in) * 100, D_in, "--", color="#66727C", lw=1.0, label="D put into the model")
    ax[1].semilogy(soc * 100, D, "o-", color=amber, ms=5, lw=1.2, label="D from the analysis")
    if D_in is not None:
        ax[1].legend(fontsize=7, frameon=False)
    ax[1].set_xlabel("state of charge (%)"); ax[1].set_ylabel("D (cm² s⁻¹)")
    ax[1].set_title("Apparent diffusion coefficient")
    fig.tight_layout(); fig.savefig(save, dpi=150)
    return save


def main():
    # NOTE: demo values — replace PARAMS with your real electrode numbers.
    P = PARAMS(m_B=1.5e-3, M_B=96.0, V_M=20.0, S=1.13)
    t, I, V, soc_in, D_in = _synthetic_gitt(P)
    soc, D, steps = analyse_gitt(t, I, V, P)
    s0 = steps[0]
    print("Worked step (first step):")
    print(f"  tau={s0['tau']:.0f}s  E1={s0['E1']:.4f}  E2={s0['E2']:.4f}  "
          f"E3={s0['E3']:.4f}  E4={s0['E4']:.4f} V")
    print(f"  ΔE_s={s0['dEs']*1e3:.2f} mV   ΔE_τ={s0['dEt']*1e3:.2f} mV")
    print(f"  ->  D = {D[0]:.2e} cm^2/s   (put into the demo: {D_in[0]:.2e})")
    print(f"  E against √t during the pulse: R² = {s0['r2_sqrt']:.4f}")
    print(f"\nD across {len(D)} steps: {D.min():.1e} … {D.max():.1e} cm^2/s"
          f"   (largest deviation from the D put in: {100 * np.max(np.abs(D / D_in - 1)):.1f} %)")
    print("wrote", plot_gitt(t, I, V, soc, D, soc_in=soc_in, D_in=D_in))

    # PITT pipeline demo (a staircase of potential steps with a dip near 3.75 V)
    L = 5e-5
    tP, iP, vP = _synthetic_pitt(L, D_of_E=lambda E: 1e-10 * (1 - 0.8 * np.exp(-0.5 * ((E - 3.75) / 0.05) ** 2)))
    Ep, Dp, dQp, stepsP = analyse_pitt(tP, iP, vP, L)
    print(f"PITT: {len(Dp)} steps, D {Dp.min():.1e} … {Dp.max():.1e} cm^2/s (dip near 3.75 V)")
    print("wrote", plot_pitt(stepsP, Ep, Dp))


if __name__ == "__main__":
    main()
