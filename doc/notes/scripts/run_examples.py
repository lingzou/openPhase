"""
Run the example cases of doc/notes/03_example_cases.md and make its figures.

The cases are the test inputs under tests/, with command-line overrides (mesh, time step, end time, ...).
Simulation results go to a scratch directory; figures go to doc/notes/figures/.

Usage (from any directory, with the 'moose' conda environment active):
  python run_examples.py                # run all cases, then plot
  python run_examples.py --plot-only    # plot from existing results
  python run_examples.py --out /path    # results directory (default: /tmp/openphase_examples)
"""

import argparse
import os
import subprocess
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.io import netcdf_file

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
TESTS = os.path.join(ROOT, "tests")
EXE = os.path.join(ROOT, "open_phase-opt")
FIGS = os.path.normpath(os.path.join(HERE, "..", "figures"))

G = 9.81

# ---------------------------------------------------------------------------------------------------------------------
# Case definitions: name -> (input file relative to tests/, list of command-line overrides)
# ---------------------------------------------------------------------------------------------------------------------
LONG = "Executioner/num_steps=10000000"  # let end_time control the run length
WF_SS_NS = (25, 50, 100, 200)  # meshes of the steady-state water faucet study
WF_BLOWUP_NS = (100, 200, 400, 800)  # meshes of the water faucet refinement study
FINAL = "Outputs/execute_on=initial final"  # write only the initial and the final solutions
# Every run reports its nonlinear convergence reason. PETSc's step-size test (-snes_stol, default 1e-8) normally stops
# Newton after the residual has dropped by orders of magnitude, but it can also report convergence after 0 iterations
# with the residual still large, which freezes the solution. run_all() warns if that happens.
PETSC_ARGS = ["-snes_converged_reason"]
FROZEN = "CONVERGED_SNORM_RELATIVE iterations 0"
# turns the step-size test off; used where frozen solves were seen (water faucet on fine meshes)
NO_STOL = ["-snes_stol", "0"]



def cases():
    c = {}
    # scalar advection: mesh convergence (constant CFL = 0.04) and the square wave
    for n in (40, 80, 160, 320):
        c[f"adv_sine_n{n}"] = ("numerics/advection-sine.i",
                               [f"System/hc/n_elems={n}", f"Executioner/dt={0.04 / n}", "Executioner/end_time=0.5", LONG])
    for scheme, tag in (("implicit-euler", "bdf1"), ("bdf2", "bdf2")):
        c[f"adv_square_{tag}"] = ("numerics/advection-square.i", [f"Executioner/scheme={scheme}"])

    # two-phase void advection (4E1P)
    for order in (1, 2):
        for n in (25, 50, 100, 200, 400):
            c[f"sine4_o{order}_n{n}"] = ("4E1P/sine_wave_4e1p.i",
                                         [f"System/sine_wave/order={order}", f"System/sine_wave/n_elems={n}",
                                          f"Executioner/dt={0.1 / n}", "Executioner/end_time=1.0", LONG,
                                          FINAL])
        c[f"square4_o{order}"] = ("4E1P/square_wave_4e1p.i",
                                  [f"System/square_wave/order={order}", "System/square_wave/n_elems=200",
                                   "Executioner/dt=5e-4", "Executioner/end_time=0.3", LONG])

    # water faucet: transient (t = 0.5 s) and steady state (t = 6 s)
    for order in (1, 2):
        c[f"wf4_o{order}_n100"] = ("4E1P/water_faucet_4e1p.i", [f"System/water_faucet/order={order}"])
    c["wf6_o2_n100"] = ("6E1P/6E1P_isothermal/water_faucet_6e1p.i", [])
    # water faucet: mesh refinement up to t = 0.65 s, before the void front reaches the outlet, and one run continued
    # until the solver fails (expected), to show the growth of the void fraction profile (ill-posed model)
    for order in (1, 2):
        for n in WF_BLOWUP_NS:
            c[f"wfref4_o{order}_n{n}"] = ("4E1P/water_faucet_4e1p.i",
                                          [f"System/water_faucet/order={order}", f"System/water_faucet/n_elems={n}",
                                           "Executioner/dt=0.0025", "Executioner/dtmin=1e-5",
                                           "Executioner/end_time=0.65", LONG, "Outputs/time_step_interval=4"] + NO_STOL)
    c["wfblowup4_o2_n400"] = ("4E1P/water_faucet_4e1p.i",
                              ["System/water_faucet/n_elems=400", "Executioner/dt=0.0025", "Executioner/dtmin=1e-5",
                               "Executioner/end_time=3", LONG, "Outputs/time_step_interval=1"] + NO_STOL, True)
    # steady state; with order = 2 and 400 cells the solution blows up instead (see above)
    for order in (1, 2):
        for n in WF_SS_NS:
            c[f"wfss4_o{order}_n{n}"] = ("4E1P/water_faucet_4e1p.i",
                                         [f"System/water_faucet/order={order}", f"System/water_faucet/n_elems={n}",
                                          "Executioner/end_time=6.0", "Executioner/dt=0.01", LONG,
                                          FINAL])

    # oscillating manometer
    for order in (1, 2):
        c[f"mano4_o{order}"] = ("4E1P/manometer_4e1p.i",
                                [f"System/manometer/order={order}", "System/manometer/n_elems=100",
                                 "Executioner/dt=0.01", "Executioner/end_time=15", LONG, "Outputs/time_step_interval=5"])
    c["mano6_o2"] = ("6E1P/6E1P_isothermal/manometer_6e1p.i",
                     ["System/manometer/n_elems=100", "Executioner/dt=0.01", "Executioner/end_time=15", LONG,
                      "Outputs/time_step_interval=5"])

    # sedimentation
    c["sed4"] = ("4E1P/sedimentation_4e1p.i", [])
    c["sed6"] = ("6E1P/6E1P_isothermal/sedimentation_6e1p.i", [])

    # single-phase flow with the other phase dragged along, both momentum forms
    for phase in ("liquid", "gas"):
        c[f"sp_{phase}_motion"] = (f"4E1P/single_phase_{phase}_4e1p.i", [])
        c[f"sp_{phase}_full"] = (f"4E1P/single_phase_{phase}_4e1p_mode2.i", [])

    # drift-flux model
    c["dfm_up"] = ("DFM/dfm_upflow.i", ["Outputs/time_step_interval=1"])
    c["dfm_down"] = ("DFM/dfm_downflow.i", ["Executioner/num_steps=200", "Outputs/time_step_interval=10"])
    return c


def run_all(out):
    os.makedirs(out, exist_ok=True)
    for name, (inp, overrides, *rest) in cases().items():
        expect_fail = bool(rest and rest[0])
        path = os.path.join(TESTS, inp)
        log_path = os.path.join(out, name + ".log")
        cmd = [EXE, "-i", os.path.basename(path), f"Outputs/file_base={os.path.join(out, name)}",
               "Outputs/perf_graph=false"] + overrides + PETSC_ARGS
        with open(log_path, "w") as log:
            ret = subprocess.run(cmd, cwd=os.path.dirname(path), stdout=log, stderr=subprocess.STDOUT)
        with open(log_path) as log:
            text = log.read()
        n_fail = text.count("Solve Did NOT Converge")
        n_frozen = text.count(FROZEN)
        status = "ok  " if ret.returncode == 0 else ("fail (expected)" if expect_fail else "FAIL")
        print(f"{status} {name}" + (f"  [{n_fail} time step cuts]" if n_fail else "")
              + (f"  [WARNING: {n_frozen} solves stopped by -snes_stol without any Newton iteration]" if n_frozen else ""))
        if ret.returncode != 0 and not expect_fail:
            sys.exit(f"case {name} failed, see {log_path}")


# ---------------------------------------------------------------------------------------------------------------------
# Exodus reader (netCDF classic files written by libMesh)
# ---------------------------------------------------------------------------------------------------------------------
class Exodus:
    def __init__(self, path):
        f = netcdf_file(path, "r", mmap=False)
        v = f.variables
        names = lambda key: [b"".join(n).decode().strip("\x00 ") for n in v[key].data] if key in v else []
        self.t = v["time_whole"].data.copy()
        self.xn = v["coordx"].data.copy()
        conn = v["connect1"].data - 1
        self.xe = 0.5 * (self.xn[conn[:, 0]] + self.xn[conn[:, 1]])
        self.elem = {n: v[f"vals_elem_var{i + 1}eb1"].data.copy() for i, n in enumerate(names("name_elem_var"))}
        self.nod = {n: v[f"vals_nod_var{i + 1}"].data.copy() for i, n in enumerate(names("name_nod_var"))}
        f.close()

    def __getitem__(self, name):
        return self.elem[name] if name in self.elem else self.nod[name]


def load(out, name):
    return Exodus(os.path.join(out, name + ".e"))


def l1(err, dx):
    return np.sum(np.abs(err)) * dx


def order_label(ns, errs):
    p = np.polyfit(np.log(ns[-3:]), np.log(errs[-3:]), 1)[0]
    return -p


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, name), dpi=130, facecolor="white")
    plt.close(fig)
    print("figure:", name)


# ---------------------------------------------------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------------------------------------------------
SCHEMES = [("phi_UP", "1st-order upwind", "tab:blue", "s"), ("phi_TVD", "TVD (van Albada)", "tab:red", "o"),
           ("phi_WENO", "WENO3", "tab:green", "^"), ("phi_WENO5", "WENO5", "tab:purple", "D")]


def fig_advection(out, summary):
    fig, axes = plt.subplots(1, 3, figsize=(14, 4))
    # mesh convergence, sine wave
    ns = np.array([40, 80, 160, 320])
    ax = axes[0]
    for var, label, color, marker in SCHEMES:
        errs = []
        for n in ns:
            e = load(out, f"adv_sine_n{n}")
            errs.append(l1(e[var][-1] - e["phi_ana"][-1], 1.0 / n))
        errs = np.array(errs)
        p = order_label(ns, errs)
        summary[f"adv_sine_{var}"] = (errs, p)
        ax.loglog(ns, errs, marker=marker, color=color, label=f"{label} (slope {p:.2f})")
    ax.set_xlabel("number of cells")
    ax.set_ylabel(r"$L_1$ error at $t = 0.5$")
    ax.set_title("(a) sine wave, mesh convergence")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")
    # square wave, BDF1 and BDF2
    for ax, tag, title in ((axes[1], "bdf1", "(b) square wave, BDF1"), (axes[2], "bdf2", "(c) square wave, BDF2")):
        e = load(out, f"adv_square_{tag}")
        ax.plot(e.xe, e["phi_ana"][-1], "k-", lw=1.5, label="exact")
        for var, label, color, marker in SCHEMES:
            ax.plot(e.xe, e[var][-1], color=color, lw=1.2, label=label)
        ax.set_xlabel("x")
        ax.set_ylabel(r"$\phi$")
        ax.set_title(f"{title}, t = {e.t[-1]:.1f}")
        ax.set_ylim(-0.25, 1.25)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, loc="upper right")
    save(fig, "ex_advection.png")


def fig_void_advection(out, summary):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    ns = np.array([25, 50, 100, 200, 400])
    ax = axes[0]
    for order, color, marker in ((1, "tab:blue", "s"), (2, "tab:red", "o")):
        errs = []
        for n in ns:
            e = load(out, f"sine4_o{order}_n{n}")
            exact = 0.5 + 0.2 * np.sin(2 * np.pi * (e.xe - e.t[-1]))
            errs.append(l1(e["alpha"][-1] - exact, 1.0 / n))
        errs = np.array(errs)
        p = order_label(ns, errs)
        summary[f"sine4_o{order}"] = (errs, p)
        ax.loglog(ns, errs, marker=marker, color=color, label=f"order = {order} (slope {p:.2f})")
    ax.set_xlabel("number of cells")
    ax.set_ylabel(r"$L_1$ error of $\alpha$ at $t = 1$")
    ax.set_title("(a) sine wave, 4E1P, BDF2, CFL = 0.1")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=9)

    ax = axes[1]
    e1, e2 = load(out, "square4_o1"), load(out, "square4_o2")
    t = e2.t[-1]
    x0, x1 = (0.2 + t) % 1.0, (0.4 + t) % 1.0
    exact = np.where((e2.xe > x0) & (e2.xe < x1), 0.0, 1.0)
    ax.plot(e2.xe, exact, "k-", lw=1.5, label="exact")
    ax.plot(e1.xe, e1["alpha"][-1], "-", color="tab:blue", label="order = 1")
    ax.plot(e2.xe, e2["alpha"][-1], "-", color="tab:red", label="order = 2")
    ax.set_xlabel("x [m]")
    ax.set_ylabel(r"$\alpha$")
    ax.set_title(f"(b) square wave, t = {t:.1f} s, 200 cells")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9, loc="center right")
    summary["square4_alpha_range"] = (e2["alpha"][-1].min(), e2["alpha"][-1].max(),
                                      e1["alpha"][-1].min(), e1["alpha"][-1].max())
    save(fig, "ex_void_advection.png")


def wf_ransom(x, t, u0=10.0, a0=0.2):
    xd = u0 * t + 0.5 * G * t * t
    return np.where(x <= xd, 1.0 - (1.0 - a0) * u0 / np.sqrt(u0 ** 2 + 2 * G * x), a0)


def wf_steady_new(x, u0=10.0, a0=0.2, rho_l=1000.0, rho_g=0.5):
    g_eff = G * (1.0 - rho_g / rho_l)
    return 1.0 - (1.0 - a0) * u0 / np.sqrt(u0 ** 2 + 2 * g_eff * x)


def fig_water_faucet(out, summary):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    ax = axes[0]
    xf = np.linspace(0, 12, 2001)
    ax.plot(xf, wf_ransom(xf, 0.5), "k-", lw=1.5, label="Ransom (exact)")
    for name, label, style in (("wf4_o1_n100", "4E1P, order 1, 100 cells", "b--"),
                               ("wf4_o2_n100", "4E1P, order 2, 100 cells", "r-"),
                               ("wf6_o2_n100", "6E1P, order 2, 100 cells", "g:")):
        e = load(out, name)
        ax.plot(e.xe, e["alpha"][-1], style, lw=1.3, label=label)
    ax.set_xlabel("x [m] (downward from the inlet)")
    ax.set_ylabel(r"$\alpha$")
    ax.set_title("(a) void fraction at t = 0.5 s, BDF2")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")

    ax = axes[1]
    ns = np.array(WF_SS_NS)
    for order, color in ((1, "tab:blue"), (2, "tab:red")):
        err_r, err_n = [], []
        for n in ns:
            e = load(out, f"wfss4_o{order}_n{n}")
            a = e["alpha"][-1]
            err_r.append(l1(a - wf_ransom(e.xe, 1e3), 12.0 / n))
            err_n.append(l1(a - wf_steady_new(e.xe), 12.0 / n))
        err_r, err_n = np.array(err_r), np.array(err_n)
        summary[f"wfss_o{order}"] = (err_r, err_n, order_label(ns, err_n))
        ax.loglog(ns, err_n, "o-", color=color, label=f"order {order}, vs. new solution (slope {order_label(ns, err_n):.2f})")
        ax.loglog(ns, err_r, "s--", color=color, mfc="none", label=f"order {order}, vs. Ransom")
    ax.set_xlabel("number of cells")
    ax.set_ylabel(r"$L_1$ error of $\alpha$ at steady state")
    ax.set_title("(b) steady state (t = 6 s), 4E1P, BDF2")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)
    save(fig, "ex_water_faucet.png")


def fig_water_faucet_blowup(out, summary):
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.6))
    xf = np.linspace(0, 12, 3001)

    # (a) one run continued until the nonlinear solver fails
    e = load(out, "wfblowup4_o2_n400")
    ax = axes[0]
    times = [0.3, 0.5, 0.6, 0.7, 0.8, e.t[-1]]
    colors = plt.cm.plasma(np.linspace(0, 0.85, len(times)))
    for t, c in zip(times, colors):
        k = np.argmin(np.abs(e.t - t))
        last = " (last converged)" if k == len(e.t) - 1 else ""
        ax.plot(e.xe, e["alpha"][k], color=c, lw=1.3, label=f"t = {e.t[k]:.3f} s{last}")
        ax.plot(xf, wf_ransom(xf, e.t[k]), color=c, lw=0.8, ls="--")
    ax.set_xlim(0, 12)
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel("x [m]")
    ax.set_ylabel(r"$\alpha$")
    ax.set_title("(a) order 2, 400 cells, until the solver fails\n(solid: computed, dashed: Ransom)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")
    a = e["alpha"]
    k_min = np.argmin(a.min(axis=1))
    summary["wf_blowup_n400"] = dict(t_last=e.t[-1], min=(a.min(), e.t[k_min]), max=(a.max(), e.t[np.argmax(a.max(axis=1))]))

    # (b) profiles near the front at t = 0.65 s on refined meshes
    ax = axes[1]
    t = 0.65
    xd = 10 * t + 0.5 * G * t * t
    ax.plot(xf, wf_ransom(xf, t), "k-", lw=1.5, label="Ransom")
    mesh_colors = ("tab:blue", "tab:green", "tab:orange", "tab:red")
    for n, c in zip(WF_BLOWUP_NS, mesh_colors):
        r = load(out, f"wfref4_o2_n{n}")
        k = np.argmin(np.abs(r.t - t))
        ax.plot(r.xe, r["alpha"][k], color=c, lw=1.2, label=f"order 2, {n} cells")
    r = load(out, f"wfref4_o1_n{WF_BLOWUP_NS[-1]}")
    ax.plot(r.xe, r["alpha"][-1], "k:", lw=1.4, label=f"order 1, {WF_BLOWUP_NS[-1]} cells")
    ax.set_xlim(xd - 3.5, xd + 2.0)
    ax.set_xlabel("x [m]")
    ax.set_ylabel(r"$\alpha$")
    ax.set_title(f"(b) near the void front, t = {t} s")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")

    # (c) extremes of the void fraction versus time
    ax = axes[2]
    for n, c in zip(WF_BLOWUP_NS, mesh_colors):
        r = load(out, f"wfref4_o2_n{n}")
        ax.plot(r.t, r["alpha"].max(axis=1), color=c, lw=1.4, label=f"{n} cells")
        ax.plot(r.t, r["alpha"].min(axis=1), color=c, lw=1.4, ls="--")
        summary[f"wf_ref_o2_n{n}"] = (r["alpha"][-1].min(), r["alpha"][-1].max())
        r1 = load(out, f"wfref4_o1_n{n}")
        summary[f"wf_ref_o1_n{n}"] = (r1["alpha"][-1].min(), r1["alpha"][-1].max())
    ax.plot(e.t, a.max(axis=1), color="tab:orange", lw=0.8, alpha=0.6, label="400 cells, until failure")
    ax.plot(e.t, a.min(axis=1), color="tab:orange", lw=0.8, ls="--", alpha=0.6)
    tf = np.linspace(0, 0.9, 300)
    xdf = 10 * tf + 0.5 * G * tf ** 2
    ransom_max = np.where(xdf < 12, 1 - 8 / np.sqrt(100 + 2 * G * np.minimum(xdf, 12)), np.nan)
    ax.plot(tf, ransom_max, "k-", lw=1.2, label="Ransom")
    ax.axhline(0.2, color="k", lw=1.2, ls=":")
    t_out = (-10 + np.sqrt(100 + 2 * G * 12)) / G
    ax.axvline(t_out, color="gray", lw=0.8)
    ax.text(t_out - 0.005, 0.95, "front reaches\nthe outlet", fontsize=8, color="gray", ha="right", va="top")
    ax.set_xlim(0, 0.9)
    ax.set_ylim(-0.02, 1.0)
    ax.set_xlabel("t [s]")
    ax.set_ylabel(r"max (solid) and min (dashed) of $\alpha$")
    ax.set_title("(c) extremes of the void fraction, order 2")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")
    save(fig, "ex_water_faucet_blowup.png")


def fig_manometer(out, summary):
    L_l = 10.0
    w = np.sqrt(2 * G / L_l)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    tf = np.linspace(0, 15, 1501)
    axes[0].plot(tf, -np.cos(w * tf), "k-", lw=1.5, label="analytical")
    axes[1].plot(tf, 5 + np.sin(w * tf) / w, "k-", lw=1.5, label="analytical")
    for name, label, style in (("mano4_o1", "4E1P, order 1", "b--"), ("mano4_o2", "4E1P, order 2", "r-"),
                               ("mano6_o2", "6E1P, order 2", "g:")):
        e = load(out, name)
        mid = np.argmin(np.abs(e.xn - 10.0))
        axes[0].plot(e.t, e["vl"][:, mid], style, lw=1.3, label=label)
        dx = e.xe[1] - e.xe[0]
        left = e.xe < 10.0
        h = np.sum(1.0 - e["alpha"][:, left], axis=1) * dx
        axes[1].plot(e.t, h, style, lw=1.3, label=label)
        summary[name] = (np.max(np.abs(e["vl"][:, mid] - (-np.cos(w * e.t)))),)
    axes[0].set_ylabel(r"$u_l$ at the bottom [m/s]")
    axes[0].set_title("(a) liquid velocity at the bottom of the U-tube")
    axes[1].set_ylabel("liquid level in the left leg [m]")
    axes[1].set_title("(b) liquid level in the left leg")
    for ax in axes:
        ax.set_xlabel("t [s]")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, loc="lower right")
    save(fig, "ex_manometer.png")


def fig_sedimentation(out, summary):
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    e4, e6 = load(out, "sed4"), load(out, "sed6")
    ax = axes[0]
    times = [0.0, 1.0, 2.0, 4.0, 10.0]
    colors = plt.cm.viridis(np.linspace(0, 0.9, len(times)))
    for t, c in zip(times, colors):
        k = np.argmin(np.abs(e4.t - t))
        ax.plot(e4.xe, e4["alpha"][k], "-", color=c, label=f"4E1P, t = {e4.t[k]:.0f} s")
    k = -1
    ax.plot(e6.xe, e6["alpha"][k], "k:", lw=2, label=f"6E1P, t = {e6.t[k]:.0f} s")
    ax.set_xlabel("x [m] (gravity points to -x)")
    ax.set_ylabel(r"$\alpha$")
    ax.set_title("(a) void fraction")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="center left")

    ax = axes[1]
    p = e4["p"][-1]
    top = e4.xe > 1.0
    # hydrostatic reference, anchored at the top cell
    rho_l, rho_g = 1000.0, 0.5
    x = e4.xe
    p_top = p[-1]
    p_ref = np.where(x > 1.0, p_top + rho_g * G * (x[-1] - x), p_top + rho_g * G * (x[-1] - 1.0) + rho_l * G * (1.0 - x))
    ax.plot(x, p_ref, "k-", lw=1.5, label="hydrostatic, separated")
    ax.plot(x, p, "r--", lw=1.3, label="4E1P, t = 10 s")
    ax.plot(e6.xe, e6["p"][-1], "g:", lw=2, label="6E1P, t = 10 s")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("p [Pa]")
    ax.set_title("(b) pressure at the end")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    summary["sed4_final_alpha"] = (e4["alpha"][-1][~top].max(), e4["alpha"][-1][top].min())
    summary["sed4_p_err"] = (np.max(np.abs(p - p_ref)),)

    ax = axes[2]
    for t, c in zip(times[1:], colors[1:]):
        k = np.argmin(np.abs(e6.t - t))
        ax.plot(e6.xe, e6["T_g"][k], "-", color=c, label=f"t = {e6.t[k]:.0f} s")
    ax.set_xlabel("x [m]")
    ax.set_ylabel(r"$T_g$ [K]  ($T_l$ is the same)")
    ax.set_title("(c) 6E1P temperature")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")
    summary["sed6_T"] = (e6["T_g"][-1].min(), e6["T_g"][-1].max(), e6["p"][-1][-1] - e4["p"][-1][-1])
    save(fig, "ex_sedimentation.png")


def fig_single_phase(out, summary):
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8))
    for ax, phase, other, title in ((axes[0], "liquid", "vg", r"(a) $\alpha = 0$: gas dragged by liquid ($u_l = 1$)"),
                                    (axes[1], "gas", "vl", r"(b) $\alpha = 1$: liquid dragged by gas ($u_g = 1$)")):
        for form, style in (("motion", "r-o"), ("full", "b--s")):
            e = load(out, f"sp_{phase}_{form}")
            ax.plot(e.t, e[other][:, 0], style, ms=3, label=f"'{form}' form")
            summary[f"sp_{phase}_{form}"] = (e[other][1, 0], e[other][-1, 0])
        ax.set_xlabel("t [s]")
        ax.set_ylabel(("$u_g$" if other == "vg" else "$u_l$") + " of the absent phase [m/s]")
        ax.set_title(title, fontsize=10)
        ax.set_ylim(-0.05, 1.1)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    save(fig, "ex_single_phase.png")


def fig_dfm(out, summary):
    fig, axes = plt.subplots(1, 3, figsize=(14, 4))
    for name, label, color in (("dfm_up", "upflow", "tab:red"), ("dfm_down", "downflow", "tab:blue")):
        e = load(out, name)
        xe, xn = e.xe, e.xn
        axes[0].plot(xe, e["alpha"][-1], "-o", ms=3, color=color, label=label)
        axes[1].plot(xe, e["p"][-1] - 1e5, "-o", ms=3, color=color, label=label)
        axes[2].plot(xn, e["v_g"][-1], "-", color=color, label=f"{label}, $v_g$")
        axes[2].plot(xn, e["v_l"][-1], "--", color=color, label=f"{label}, $v_l$")

        # consistency checks at the interior nodes: drift-flux relation and phasic mass fluxes
        a = 0.5 * (e["alpha"][-1][:-1] + e["alpha"][-1][1:])
        rl = 0.5 * (e["rho_l"][-1][:-1] + e["rho_l"][-1][1:])
        rg = 0.5 * (e["rho_g"][-1][:-1] + e["rho_g"][-1][1:])
        vl, vg = e["v_l"][-1][1:-1], e["v_g"][-1][1:-1]
        jl, jg = (1 - a) * vl, a * vg
        C0, vgj = e["C0_edge"][-1][1:-1], e["v_gj_edge"][-1][1:-1]
        a_df = jg / (C0 * (jl + jg) + vgj)
        summary[name] = dict(alpha_rel_err=np.max(np.abs(a_df - a) / a),
                             G_l=(np.min(rl * jl), np.max(rl * jl)), G_g=(np.min(rg * jg), np.max(rg * jg)),
                             dp=e["p"][-1][0] - 1e5, steps=len(e.t) - 1, t=e.t[-1],
                             alpha=(e["alpha"][-1].min(), e["alpha"][-1].max()), C0=(C0.min(), C0.max()),
                             vgj=(vgj.min(), vgj.max()))
    axes[0].set_ylabel(r"$\alpha$")
    axes[0].set_title("(a) void fraction")
    axes[1].set_ylabel(r"$p - p_{outlet}$ [Pa]")
    axes[1].set_title("(b) pressure")
    axes[2].set_ylabel("velocity [m/s]")
    axes[2].set_title("(c) phasic velocities")
    for ax in axes:
        ax.set_xlabel("x [m] (inlet at x = 0)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    save(fig, "ex_dfm.png")


def plot_all(out):
    os.makedirs(FIGS, exist_ok=True)
    summary = {}
    for f in (fig_advection, fig_void_advection, fig_water_faucet, fig_water_faucet_blowup, fig_manometer, fig_sedimentation, fig_single_phase,
              fig_dfm):
        f(out, summary)
    print("\nsummary:")
    for k, v in summary.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", default="/tmp/openphase_examples", help="directory for simulation results")
    parser.add_argument("--plot-only", action="store_true", help="skip the simulations")
    args = parser.parse_args()
    if not args.plot_only:
        run_all(args.out)
    plot_all(args.out)
