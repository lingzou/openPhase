"""
Plot the TVD and high-resolution TVD regions, and several symmetric slope limiters,
on the phi-f diagram used in doc/notes/01_staggered_grid_fvm.md.

  f   = (U_i - U_{i-1}) / (U_{i+1} - U_{i-1})   location indicator
  phi = s / s_R                                 non-dimensional reconstructed slope

Usage:
  python plot_slope_limiters.py      # writes ../figures/slope_limiters_phi_f.png
"""

import os
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

f = np.linspace(0.0, 1.0, 1001)

limiters = {
    "minmod": np.minimum(2 * f, 2 * (1 - f)),
    "superbee": np.minimum(np.maximum(np.minimum(4 * f, 2 * (1 - f)), np.minimum(2 * f, 4 * (1 - f))), 2.0),
    "MC (Barth-Jespersen)": np.minimum.reduce([np.ones_like(f), 4 * f, 4 * (1 - f)]),
    "van Leer": 4 * f * (1 - f),
    "van Albada (used in openPhase)": 2 * f * (1 - f) / (f**2 + (1 - f) ** 2),
}
styles = {
    "minmod": dict(color="tab:blue", ls="--"),
    "superbee": dict(color="tab:red", ls="--"),
    "MC (Barth-Jespersen)": dict(color="tab:purple", ls="-."),
    "van Leer": dict(color="tab:green", ls=":"),
    "van Albada (used in openPhase)": dict(color="black", ls="-", lw=2.2),
}

fig, axes = plt.subplots(1, 2, figsize=(10, 4), facecolor="white")

# (a) TVD region and high-resolution TVD region
ax = axes[0]
tvd_upper = np.minimum(4 * f, 4 * (1 - f))
hr_lower = limiters["minmod"]
hr_upper = limiters["superbee"]
ax.fill_between(f, 0, tvd_upper, color="0.85", label="TVD region")
ax.fill_between(f, hr_lower, hr_upper, color="tab:orange", alpha=0.6, label="high-resolution TVD region")
ax.plot(f, 2 * f, color="tab:blue", lw=0.8)
ax.plot(f, 2 * (1 - f), color="tab:green", lw=0.8)
ax.plot(f, 4 * f, color="tab:red", lw=0.8)
ax.plot(f, 4 * (1 - f), color="orange", lw=0.8)
ax.text(0.20, 0.22, r"$2f$", color="tab:blue")
ax.text(0.70, 0.40, r"$2(1-f)$", color="tab:green")
ax.text(0.20, 1.00, r"$4f$", color="tab:red")
ax.text(0.80, 1.00, r"$4(1-f)$", color="orange")
ax.plot([0.5], [1.0], "ko", ms=4)
ax.annotate(r"$\phi(1/2)=1$", xy=(0.5, 1.0), xytext=(0.53, 0.55), arrowprops=dict(arrowstyle="->", lw=0.8))
ax.set_title("(a) TVD and high-resolution TVD regions")

# (b) example limiters
ax = axes[1]
ax.fill_between(f, hr_lower, hr_upper, color="tab:orange", alpha=0.25)
for name, phi in limiters.items():
    ax.plot(f, phi, label=name, **styles[name])
ax.set_title(r"(b) symmetric limiters, $\phi(f) = \phi(1-f)$")

for ax in axes:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 2.1)
    ax.set_xlabel(r"$f = \Delta_- / \Delta_t$")
    ax.set_ylabel(r"$\phi = s / s_R$")
    ax.set_xticks([0, 1 / 3, 0.5, 2 / 3, 1])
    ax.set_xticklabels(["0", "1/3", "1/2", "2/3", "1"])
    ax.grid(alpha=0.3)
    ax.legend(loc="upper right", fontsize=8, framealpha=0.95)

fig.tight_layout()
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures", "slope_limiters_phi_f.png")
os.makedirs(os.path.dirname(out), exist_ok=True)
fig.savefig(out, dpi=150, facecolor="white")
print("written:", os.path.normpath(out))
