"""es21_fig.py <results dir> : figures for the Esteras-Saz 2021 validation (reads es21_studies.json).
  es21_ethanol.png         wine/strip ethanol: fitted (Vf/Vs 2) and blind (Vf/Vs 5, 1)
  es21_alcohol_losses.png  alcohol losses at -1 / -3 % v/v: measured vs model structures"""
import sys, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import es21 as E

OUT = (sys.argv[1] if len(sys.argv) > 1 else ".").rstrip("/")
S = json.load(open(OUT + "/es21_studies.json"))
CB = {"kind": "bypass", **S["calibrations"]["C3 maldistribution + membrane"]["params"]}
OI = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#000000"]
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 8, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 400,
                     "savefig.bbox": "tight", "axes.titlelocation": "left"})

fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 2.9))
for i, Qf in enumerate((21, 40, 65, 74)):
    d = E.design(Qf, 187.5); eta, mm, beta = E.calib(CB, d)
    tt, W, _, _ = E.batch(d, E.FIG4[Qf][-1][0] + 3, eta, mm, beta=beta, dt=10.0)
    x, y = zip(*E.FIG4[Qf]); a1.plot(x, y, "o", ms=3.5, color=OI[i]); a1.plot(tt, W, "-", lw=1.2, color=OI[i])
    a1.text(tt[-1] + 2, W[-1], "%d" % Qf, color=OI[i], fontsize=8, va="center")
a1.text(104, 12.3, "Qf (mL/min)", fontsize=7, color="0.3", ha="center")
a1.axhline(11.5, color="0.6", lw=0.7, ls=":"); a1.text(1, 11.35, "−3 % v/v", fontsize=7, color="0.4", va="top")
a1.set_xlabel("Time (min)"); a1.set_ylabel("Wine ethanol (% v/v)"); a1.set_title("Fitted: four wine flows, Vf/Vs = 2")
a1.set_xlim(-2, 112); a1.margins(y=0.04)
for i, (r, lab) in enumerate(((5, "Vf/Vs 5"), (2, "Vf/Vs 2"), (1, "Vf/Vs 1"))):
    Vs, rows = E.FIG3[r]; d = E.design(65, Vs); eta, mm, beta = E.calib(CB, d)
    tt, W, Sx, _ = E.batch(d, 47, eta, mm, beta=beta, dt=10.0)
    t_, f_, s_ = zip(*rows); col = OI[[5, 0, 2][i]]
    a2.plot(t_, f_, "o", ms=3.5, color=col); a2.plot(t_, s_, "s", ms=3.5, mfc="white", color=col)
    a2.plot(tt, W, "-", lw=1.2, color=col); a2.plot(tt, Sx, "--", lw=1.2, color=col)
    a2.text(48.5, Sx[-1], lab, color=col, fontsize=8, va="center")
a2.text(25, 1.1, "wine: filled, solid", fontsize=7, color="0.3"); a2.text(25, 0.2, "strip: open, dashed", fontsize=7, color="0.3")
a2.set_xlabel("Time (min)"); a2.set_ylabel("Ethanol (% v/v)"); a2.set_title("Blind for Vf/Vs 5 and 1, Qf 65 mL/min")
a2.set_xlim(-2, 58); a2.margins(y=0.04)
for ax, l in ((a1, "a"), (a2, "b")):
    ax.text(-0.18, 1.02, l, transform=ax.transAxes, fontweight="bold", fontsize=10)
fig.tight_layout(); fig.savefig(OUT + "/es21_ethanol.png"); plt.close(fig)

series = [("Experiment", None, "#000000", "o", True),
          ("Film-limited (DoE type)", "C2 film-limited refit", "#999999", "v", True),
          ("Membrane-controlled", "C3 maldistribution + membrane", OI[0], "s", True),
          ("Membrane + 4× aliphatic volatility", "C4 C3 + aliphatic volatility (joint)", OI[1], "D", True),
          ("Authors' model", "paper", OI[3], "o", False)]
AL = E.ALCOHOLS
labels = ["isoamyl\nalcohol", "isobutanol", "1-hexanol", "2-phenyl-\nethanol", "benzyl\nalcohol"]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True)
xs = np.arange(5); offs = np.linspace(-0.28, 0.28, len(series))
for j, ax in enumerate(axs):
    for k, (lab, key, col, mk, filled) in enumerate(series):
        if key is None: y = [E.FIG5[c]["exp"][j] for c in AL]
        elif key == "paper": y = [E.FIG5[c]["mod"][j] for c in AL]
        else: y = [S["calibrations"][key]["losses"][c][j] for c in AL]
        ax.plot(xs + offs[k], y, mk, ms=5 if key is None else 4, color=col, mfc=col if filled else "white", ls="none",
                label=lab, zorder=3 if key is None else 2)
    ax.set_xticks(xs); ax.set_xticklabels(labels); ax.axvline(2.5, color="0.85", lw=0.7)
    if j == 1:
        ax.axhline(100 / 3, color="0.5", lw=0.7, ls=":"); ax.text(4.45, 34.5, "bound 33 %", fontsize=7, color="0.4", ha="right")
    ax.set_title("At −1 % v/v ethanol" if j == 0 else "At −3 % v/v ethanol")
    ax.set_xlim(-0.5, 4.5); ax.set_ylim(-1.5, 44)
axs[0].set_ylabel("Lost from the wine (%)")
axs[0].text(1, 41, "aliphatic", fontsize=7, color="0.4", ha="center"); axs[0].text(3.5, 41, "aromatic", fontsize=7, color="0.4", ha="center")
fig.legend(*axs[0].get_legend_handles_labels(), loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.13), fontsize=8,
           handletextpad=0.3, columnspacing=1.0)
for ax, l, dx in ((axs[0], "a", -0.18), (axs[1], "b", -0.06)):
    ax.text(dx, 1.02, l, transform=ax.transAxes, fontweight="bold", fontsize=10)
fig.tight_layout(); fig.savefig(OUT + "/es21_alcohol_losses.png"); plt.close(fig)
print("wrote", OUT + "/es21_ethanol.png", OUT + "/es21_alcohol_losses.png")
