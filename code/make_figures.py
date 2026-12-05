"""
Generate all figures of the paper into ../paper/figures/.

Run:  python make_figures.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")  # headless: no GUI backend needed
import matplotlib.pyplot as plt
import numpy as np

import majorization as mj

OUT = Path(__file__).resolve().parent.parent / "paper" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

# Categorical slots in fixed order (validated reference palette, light mode).
C1, C2, C3, C4 = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"

# Journal style: all text typeset by LaTeX (Computer Modern, as in the paper),
# closed axes boxes, and ticks pointing inwards on all four sides of every panel.
mpl.rcParams.update({
    "text.usetex": True,
    "text.latex.preamble": r"\usepackage{amsmath}\usepackage{amssymb}",
    "font.family": "serif",
    "font.serif": ["Computer Modern Roman"],
    "font.size": 9,
    "axes.labelsize": 9,
    "legend.fontsize": 7.5,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "text.color": INK,
    "axes.edgecolor": INK,
    "axes.labelcolor": INK,
    "axes.linewidth": 0.8,
    "axes.grid": False,
    "axes.spines.top": True,
    "axes.spines.right": True,
    "xtick.color": INK,
    "ytick.color": INK,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.major.size": 3.5,
    "ytick.major.size": 3.5,
    "xtick.minor.size": 2.0,
    "ytick.minor.size": 2.0,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "lines.linewidth": 1.5,
    "legend.frameon": False,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02,
})
COL = 3.4  # single-column width (inches)


def _latex_has_type1ec() -> bool:
    """Matplotlib's usetex needs type1ec.sty (cm-super); fall back to mathtext without it."""
    import shutil
    import subprocess
    exe = shutil.which("kpsewhich")
    if exe is None:
        return False
    out = subprocess.run([exe, "type1ec.sty"], capture_output=True, text=True)
    return bool(out.stdout.strip())


if not _latex_has_type1ec():
    # Same Computer Modern look without a LaTeX run (figures with text-mode LaTeX
    # such as accents should be regenerated on a machine with cm-super installed).
    mpl.rcParams.update({"text.usetex": False, "mathtext.fontset": "cm",
                         "font.serif": ["cmr10", "DejaVu Serif"],
                         "axes.formatter.use_mathtext": True})


def pair(theta: float):
    return mj.projective(mj.axis_in_xz_plane(0.0)), mj.projective(mj.axis_in_xz_plane(theta))


# ---------------------------------------------------------------------------
# Fig. 1 - the achievable set in the (x, y) = (<m.sigma>, <n.sigma>) plane
# ---------------------------------------------------------------------------
def fig_achievable_set():
    fig, ax = plt.subplots(figsize=(COL, COL))
    phi = np.linspace(0, 2 * np.pi, 600)
    for theta, col, ls in [(np.pi / 6, C1, "-"), (np.pi / 3, C2, "--"), (np.pi / 2, C3, "-.")]:
        x, y = np.cos(phi), np.cos(phi - theta)
        ax.fill(x, y, color=col, alpha=0.08, lw=0)
        ax.plot(x, y, color=col, ls=ls, label=rf"$\theta={np.degrees(theta):.0f}^\circ$")

    # Saturating states for theta = 60 deg
    theta = np.pi / 3
    t = np.cos(theta / 2)
    ax.plot([t, -t], [t, -t], "o", ms=5, color=C2, mec="white", mew=1.2, zorder=5,
            label=r"$\hat r=\pm(\hat m+\hat n)/|\hat m+\hat n|$")
    ax.plot([1, -1, np.cos(theta), -np.cos(theta)], [np.cos(theta), -np.cos(theta), 1, -1],
            "s", ms=4.5, color=C2, mec="white", mew=1.2, zorder=5,
            label=r"eigenstates of $M$, $N$")

    ax.set_xlabel(r"$x=\hat m\cdot\vec r$")
    ax.set_ylabel(r"$y=\hat n\cdot\vec r$")
    ax.set_xlim(-1.15, 1.15)
    ax.set_ylim(-1.15, 1.15)
    ax.set_aspect("equal")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2, handlelength=2.2,
              fontsize=7, columnspacing=1.2)
    fig.savefig(OUT / "achievable_set.pdf")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Fig. 3 - Shannon bounds vs Bloch angle
# ---------------------------------------------------------------------------
def fig_entropic_bounds():
    thetas = np.linspace(1e-3, np.pi / 2, 181)
    exact, mu, bplus, btimes, bsr = [], [], [], [], []
    for th in thetas:
        M, N = pair(th)
        c = mj.overlap_cmax(M, N)
        exact.append(mj.min_entropy_sum(M, N, num=1201)[0])
        mu.append(mj.maassen_uffink(c))
        bplus.append(mj.shannon(mj.omega_direct_sum_projective(c)))
        btimes.append(mj.shannon(mj.omega_tensor_projective(c)))
        bsr.append(mj.sanchez_ruiz_ktw(c))
    deg = np.degrees(thetas)

    fig, ax = plt.subplots(figsize=(COL, 2.5))
    ax.plot(deg, exact, color=INK, lw=1.8, label="exact minimum")
    ax.plot(deg, bplus, color=C1, label=r"$H(\omega_\oplus)$ (direct sum)")
    ax.plot(deg, btimes, color=C3, ls=(0, (1.2, 1.2)), label=r"$H(\omega_\otimes)$ (tensor)")
    ax.plot(deg, mu, color=C2, ls="--", label=r"Maassen--Uffink $-\log_2 c$")
    ax.plot(deg, bsr, color=C4, ls="-.", lw=1.3,
            label=r"S\'anchez-Ruiz--KTW")

    t1 = mj.crossover_sqrt_c(lambda c: mj.shannon(mj.omega_direct_sum_projective(c)))
    th1 = np.degrees(2 * np.arccos(t1))
    ax.axvline(th1, color=INK2, lw=0.6, ls=":")
    ax.text(th1 - 1.5, 0.08, rf"${th1:.1f}^\circ$", ha="right", fontsize=7, color=INK2)

    ax.set_xlabel(r"Bloch angle $\theta$ between $\hat m$ and $\hat n$ (deg)")
    ax.set_ylabel(r"lower bound on $H(M)+H(N)$ (bits)")
    ax.set_xlim(0, 90)
    ax.set_ylim(0, 1.05)
    ax.set_xticks([0, 15, 30, 45, 60, 75, 90])
    ax.legend(loc="upper left")
    fig.savefig(OUT / "entropic_bounds.pdf")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Fig. 2 - Lorenz curves at theta = 60 deg
# ---------------------------------------------------------------------------
def fig_lorenz():
    theta = np.pi / 3
    M, N = pair(theta)
    c = mj.overlap_cmax(M, N)
    w = mj.omega_direct_sum_projective(c)
    k = np.arange(5)
    L = lambda v: np.concatenate([[0], mj.lorenz(v)])

    rng = np.random.default_rng(1)
    states = mj.random_ball(150, rng)
    vecs = mj.direct_sum(M.probs(states), N.probs(states))

    fig, ax = plt.subplots(figsize=(COL, 2.5))
    for v in vecs:
        ax.plot(k, L(v), color=GRID, lw=0.6, zorder=1)
    t = np.cos(theta / 2)
    eig = mj.direct_sum(M.probs(M.axis), N.probs(M.axis))
    bis = mj.direct_sum(M.probs(mj.unit(M.axis + N.axis)), N.probs(mj.unit(M.axis + N.axis)))
    ax.plot(k, L(eig), color=C2, ls="--", marker="s", ms=4, label=r"eigenstate $\hat r=\hat m$")
    ax.plot(k, L(bis), color=C3, ls="-.", marker="^", ms=4.5, label=r"bisector $\hat r\propto\hat m+\hat n$")
    ax.plot(k, L(w), color=C1, lw=1.8, marker="o", ms=4.5, label=r"optimal bound $\omega_\oplus$", zorder=4)
    ax.plot([], [], color=GRID, lw=2, label="random states")

    ax.set_xlabel(r"$k$")
    ax.set_ylabel(r"$\sum_{i\leq k}(p\oplus q)^\downarrow_i$")
    ax.set_xticks(k)
    ax.set_ylim(0, 2.08)
    ax.legend(loc="lower right")
    ax.text(0.03, 0.95, rf"$\theta=60^\circ,\ \sqrt{{c}}={t:.3f}$", transform=ax.transAxes,
            fontsize=7.5, color=INK2, va="top")
    fig.savefig(OUT / "lorenz.pdf")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Fig. 4 - the whole Renyi family at fixed Bloch angle
# ---------------------------------------------------------------------------
def fig_renyi_family():
    alphas = np.logspace(-1, np.log10(50), 141)
    valid = alphas <= 1
    fig, axes = plt.subplots(2, 1, figsize=(COL, 4.3), sharex=True)
    for ax, deg, tag in zip(axes, (60, 85), ("(a)", "(b)")):
        M, N = pair(np.radians(deg))
        c = mj.overlap_cmax(M, N)
        exact = np.array([mj.min_entropy_sum(M, N, alpha=a, num=1201)[0] for a in alphas])
        dsum = np.array([mj.renyi_direct_sum_bound(c, a) for a in alphas])
        tens = np.array([mj.renyi_tensor_bound(c, a) for a in alphas])
        ax.plot(alphas, exact, color=INK, lw=1.8, label="exact minimum")
        ax.plot(alphas[valid], dsum[valid], color=C1,
                label=r"direct sum $H_\alpha(\sqrt{c},1-\sqrt{c})$, $\alpha\leq1$")
        ax.plot(alphas[~valid], dsum[~valid], color=C1, lw=0.9, ls=(0, (4, 2)),
                label=r"same expression, $\alpha>1$ (not guaranteed)")
        ax.plot(alphas, tens, color=C3, ls=(0, (1.2, 1.2)), label=r"tensor product $H_\alpha(\omega_\otimes)$")
        ax.plot(alphas[valid], np.full(valid.sum(), mj.maassen_uffink(c)), color=C2, ls="--",
                label=r"Maassen--Uffink, $\alpha\leq1$")
        ax.axvline(1, color=INK2, lw=0.6, ls=":")
        ax.text(0.97, 0.93, rf"{tag}\quad$\theta={deg}^\circ$", transform=ax.transAxes, ha="right", va="top",
                fontsize=8, color=INK2)
        ax.set_ylabel(r"bound on $H_\alpha(M)+H_\alpha(N)$", fontsize=8)
        ax.set_ylim(0, 1.08)
    axes[-1].set_xscale("log")
    axes[-1].set_xlim(alphas[0], alphas[-1])
    axes[-1].set_xticks([0.1, 0.5, 1, 2, 5, 10, 50])
    axes[-1].set_xticklabels(["0.1", "0.5", "1", "2", "5", "10", "50"])
    axes[-1].set_xlabel(r"R\'enyi order $\alpha$")
    axes[1].legend(loc="lower left", fontsize=6.8, handlelength=2.4)
    fig.savefig(OUT / "renyi_family.pdf")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Fig. 5 - POVMs: bound vs exact as a function of sharpness (a) and of bias (b)
# ---------------------------------------------------------------------------
def fig_povm():
    etas = np.linspace(0.02, 1.0, 50)
    mus = np.linspace(0.0, 0.5, 26)
    fig, (ax_a, ax_b) = plt.subplots(2, 1, figsize=(COL, 4.6))
    fig.subplots_adjust(hspace=0.4)  # room for the x label of panel (a)
    for theta, col, lab in [(np.pi / 2, C1, r"90^\circ"), (np.pi / 4, C2, r"45^\circ")]:
        a, b = mj.axis_in_xz_plane(0), mj.axis_in_xz_plane(theta)
        pairs_a = [(mj.TwoOutcomePOVM(a, eta=eta), mj.TwoOutcomePOVM(b, eta=eta)) for eta in etas]
        pairs_b = [(mj.TwoOutcomePOVM(a, eta=0.5, mu=mu), mj.TwoOutcomePOVM(b, eta=0.5)) for mu in mus]
        for ax, xs, pairs in ((ax_a, etas, pairs_a), (ax_b, mus, pairs_b)):
            exact = [mj.min_entropy_sum(M, N, num=1201)[0] for M, N in pairs]
            bound = [mj.shannon(mj.omega_direct_sum(M, N)) for M, N in pairs]
            ax.plot(xs, exact, color=col, label=rf"exact, $\theta={lab}$")
            ax.plot(xs, bound, color=col, ls="--", label=rf"$H(\omega_\oplus)$, $\theta={lab}$")
    ax_a.set_xlabel(r"sharpness $\eta=\zeta$ (unbiased, $\mu=\nu=0$)")
    ax_a.set_xlim(0, 1)
    ax_a.set_ylim(0.3, 2.1)
    ax_a.legend(loc="lower left", ncol=1)
    ax_b.set_xlabel(r"bias $\mu$ of $M$ ($\eta=\zeta=\frac12$, $\nu=0$)")
    ax_b.set_xlim(0, 0.5)
    ax_b.set_ylim(0.8, 1.9)
    for ax, tag in ((ax_a, "(a)"), (ax_b, "(b)")):
        ax.set_ylabel(r"$H(M)+H(N)$ (bits)")
        ax.text(0.97, 0.93, tag, transform=ax.transAxes, ha="right", va="top", fontsize=8, color=INK2)
    fig.savefig(OUT / "povm.pdf")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Fig. 6 - imperfect detectors: when do ideal-detector bounds survive?
# ---------------------------------------------------------------------------
def fig_detector_bias():
    fig, (ax_a, ax_b) = plt.subplots(2, 1, figsize=(COL, 6.0),
                                   gridspec_kw={"height_ratios": [1.25, 1.0]})
    fig.subplots_adjust(hspace=0.62)

    # (a) PBS with detector efficiencies (eta_H, eta_V), orthogonal axes (theta = 90 deg).
    theta = np.pi / 2
    sc = np.cos(theta / 2)
    n = 241
    eh = np.linspace(0.0, 1.0, n)
    ev = np.linspace(0.0, 1.0, n)
    EV, EH = np.meshgrid(ev, eh)
    MU, ETA = 0.5 * (EH - EV), 0.5 * (EH + EV)
    lp = np.abs(MU) > sc * (1 - ETA) + 1e-12          # Proposition 4(iii)
    sh = np.zeros_like(lp)
    for i in range(n):
        for j in range(n):
            sh[i, j] = mj.shannon_min_in_plane(theta, MU[i, j], ETA[i, j], num=2001) < 1 - 1e-9
    ax_a.contourf(EV, EH, lp.astype(float), levels=[0.5, 1.5], colors=[C1], alpha=0.22)
    ax_a.contourf(EV, EH, sh.astype(float), levels=[0.5, 1.5], colors=[C2], alpha=0.45)
    ax_a.contour(EV, EH, lp.astype(float), levels=[0.5], colors=[C1], linewidths=1.0)
    ax_a.plot([0, 1], [0, 1], color=INK2, lw=0.6, ls=":")
    ax_a.fill([], [], color=C1, alpha=0.22, label=r"ideal relation $p\oplus q\prec\omega_\oplus$ violated ($\Lambda>2\sqrt{c}$)")
    ax_a.fill([], [], color=C2, alpha=0.45, label=r"ideal Shannon bound (1 bit) violated")
    ax_a.set_xlabel(r"efficiency $\eta_V$")
    ax_a.set_ylabel(r"efficiency $\eta_H$")
    ax_a.set_xlim(0, 1)
    ax_a.set_ylim(0, 1)
    ax_a.set_aspect("equal")
    ax_a.text(0.5, 0.45, r"unbiased, $\eta_H=\eta_V$", fontsize=7, color=INK2, rotation=45,
              ha="center", va="center")
    ax_a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), fontsize=6.8, handlelength=1.4)

    # (b) click/no-click detector, outcome 0 = click: E_0 = eta_d P.
    eds = np.linspace(0.3, 1.0, 71)
    for deg, col in ((90, C1), (60, C2)):
        th = np.radians(deg)
        a, b = mj.axis_in_xz_plane(0), mj.axis_in_xz_plane(th)
        true_min = [mj.shannon_min_in_plane(th, e - 1, e) for e in eds]
        bound = [mj.shannon(mj.omega_direct_sum(mj.click_detector(a, e), mj.click_detector(b, e)))
                 for e in eds]
        ideal = mj.shannon_min_in_plane(th, 0.0, 1.0)
        ax_b.plot(eds, true_min, color=col, label=rf"exact minimum, $\theta={deg}^\circ$")
        ax_b.plot(eds, bound, color=col, ls=(0, (1.2, 1.2)), label=rf"$H(\omega_\oplus(M,N))$, $\theta={deg}^\circ$")
        ax_b.axhline(ideal, color=col, lw=0.8, ls="--")
    ax_b.set_xlabel(r"detection efficiency $\eta_d$ (click/no-click)")
    ax_b.set_ylabel(r"minimum of $H(M)+H(N)$ (bits)")
    ax_b.set_xlim(0.3, 1.0)
    ax_b.set_ylim(0.2, 1.08)
    ideal_60 = mj.shannon_min_in_plane(np.radians(60), 0.0, 1.0)
    ideal_90 = mj.shannon_min_in_plane(np.pi / 2, 0.0, 1.0)
    ax_b.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0])
    ax_b.tick_params(right=False)
    ax_b_r = ax_b.twinx()
    ax_b_r.set_ylim(ax_b.get_ylim())
    ax_b_r.set_yticks([ideal_60, ideal_90])
    ax_b_r.set_yticklabels([r"$60^\circ$", r"$90^\circ$"])
    ax_b_r.tick_params(axis="y", direction="in", labelsize=7.5, length=3.5, width=0.8)
    for tick_label, col in zip(ax_b_r.get_yticklabels(), (C2, C1)):
        tick_label.set_color(col)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), fontsize=6.6,
                ncol=2, handlelength=2.0, columnspacing=1.2)
    for ax, tag in ((ax_a, "(a)"), (ax_b, "(b)")):
        ax.text(-0.02, 1.04, tag, transform=ax.transAxes, ha="right", va="bottom", fontsize=8, color=INK2)
    fig.savefig(OUT / "detector_bias.pdf")
    plt.close(fig)


if __name__ == "__main__":
    fig_achievable_set()
    fig_entropic_bounds()
    fig_lorenz()
    fig_renyi_family()
    fig_povm()
    fig_detector_bias()
    print("figures written to", OUT)
