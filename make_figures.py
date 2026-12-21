"""Generate the 4 publication figures for the Technical Note.

All physics curves (Fig. 1) and full-network length/phase distributions (Fig. 2) are
computed directly from `isonet` under the clean equal-duration contrast protocol and
cached in `figures/figure_data.npz` (use `--replot` to regenerate plots in <2 s).
Summary panels in Fig. 3 and Fig. 4 plot the verified equal-duration measurements from:
  - `experiments/final_verification.py` (4 frequency jumps + 5-seed 120-network XOR)
  - `experiments/stability_empirical.py` (direct r''*Delta_c vs r''*A measurements)
  - `experiments/observable_ablation.py` (P=const vs P(L) vs reduced cosine ablation)
  - `experiments/stability_theory.py`    (H=6 reactive vs observable cosine decomposition)

Usage:
    python make_figures.py          # run simulations (if no cache) + render PNG (300 dpi) & PDF
    python make_figures.py --replot # re-render figures immediately from figures/figure_data.npz
"""
from __future__ import annotations

import argparse
from pathlib import Path
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from isonet import IsoNet, Params, init_lengths, score, train
from isonet.network import EXAMPLES, TASKS
from experiments.bptt_reference import train_bptt
from experiments.frequency_jump_controls import train_logged, train_random_teacher, train_teacherless

OUT_DIR = Path(__file__).resolve().parent / "figures"
CACHE = OUT_DIR / "figure_data.npz"

# Clean, colorblind-friendly palette (Okabe-Ito inspired)
C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#882255"
C_GOLD = "#E69F00"
C_GREY = "#6B7280"
C_LIGHT = "#D1D5DB"
C_DARK = "#1F2937"


def set_style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "axes.edgecolor": "#374151",
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.2,
        "legend.frameon": True,
        "legend.facecolor": "white",
        "legend.edgecolor": "#E5E7EB",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
    })


def compute_fig2_data() -> dict[str, np.ndarray]:
    """Compute exact network distributions for Fig. 2 under equal-duration contrast."""
    t0 = time.time()
    B = 24
    net1 = IsoNet(hidden=16, p=Params(omega=3.0, thickness=0.020, motor=0.5))
    net2 = IsoNet(hidden=16, p=Params(omega=3.75, thickness=0.020, motor=0.5))

    print("[1/4] Computing clean XOR d(ln V)/dL (equal duration, B=24)...", flush=True)
    rng = np.random.default_rng(42)
    L0 = init_lengths(net1, rng, B, lo=36.0, hi=74.0)
    L_lnV, _ = train(net1, "XOR", L0, steps=500, rng=rng)
    sc_lnV = score(net1, "XOR", L_lnV, starts=16)

    print("[2/4] Computing Group D teacherless descent (ln V and V) + |Delta phi|...", flush=True)
    L_D_lnV = train_teacherless(net1, L0, mode="lnV", steps=450, rng=np.random.default_rng(42))
    L_D_V = train_teacherless(net1, L0, mode="V", steps=450, rng=np.random.default_rng(42))
    u_D = net1.settle(net1.matrix(L_D_lnV), net1.start(B, np.random.default_rng(99), EXAMPLES), 240.0, tol=0.0)
    a_D, b_D = u_D[..., net1.links[:, 0]], u_D[..., net1.links[:, 1]]
    dphi_D_lnV = np.abs(np.rad2deg(np.angle(a_D * b_D.conj()))).ravel()
    u_DV = net1.settle(net1.matrix(L_D_V), net1.start(B, np.random.default_rng(99), EXAMPLES), 240.0, tol=0.0)
    a_DV, b_DV = u_DV[..., net1.links[:, 0]], u_DV[..., net1.links[:, 1]]
    dphi_D_V = np.abs(np.rad2deg(np.angle(a_DV * b_DV.conj()))).ravel()

    print("[3/4] Computing Group B1 random-target jump (3.0 -> 3.75, matched rate)...", flush=True)
    rng_p = np.random.default_rng(42)
    L0_p = init_lengths(net1, rng_p, B, lo=36.0, hi=74.0)
    L1, _ = train_logged(net1, "XOR", L0_p, steps=450, rng=rng_p)
    L_A, p_A = train_logged(net2, "XOR", L1, steps=450, rng=np.random.default_rng(100))
    L_B1, _ = train_random_teacher(net2, L1, steps=450, rng=np.random.default_rng(100), p_schedule=p_A)
    sc_A = score(net2, "XOR", L_A, starts=16)
    sc_B1 = score(net2, "XOR", L_B1, starts=16)

    print("[4/4] Computing BPTT + Adam reference (250 steps, mist=0)...", flush=True)
    L_bptt = train_bptt(
        net1, "XOR", L0, steps=250, rng=np.random.default_rng(42),
        gated=False, mistune=0.0, adam_lr=0.15,
    )
    sc_bptt = score(net1, "XOR", L_bptt, starts=16)

    print(f"Simulations complete in {time.time() - t0:.1f}s", flush=True)
    return dict(
        lam1=np.array(net1.lam),
        lam2=np.array(net2.lam),
        L0=L0,
        L_lnV=L_lnV,
        sc_lnV=sc_lnV,
        L_D_lnV=L_D_lnV,
        L_D_V=L_D_V,
        dphi_D_lnV=dphi_D_lnV,
        dphi_D_V=dphi_D_V,
        L_A=L_A,
        sc_A=sc_A,
        L_B1=L_B1,
        sc_B1=sc_B1,
        L_bptt=L_bptt,
        sc_bptt=sc_bptt,
    )


def save_fig(fig: plt.Figure, name: str):
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_DIR / f"{name}.png", dpi=300)
    fig.savefig(OUT_DIR / f"{name}.pdf")
    plt.close(fig)
    print(f"Saved {name}.png & .pdf", flush=True)


def plot_fig1():
    """Fig. 1: Single-string physics — coupling impedance, fixed-phase V(L), and r(L), r'(L)."""
    net = IsoNet(hidden=16, p=Params(omega=3.0, thickness=0.020, motor=0.5))
    lam = net.lam
    w = net.L_grid / lam
    mask = (w >= 0.75) & (w <= 2.35)
    wm = w[mask]
    Lg = net.L_grid[mask]

    # Rotating-frame cross coupling M_cross = (-i / omega) * cross_grid
    M_cross = (-1j / net.p.omega) * net.cross_grid[mask]
    sync_part = M_cross.real
    react_part = M_cross.imag

    P = net.P_grid[mask]
    R = net.R_grid.real[mask]
    r = R / P
    dr = np.gradient(r, Lg) * lam  # dimensionless dr / d(L/lam)

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.85), gridspec_kw={"wspace": 0.28})

    # Panel (a): Real vs reactive coupling
    ax = axes[0]
    for h in (1.0, 1.5, 2.0):
        ax.axvline(h, color=C_LIGHT, ls="--", lw=0.9, zorder=0)
    ax.axhline(0, color="#9CA3AF", lw=0.7, zorder=0)
    ax.plot(wm, sync_part, color=C_BLUE, lw=2.0, label=r"Synchronizing $\mathrm{Re}(M_{\mathrm{cross}})$")
    ax.plot(wm, react_part, color=C_ORANGE, lw=1.7, ls="-.", label=r"Reactive $\mathrm{Im}(M_{\mathrm{cross}})$")
    ax.annotate("Quadrature\n($1.25\\lambda$)", xy=(1.25, np.interp(1.25, wm, react_part)),
                xytext=(1.32, 0.095), fontsize=8.2, color=C_ORANGE,
                arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=0.95))
    ax.set_title("(a) Resonant link coupling")
    ax.set_xlabel(r"Normalized string length $L / \lambda$")
    ax.set_ylabel(r"Envelope coupling $M_{\mathrm{cross}}$")
    ax.set_xlim(0.75, 2.35)
    ax.set_ylim(-0.145, 0.165)
    ax.legend(loc="lower right")

    # Panel (b): Elastic energy V(L) for fixed endpoint phase differences
    ax = axes[1]
    for h in (1.0, 1.5, 2.0):
        ax.axvline(h, color=C_LIGHT, ls="--", lw=0.9, zorder=0)
    for q in (1.25, 1.75):
        ax.axvline(q, color="#FDE68A", ls=":", lw=1.2, zorder=0)
    V0 = 2.0 * P * (1.0 + r * 1.0)
    V90 = 2.0 * P * (1.0 + r * 0.0)
    V180 = 2.0 * P * (1.0 - r * 1.0)
    scale = np.median(V90)
    ax.plot(wm, V0 / scale, color=C_ORANGE, lw=2.0, label=r"$\Delta\phi = 0^\circ$ (min at $1\lambda, 2\lambda$)")
    ax.plot(wm, V180 / scale, color=C_BLUE, lw=2.0, label=r"$\Delta\phi = 180^\circ$ (min at $1.5\lambda$)")
    ax.plot(wm, V90 / scale, color=C_GREY, lw=1.8, ls="--", label=r"$\Delta\phi = 90^\circ$ (min at $1.25\lambda, 1.75\lambda$)")
    ax.set_title(r"(b) Elastic energy $V(L)$ at fixed $\Delta\phi$")
    ax.set_xlabel(r"Normalized string length $L / \lambda$")
    ax.set_ylabel(r"Normalized elastic energy $V / V_{\mathrm{med}}$")
    ax.set_xlim(0.75, 2.35)
    ax.set_ylim(0, 4.2)
    ax.legend(loc="upper right")

    # Panel (c): r(L) and dispersive slope r'(L)
    ax = axes[2]
    for h in (1.0, 1.5, 2.0):
        ax.axvline(h, color=C_LIGHT, ls="--", lw=0.9, zorder=0)
    ax.axhline(0, color="#9CA3AF", lw=0.7, zorder=0)
    l1, = ax.plot(wm, r, color=C_PURPLE, lw=2.1, label=r"$r(L) = R(L)/P(L)$")
    ax.set_ylabel(r"Normalized cross-energy $r(L)$", color=C_PURPLE)
    ax.tick_params(axis="y", labelcolor=C_PURPLE)
    ax.set_ylim(-1.15, 1.15)

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    l2, = ax2.plot(wm, dr, color=C_GREEN, lw=1.6, ls="--", label=r"Dispersive slope $\lambda\, r'(L)$")
    ax2.set_ylabel(r"Dimensionless slope $\lambda\, r'(L)$", color=C_GREEN)
    ax2.tick_params(axis="y", labelcolor=C_GREEN)
    ax2.set_ylim(-7.0, 7.0)

    # Mark stationary points r'(L*)=0
    for hm, col in ((1.0, C_ORANGE), (1.5, C_BLUE), (2.0, C_ORANGE)):
        rv = np.interp(hm, wm, r)
        ax.scatter([hm], [rv], color=col, s=36, zorder=5, edgecolor="white", linewidth=0.7)
    ax.set_title(r"(c) $r(L)$ extrema ($r'=0,\; r\,r'' < 0$)")
    ax.set_xlabel(r"Normalized string length $L / \lambda$")
    ax.set_xlim(0.75, 2.35)
    ax.legend([l1, l2], [l1.get_label(), l2.get_label()], loc="upper center", bbox_to_anchor=(0.5, -0.20), ncol=1)

    save_fig(fig, "fig1_single_string_physics")


def plot_fig2(data: dict[str, np.ndarray]):
    """Fig. 2: Separation of the four dynamical regimes (equal-duration contrast)."""
    lam1 = float(data["lam1"])
    lam2 = float(data["lam2"])

    w0 = (data["L0"] / lam1).ravel()
    w_lnV = (data["L_lnV"] / lam1).ravel()
    w_D = (data["L_D_lnV"] / lam1).ravel()
    w_B1 = (data["L_B1"] / lam2).ravel()
    w_bptt = (data["L_bptt"] / lam1).ravel()
    dphi_D = data["dphi_D_lnV"]

    def hdist(w):
        return float(np.abs(w - np.round(2 * w) / 2).mean())

    bins = np.linspace(0.75, 2.75, 65)
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 7.4), gridspec_kw={"hspace": 0.36, "wspace": 0.24})

    def add_harm_lines(ax, show_anti=False):
        for h in (1.0, 1.5, 2.0, 2.5):
            col = C_ORANGE if int(round(2 * h)) % 2 == 0 else C_BLUE
            ax.axvline(h, color=col, ls=":", lw=1.0, alpha=0.65, zorder=1)
        if show_anti:
            for q in (1.25, 1.75, 2.25):
                ax.axvline(q, color=C_GOLD, ls="--", lw=1.1, alpha=0.8, zorder=1)

    # (a) Clean d(ln V)/dL with XOR teacher vs Initial
    ax = axes[0, 0]
    add_harm_lines(ax)
    ax.hist(w0, bins=bins, density=True, color=C_LIGHT, alpha=0.8, label="Initial uniform $L_0$")
    ax.hist(w_lnV, bins=bins, density=True, color=C_BLUE, alpha=0.78, label=r"Trained $\partial_L \ln V$ (XOR)")
    sc_lnV = data["sc_lnV"]
    ax.set_title(r"(a) Contrastive $\partial_L \ln V$ + XOR teacher")
    ax.set_xlabel(r"$L / \lambda_1$")
    ax.set_ylabel("Density")
    ax.set_ylim(0, 19.5)
    ax.text(0.97, 0.94,
            f"100%: {int((sc_lnV>0.99).sum())}/24  (mean {sc_lnV.mean():.3f})\n"
            f"dist to $0.5\\lambda$: {hdist(w_lnV):.4f}$\\lambda$",
            transform=ax.transAxes, ha="right", va="top", fontsize=8.3,
            bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#D1D5DB"))
    ax.legend(loc="upper left")

    # (b) Teacherless descent (Group D) + inset of |Delta phi|
    ax = axes[0, 1]
    add_harm_lines(ax, show_anti=True)
    ax.hist(w_D, bins=bins, density=True, color=C_GOLD, alpha=0.85, label=r"Teacherless $-\partial_L \ln V$ (Group D)")
    ax.set_title("(b) Teacherless descent (quadrature trap, XOR patterns)")
    ax.set_xlabel(r"$L / \lambda_1$")
    ax.set_ylabel("Density")
    ax.text(0.03, 0.92,
            f"XOR 100%: 0/24\n"
            f"dist to $0.5\\lambda$: {hdist(w_D):.4f}$\\lambda$\n"
            f"0.0% at harmonics",
            transform=ax.transAxes, ha="left", va="top", fontsize=8.2,
            bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#D1D5DB"))
    # Inset showing endpoint |Delta phi| distribution centered at 90 deg
    ins = ax.inset_axes([0.55, 0.48, 0.42, 0.45])
    ins.hist(dphi_D, bins=np.linspace(0, 180, 31), density=True, color=C_ORANGE, alpha=0.8)
    ins.axvline(90, color=C_DARK, ls="--", lw=1.0)
    ins.set_title(f"Endpoint $|\\Delta\\phi|$ (mean {dphi_D.mean():.1f}°)", fontsize=7.6)
    ins.set_xticks([0, 90, 180])
    ins.set_yticks([])
    ins.tick_params(labelsize=7.2)

    # (c) Random-target teacher (Group B1, matched intervention rate)
    ax = axes[1, 0]
    add_harm_lines(ax)
    ax.hist(w_B1, bins=bins, density=True, color=C_PURPLE, alpha=0.82, label="Random targets (Group B1)")
    sc_B1 = data["sc_B1"]
    ax.set_title(r"(c) Contrastive $\partial_L \ln V$ + random targets (Group B1)")
    ax.set_xlabel(r"$L / \lambda_2$ (after $\omega: 3.0 \to 3.75$)")
    ax.set_ylabel("Density")
    ax.text(0.03, 0.92,
            f"XOR 100%: {int((sc_B1>0.99).sum())}/24  (mean {sc_B1.mean():.3f})\n"
            f"dist to $0.5\\lambda_2$: {hdist(w_B1):.4f}$\\lambda_2$\n"
            f"Quantizes WITHOUT learning",
            transform=ax.transAxes, ha="left", va="top", fontsize=8.2,
            bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#D1D5DB"))

    # (d) Exact BPTT + Adam reference
    ax = axes[1, 1]
    add_harm_lines(ax)
    ax.hist(w0, bins=bins, density=True, color=C_LIGHT, alpha=0.7, label="Initial uniform $L_0$")
    ax.hist(w_bptt, bins=bins, density=True, color=C_GREEN, alpha=0.75, label="BPTT + Adam (250 steps)")
    sc_bptt = data["sc_bptt"]
    ax.set_title("(d) Exact trajectory gradient (BPTT + Adam)")
    ax.set_xlabel(r"$L / \lambda_1$")
    ax.set_ylabel("Density")
    ax.set_ylim(0, 2.10)
    ax.text(0.98, 0.95,
            f"mean acc: {sc_bptt.mean():.3f} (100%: {int((sc_bptt>0.99).sum())}/24)\n"
            f"dist to $0.5\\lambda$: {hdist(w_bptt):.4f}$\\lambda$\n"
            f"Learns WITHOUT quantizing",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.9,
            bbox=dict(boxstyle="round,pad=0.30", fc="white", ec="#D1D5DB"))
    ax.legend(loc="upper left", fontsize=7.6)

    save_fig(fig, "fig2_four_regimes")


def plot_fig3():
    """Fig. 3: Four frequency-jump control experiments (verified equal-duration data from experiments/final_verification.py)."""
    labels = [
        "XOR\n3.00 → 3.75",
        "XOR\n3.00 → 2.25\n(honest limit)",
        "NAND\n3.00 → 3.75",
        "NAND\n3.00 → 2.25",
    ]
    # Verified mean accuracies (16 random starts x 4 cases, B=24, equal-duration contrast)
    post = [0.405, 0.490, 0.162, 0.382]
    grpA = [0.907, 0.676, 1.000, 1.000]
    grpB1 = [0.205, 0.258, 0.174, 0.299]
    grpC = [0.534, 0.596, 0.423, 0.858]
    grpC2 = [0.991, 0.783, 1.000, 0.977]

    # Exact 100%-network counts (out of 24)
    nA = ["12/24", "3/24", "24/24", "24/24"]
    nB1 = ["0/24", "0/24", "0/24", "0/24"]
    nC = ["0/24", "0/24", "1/24", "12/24"]
    nC2 = ["22/24", "5/24", "24/24", "19/24"]

    # Verified harmonic distances dist / lam2
    d_post = [0.1302, 0.1284, 0.1285, 0.1268]
    d_A = [0.0021, 0.0083, 0.0181, 0.0310]
    d_B1 = [0.0105, 0.0235, 0.0513, 0.0702]

    x = np.arange(len(labels))
    w = 0.155

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 4.5), gridspec_kw={"width_ratios": [1.55, 1.0], "wspace": 0.24})

    # Panel (a): Mean accuracy + 100% count labels
    bars = [
        (x - 2 * w, post, C_LIGHT, "Post-jump (unadapted)", None),
        (x - 1 * w, grpA, C_BLUE, "Group A: Task teacher (uninformed)", nA),
        (x + 0 * w, grpB1, C_PURPLE, "Group B1: Random targets (matched rate)", nB1),
        (x + 1 * w, grpC, C_ORANGE, "Group C: Nearest $0.5\\lambda_2$ snap (informed)", nC),
        (x + 2 * w, grpC2, C_GREEN, "Group C2: Same-class snap (informed)", nC2),
    ]
    for pos, vals, col, lab, tags in bars:
        rects = ax1.bar(pos, vals, width=w * 0.92, color=col, edgecolor="white", linewidth=0.5, label=lab)
        if tags is not None:
            for r, tg in zip(rects, tags):
                ax1.text(r.get_x() + r.get_width() / 2, r.get_height() + 0.018, tg,
                         ha="center", va="bottom", fontsize=6.8, rotation=90, color=C_DARK)

    ax1.set_title("(a) Functional recovery across four frequency jumps")
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels)
    ax1.set_ylabel("Mean test accuracy (16 random starts)")
    ax1.set_ylim(0, 1.24)
    ax1.axhline(1.0, color="#D1D5DB", ls=":", lw=0.8)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2)

    # Panel (b): Harmonic alignment distance (dist / lam2)
    w2 = 0.24
    ax2.bar(x - w2, d_post, width=w2 * 0.9, color=C_LIGHT, label="Post-jump (misaligned)")
    ax2.bar(x, d_A, width=w2 * 0.9, color=C_BLUE, label="Group A (Task teacher)")
    ax2.bar(x + w2, d_B1, width=w2 * 0.9, color=C_PURPLE, label="Group B1 (Random targets)")
    ax2.axhline(0.125, color=C_GREY, ls="--", lw=0.9, label="Uniform random expectation ($0.125\\lambda_2$)")
    ax2.set_title(r"(b) Harmonic re-alignment (dist to $0.5\lambda_2$)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels)
    ax2.set_ylabel(r"Mean distance to nearest $0.5\lambda_2$ ($\lambda_2$)")
    ax2.set_ylim(0, 0.16)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=1)

    save_fig(fig, "fig3_frequency_jumps")


def plot_fig4():
    """Fig. 4: Observable ablation (P=const vs P(L)), direct stability r''*A, and V vs ln V gradient paradox."""
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.35), gridspec_kw={"wspace": 0.30})

    # Panel (a): Observable ablation from experiments/observable_ablation.py (equal-duration, B=24)
    ax = axes[0]
    rules = [
        r"1. $\partial_L \ln V$" + "\n(full)",
        r"2. $\partial_L V$" + "\n(no log)",
        r"3. $P=\mathrm{const}$" + "\n(keep $S$)",
        r"4. $P,S=\mathrm{const}$" + "\n" + r"($-r'\Delta c$)",
        r"5. Reduced" + "\n" + r"$\ln(1-0.92\cos)$",
    ]
    acc_scratch = [0.958, 0.083, 0.613, 0.623, 0.957]
    acc_jumpA = [0.907, 0.086, 0.922, 0.926, 0.878]
    y = np.arange(len(rules))
    h = 0.35
    ax.barh(y - h / 2, acc_scratch, height=h, color=C_BLUE, label="XOR from scratch ($\\omega=3.0$)")
    ax.barh(y + h / 2, acc_jumpA, height=h, color=C_GREEN, label="Jump $3.0\\to 3.75$ (Group A)")
    for yi, a1, a2, n1, n2 in zip(
        y, acc_scratch, acc_jumpA,
        ["19/24", "0/24", "3/24", "5/24", "19/24"],
        ["12/24", "0/24", "19/24", "15/24", "11/24"],
    ):
        ax.text(a1 + 0.02, yi - h / 2, n1, va="center", fontsize=7.4, color=C_BLUE, fontweight="bold")
        ax.text(a2 + 0.02, yi + h / 2, n2, va="center", fontsize=7.4, color=C_GREEN, fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels(rules, fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.20)
    ax.set_xlabel("Mean XOR accuracy")
    ax.set_title("(a) Observable ablation ($P'$ vs $1/(1+rc)$)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, -0.18), ncol=1, fontsize=7.8)

    # Panel (b): Direct stability r''*dc vs r''*A from experiments/stability_empirical.py (equal-duration)
    ax = axes[1]
    cats = ["Group A\neven", "Group A\nodd", "Group B1\neven", "Group B1\nodd"]
    # Verified early-window measurements from experiments/stability_empirical.py (equal-duration)
    r2_dc = [0.00103, 0.00081, 0.00021, 0.00004]
    r2_A = [0.02759, 0.01954, 0.02383, 0.01049]
    x = np.arange(len(cats))
    bw = 0.36
    ax.bar(x - bw / 2, r2_dc, width=bw, color=C_GOLD, label=r"Mean numerator: $r''\cdot \Delta c$")
    ax.bar(x + bw / 2, r2_A, width=bw, color=C_PURPLE, label=r"Mean full $\ln V$: $r''\cdot \mathcal{A}$ (with $1/(1+rc)$)")
    ax.axhline(0, color="#6B7280", lw=0.7)
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8.2)
    ax.set_ylabel(r"Mean stabilizing curvature ($>0$ = attractor)")
    ax.set_title(r"(b) Jensen rectification ($r''\!\cdot\!\mathcal{A} \gg r''\!\cdot\!\Delta c$)")
    ax.set_ylim(-0.002, 0.036)
    ax.annotate("B1: $\\Delta c \\approx 0$,\nyet $r''\\mathcal{A} > 0$ (>100$\\times$)", xy=(2 + bw / 2, 0.0242),
                xytext=(1.75, 0.0295), fontsize=7.8, color=C_PURPLE,
                arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=0.95))
    ax.legend(loc="upper center", bbox_to_anchor=(0.50, -0.18), ncol=1, fontsize=7.8)

    # Panel (c): Gradient-alignment vs functional outcome contrast (stability_theory + observable_ablation)
    ax = axes[2]
    # Two clear bar groups comparing cos(exact, rule) vs XOR mean accuracy & quantization tightness (1 - dist/0.125)
    metrics = ["Cosine with\nexact grad\n(H=6)", "XOR mean\naccuracy\n(H=16)", "Harmonic\nalignment\n(1 − d/0.125)"]
    vals_V = [0.52, 0.083, max(0.0, 1.0 - 0.1266 / 0.125)]
    vals_lnV = [0.12, 0.958, 1.0 - 0.0021 / 0.125]
    xm = np.arange(len(metrics))
    ax.bar(xm - bw / 2, vals_V, width=bw, color=C_ORANGE, label=r"$\partial_L V$ (no log)")
    ax.bar(xm + bw / 2, vals_lnV, width=bw, color=C_BLUE, label=r"$\partial_L \ln V$ (log)")
    for xi, v1, v2 in zip(xm, vals_V, vals_lnV):
        ax.text(xi - bw / 2, v1 + 0.025, f"{v1:.2f}", ha="center", fontsize=7.8, color=C_ORANGE, fontweight="bold")
        ax.text(xi + bw / 2, v2 + 0.025, f"{v2:.2f}", ha="center", fontsize=7.8, color=C_BLUE, fontweight="bold")
    ax.set_xticks(xm)
    ax.set_xticklabels(metrics, fontsize=8.0)
    ax.set_ylim(0, 1.15)
    ax.set_ylabel("Score / Alignment")
    ax.set_title(r"(c) Gradient alignment vs. attractor formation")
    ax.legend(loc="upper left", fontsize=8.0)

    save_fig(fig, "fig4_observable_ablation_and_stability")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--replot", action="store_true", help="Skip simulations and replot from cached figure_data.npz")
    args = parser.parse_args()

    set_style()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if args.replot and CACHE.exists():
        data = dict(np.load(CACHE))
        print(f"Loaded cached data from {CACHE}", flush=True)
    else:
        data = compute_fig2_data()
        np.savez_compressed(CACHE, **data)
        print(f"Cached figure data to {CACHE}", flush=True)

    plot_fig1()
    plot_fig2(data)
    plot_fig3()
    plot_fig4()
    print(f"\nAll 4 figures ready in {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
