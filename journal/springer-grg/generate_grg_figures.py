#!/usr/bin/env python3
"""Generate 600-DPI PNG and vector PDF figures for the Springer GRG manuscript."""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from recursive_horizons.nsc_atlas_offset_generator import (
    nonlocal_to_local_atlas_readout,
    unified_least_resistance_cycle,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
FIG_DIR = Path(__file__).resolve().parent / "figures"


def save_both(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / f"{stem}.png"
    pdf_path = FIG_DIR / f"{stem}.pdf"
    fig.savefig(png_path, dpi=600, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {png_path.relative_to(REPO_ROOT)} (600 DPI) and {pdf_path.relative_to(REPO_ROOT)}")


def variational_shares(chi_hat: float) -> tuple[float, float, float, float, float]:
    """Return (theta_star, D, M, B, V) at rescaled compression depth chi_hat."""
    ex = math.exp(chi_hat)
    emx = math.exp(-chi_hat)
    u = (math.sqrt(16.0 * ex * ex + 17.0) - 3.0) / (4.0 * ex)
    th = u * u
    e_tot = 4.0 * (th ** 1.5) + 2.0 * (1.0 - th) * emx + 2.0 * ((1.0 - th) ** 2) * ex
    d_share = 3.0 * (th ** 1.5) / e_tot
    b_share = 2.0 * (1.0 - th) * emx / e_tot
    m_share = (th ** 1.5) / e_tot + b_share
    v_share = 2.0 * ((1.0 - th) ** 2) * ex / e_tot
    return th, d_share, m_share, b_share, v_share


def build_fig1_bounce_geometry() -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.55))
    fig.patch.set_facecolor("#ffffff")

    # Panel (a): Signed radial extension vs. unsigned cusp at Sigma_0
    ax = axes[0]
    phase = np.linspace(0.0, 2.0 * np.pi, 500)
    u = phase / np.pi
    r_signed = np.cos(phase)
    r_unsigned = np.abs(r_signed)
    det_f = r_signed ** 3

    ax.plot(u, r_signed, color="#1f4e79", lw=2.3, label=r"Signed coordinate $R(\tau)/R_0 = \cos(\omega\tau)$")
    ax.plot(u, r_unsigned, color="#b83b2a", lw=1.9, ls="--", label=r"Unsigned radius $r(\tau)/R_0 = |R(\tau)|/R_0$")
    ax.plot(u, det_f, color="#1b7866", lw=1.8, ls=":", label=r"Orientation Jacobian $\det F = (R/R_0)^3$")
    ax.axhline(0.0, color="#444444", lw=0.9)
    ax.scatter([0.5, 1.5], [0.0, 0.0], color="#b83b2a", s=42, zorder=5)
    ax.annotate(
        r"Throat $\Sigma_0$: $\Delta\dot{R}=0$" + "\n" + r"(unsigned cusp $\Delta\dot{r}=+2R_0\omega$)",
        xy=(0.5, 0.0),
        xytext=(0.06, -0.84),
        arrowprops=dict(arrowstyle="->", color="#222222", lw=1.0),
        fontsize=8.1,
        bbox=dict(boxstyle="round,pad=0.22", fc="#ffffff", ec="#cccccc", alpha=0.92),
    )
    ax.annotate(
        r"Two crossings: $\mathcal{P}^2 = (-I_3)^2 = +I_3$",
        xy=(1.5, 0.0),
        xytext=(1.01, 0.80),
        arrowprops=dict(arrowstyle="->", color="#1b7866", lw=1.0),
        fontsize=8.0,
        color="#1b7866",
        bbox=dict(boxstyle="round,pad=0.20", fc="#ffffff", ec="none", alpha=0.90),
    )
    ax.set_xlim(0.0, 2.0)
    ax.set_ylim(-1.22, 1.48)
    ax.set_xlabel(r"Normalized phase $\omega\tau / \pi$", fontsize=9.5)
    ax.set_ylabel("Normalized radius / Jacobian", fontsize=9.5)
    ax.set_title(r"(a) Orientation-reversing extension across $\Sigma_0$", fontsize=10.1, fontweight="bold")
    ax.grid(True, alpha=0.26)
    ax.legend(fontsize=7.6, loc="upper left", framealpha=0.92)

    # Panel (b): Dimensionally homogeneous ultrastatic bounce throat (L_0 = R_core)
    ax = axes[1]
    x = np.linspace(-4.0, 4.0, 500)
    denom2 = 3.0 * ((x ** 2 + 1.0) ** 2)
    m_rad = 1.0 / (1.0 + (x ** 2) / 3.0)
    g_tt = -(3.0 * (x ** 4) + 4.0 * (x ** 2) + 3.0) / denom2
    g_rr = ((x ** 4) - 3.0) / denom2
    g_thth = ((x ** 4) + 2.0 * (x ** 2) + 3.0) / denom2
    nec_rad = g_tt + g_rr

    ax.plot(x, m_rad, color="#6c3483", lw=1.9, ls="-.", label=r"Radial factor $M(R) = (1 + R^2/3L_0^2)^{-1}$")
    ax.plot(x, g_tt, color="#1f4e79", lw=2.2, label=r"$R_{\mathrm{core}}^2 G_{\hat{\tau}\hat{\tau}}(R)$")
    ax.plot(x, g_rr, color="#b83b2a", lw=2.1, ls="--", label=r"$R_{\mathrm{core}}^2 G_{\hat{R}\hat{R}}(R)$")
    ax.plot(x, g_thth, color="#1b7866", lw=2.1, label=r"$R_{\mathrm{core}}^2 G_{\hat{\theta}\hat{\theta}}(R)$")
    ax.plot(x, nec_rad, color="#8e2949", lw=1.6, ls=":", label=r"Radial NEC $R_{\mathrm{core}}^2(G_{\hat{\tau}\hat{\tau}}+G_{\hat{R}\hat{R}}) < 0$")
    ax.axhline(0.0, color="#444444", lw=0.9)
    ax.axvline(0.0, color="#777777", lw=0.9, ls=":")
    ax.annotate(
        r"$R_{\mathrm{core}} = \ell_P/2$: $R_4(0) = -8/\ell_P^2$," + "\n" + r"$\mathcal{K}(0) = 192/\ell_P^4$ ($L_0 = R_{\mathrm{core}}$ shown)",
        xy=(0.0, -2.0),
        xytext=(-3.82, -1.86),
        arrowprops=dict(arrowstyle="->", color="#8e2949", lw=0.95),
        fontsize=7.7,
        bbox=dict(boxstyle="round,pad=0.22", fc="#ffffff", ec="#cccccc", alpha=0.93),
    )
    ax.set_xlim(-4.0, 4.0)
    ax.set_ylim(-2.18, 1.58)
    ax.set_xlabel(r"Dimensionless signed radius $R / R_{\mathrm{core}}$", fontsize=9.5)
    ax.set_ylabel("Dimensionless metric / Einstein components", fontsize=9.5)
    ax.set_title(r"(b) Analytic throat curvature across $R \in (-\infty,\infty)$", fontsize=10.1, fontweight="bold")
    ax.grid(True, alpha=0.26)
    ax.legend(fontsize=7.2, loc="upper right", framealpha=0.93)

    plt.tight_layout()
    save_both(fig, "fig1-bounce-and-geometry")


def build_fig2_variational_budget() -> None:
    atlas = nonlocal_to_local_atlas_readout()
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.6))
    fig.patch.set_facecolor("#ffffff")

    # Panel (a): 5-variable variational minimum vs. rescaled compression chi_hat
    ax = axes[0]
    chis = np.linspace(0.0, 3.6, 300)
    rows = [unified_least_resistance_cycle(float(c)) for c in chis]
    v_plus = [r["plus_infall"]["parcel_volume"] for r in rows]
    f_minus = [r["derived_cooker_takeover"]["minus_volume_fraction"] for r in rows]
    theta_star = [variational_shares(float(c))[0] for c in chis]
    aspect_scaled = [0.05 * r["plus_infall"]["filament_aspect_ratio"] for r in rows]
    chi_spag = 0.5 * math.log(2.0)

    ax.plot(chis, v_plus, color="#1f4e79", lw=2.2, label=r"Rescaled infall volume $\hat{V}_+^\star(\hat{\chi})$")
    ax.plot(chis, theta_star, color="#6c3483", lw=2.0, ls="--", label=r"Transferred winding fraction $\theta^\star(\hat{\chi})$")
    ax.plot(chis, f_minus, color="#1b7866", lw=2.2, label=r"Interior volume share $\hat{V}_-^\star/(\hat{V}_+^\star+\hat{V}_-^\star)$")
    ax.plot(chis, aspect_scaled, color="#c86419", lw=1.9, ls="-.", label=r"Infall aspect ratio $0.05\times(\hat{\lambda}_3^\star/e^{-\hat{\chi}})$")
    ax.axvline(chi_spag, color="#8e2949", lw=1.1, ls=":")
    ax.annotate(
        f"Prolate filament onset\n$\\hat{{\\chi}}_{{\\mathrm{{spag}}}}=\\frac{{1}}{{2}}\\ln 2={chi_spag:.4f}$ ($\\theta^\\star=1/2$)",
        xy=(chi_spag, 0.5),
        xytext=(0.56, 0.23),
        arrowprops=dict(arrowstyle="->", color="#8e2949", lw=1.0),
        fontsize=7.9,
        color="#8e2949",
        bbox=dict(boxstyle="round,pad=0.22", fc="#ffffff", ec="#e0c8d0", alpha=0.94),
    )
    ax.set_xlim(0.0, 3.6)
    ax.set_ylim(0.0, 1.13)
    ax.set_xlabel(r"Rescaled compression depth $\hat{\chi} = \chi - \frac{1}{4}\ln(PV_0/m_0)$", fontsize=9.3)
    ax.set_ylabel("Equilibrium fraction / scaled ratio", fontsize=9.5)
    ax.set_title(r"(a) Five-variable variational minimum of $E = Q_{\mathrm{stretch}} + PV$", fontsize=10.0, fontweight="bold")
    ax.grid(True, alpha=0.26)
    ax.legend(fontsize=7.4, loc="upper left", framealpha=0.92)

    # Panel (b): Exact variational shares along 9 D V B = 4 (V + B/2)^3
    ax = axes[1]
    chis_c = np.linspace(0.0, 4.2, 280)
    s_rows = [variational_shares(float(c)) for c in chis_c]
    d_pct = [100.0 * r[1] for r in s_rows]
    m_pct = [100.0 * r[2] for r in s_rows]
    v_pct = [100.0 * r[4] for r in s_rows]
    dm_comb = [100.0 * (r[1] + r[2]) for r in s_rows]

    chi_star = atlas["two_valve_fixed_point"]["chi_star"]
    chi_dyn = 3.0 * math.log(1.2 + 2.0 ** (2.0 / 3.0))
    _, d_st, m_st, _, v_st = variational_shares(chi_star)

    ax.plot(chis_c, dm_comb, color="#122033", lw=1.9, ls="--", label=r"Interior + radial share $D + M = 1 - V$")
    ax.plot(chis_c, d_pct, color="#1f4e79", lw=2.3, label=r"Interior stretch share $D = E_{\mathrm{stretch},-}^\star/E^\star$")
    ax.plot(chis_c, m_pct, color="#1b7866", lw=2.2, label=r"Cavity + radial-infall share $M = D/3 + B$")
    ax.plot(chis_c, v_pct, color="#c86419", lw=2.2, label=r"Transverse filament share $V = E_{\mathrm{trans},+}^\star/E^\star$")
    ax.axvspan(3.0, chi_dyn, color="#8e2949", alpha=0.16, label=r"3-axis cascade window $\hat{\chi} \in [3, 3.075]$")
    ax.axvline(3.0, color="#8e2949", lw=1.0, ls=":")
    ax.scatter([chi_star] * 3, [100.0 * d_st, 100.0 * m_st, 100.0 * v_st], color="#8e2949", s=32, zorder=5)
    ax.annotate(
        f"$V(\\hat{{\\chi}}_\\star) = e^{{-3}} = 4.98\\%$\n($D = 71.14\\%$, $M = 23.88\\%$)",
        xy=(chi_star, 100.0 * d_st),
        xytext=(1.72, 82.0),
        arrowprops=dict(arrowstyle="->", color="#8e2949", lw=1.0),
        fontsize=7.8,
        color="#8e2949",
        bbox=dict(boxstyle="round,pad=0.22", fc="#ffffff", ec="#e0c8d0", alpha=0.94),
    )
    ax.set_xlim(0.0, 4.2)
    ax.set_ylim(0.0, 108.0)
    ax.set_xlabel(r"Rescaled compression depth $\hat{\chi} = \chi - \frac{1}{4}\ln(PV_0/m_0)$", fontsize=9.3)
    ax.set_ylabel("Variational energy share (%)", fontsize=9.5)
    ax.set_title(r"(b) Scale-free cubic locus $9DVB = 4(V + B/2)^3$", fontsize=10.0, fontweight="bold")
    ax.grid(True, alpha=0.26)
    ax.legend(fontsize=7.0, loc="lower right", bbox_to_anchor=(0.985, 0.255), framealpha=0.94)

    plt.tight_layout()
    save_both(fig, "fig2-variational-budget-surface")


def build_fig3_neck_cascade_and_invariants() -> None:
    daughter_data = json.loads((REPO_ROOT / "results/summaries/nsc-inherited-daughter-v1.json").read_text(encoding="utf-8"))
    atlas = nonlocal_to_local_atlas_readout()
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.2))
    fig.patch.set_facecolor("#ffffff")

    # Panel (a): Whole-exterior characteristic cubic p^3 - 3p - 3 = 0
    ax = axes[0, 0]
    p_vals = np.linspace(-2.1, 2.6, 400)
    poly = p_vals ** 3 - 3.0 * p_vals - 3.0
    phi_gold = 0.5 * (1.0 + math.sqrt(5.0))
    p_plus = (phi_gold ** (2.0 / 3.0)) + (phi_gold ** (-2.0 / 3.0))

    ax.plot(p_vals, poly, color="#1f4e79", lw=2.3, label=r"$P(p) = p^3 - 3p - 3$")
    ax.axhline(0.0, color="#444444", lw=1.0)
    ax.axvline(p_plus, color="#b83b2a", lw=1.2, ls="--")
    ax.scatter([p_plus], [0.0], color="#b83b2a", s=50, zorder=5)
    ax.annotate(
        f"Unique unstable root\n$p_+ = \\varphi^{{2/3}} + \\varphi^{{-2/3}} = {p_plus:.6f}$",
        xy=(p_plus, 0.0),
        xytext=(-1.85, 4.2),
        arrowprops=dict(arrowstyle="->", color="#b83b2a", lw=1.0),
        fontsize=8.2,
        color="#b83b2a",
        bbox=dict(boxstyle="round,pad=0.24", fc="#ffffff", ec="#e6b8b0", alpha=0.94),
    )
    ax.set_xlim(-2.1, 2.6)
    ax.set_ylim(-6.5, 8.5)
    ax.set_xlabel(r"Dimensionless Laplace growth exponent $p$", fontsize=9.3)
    ax.set_ylabel(r"Boundary release residual $P(p)$", fontsize=9.3)
    ax.set_title(r"(a) Whole-exterior quadrupole neck onset $p^3 - 3p - 3 = 0$", fontsize=10.0, fontweight="bold")
    ax.grid(True, alpha=0.26)
    ax.legend(fontsize=8.0, loc="lower right")

    # Panel (b): Sequential 3-axis harmonic cascade (1 -> 2 -> 4 -> 8 lobes)
    ax = axes[0, 1]
    four_path = daughter_data["four_center_path"]
    b_sep = [row["daughter_half_separation"] for row in four_path]
    e_rel = [row["relaxed_energy_over_original"] for row in four_path]
    avail = [row["available_energy_fraction"] for row in four_path]

    ax.plot(b_sep, e_rel, "o-", color="#1f4e79", lw=2.2, markersize=5.5, label=r"Relaxed energy $E_{\mathrm{rel}}(b)/E_0$")
    ax.plot(b_sep, avail, "s--", color="#1b7866", lw=2.0, markersize=5.0, label=r"Released cascade fraction $1 - E_{\mathrm{rel}}/E_0$")
    ax.axvline(0.6274604, color="#8e2949", lw=1.2, ls=":", label=r"Transverse neck pinch $b/R = 0.6275$")
    ax.annotate(
        r"Laplace trace $\sum_k \partial_{\zeta_k} v = 0$:" + "\n"
        + r"$\mathbf{e}_z\to\mathbf{e}_x$ ratio $-1/2$" + "\n"
        + r"$\mathbf{e}_x\to\mathbf{e}_y$ ratio $-2$ ($O_h$ stop: $0$)",
        xy=(0.6275, 0.7446),
        xytext=(0.03, 0.43),
        arrowprops=dict(arrowstyle="->", color="#8e2949", lw=1.0),
        fontsize=7.8,
        color="#122033",
        bbox=dict(boxstyle="round,pad=0.24", fc="#ffffff", ec="#cccccc", alpha=0.94),
    )
    ax.set_xlim(-0.03, 1.05)
    ax.set_ylim(0.10, 0.92)
    ax.set_xlabel(r"Transverse daughter half-separation $b / R$", fontsize=9.3)
    ax.set_ylabel("Normalized energy fraction", fontsize=9.3)
    ax.set_title(r"(b) Three-axis orthogonal cascade ($\mathbf{e}_z \to \mathbf{e}_x \to \mathbf{e}_y$)", fontsize=10.0, fontweight="bold")
    ax.grid(True, alpha=0.26)
    ax.legend(fontsize=7.6, loc="center right")

    # Panel (c): Pure algebraic projection D(V) along 9 D V B = 4 (V + B/2)^3
    ax = axes[1, 0]
    chis_d = np.linspace(0.5 * math.log(2.0), 5.2, 300)
    d_rows = [variational_shares(float(c)) for c in chis_d]
    v_arr = np.array([100.0 * r[4] for r in d_rows])
    d_arr = np.array([100.0 * r[1] for r in d_rows])

    _, d3, _, _, v3 = variational_shares(3.0)
    chi_star = atlas["two_valve_fixed_point"]["chi_star"]
    _, dst, _, _, vst = variational_shares(chi_star)
    v_tan = np.linspace(0.8, 12.5, 80)
    d_tan = 100.0 * d3 - 0.805654 * (v_tan - 100.0 * v3)

    ax.plot(v_arr, d_arr, color="#1f4e79", lw=2.4, label=r"Exact cubic branch $D(V)$ ($\hat{\chi} \geq \frac{1}{2}\ln 2$)")
    ax.plot(v_tan, d_tan, color="#b83b2a", lw=1.7, ls="--", label=r"Tangent at $\hat{\chi}=3$: $dD/dV = -0.8057$")
    ax.scatter([25.0], [37.5], color="#6c3483", s=46, zorder=5, label=r"Filament onset $\hat{\chi}_{\mathrm{spag}}$: $(25\%, 37.5\%)$")
    ax.scatter([100.0 * v3, 100.0 * vst], [100.0 * d3, 100.0 * dst], color="#8e2949", s=44, zorder=6)
    ax.scatter([0.0], [75.0], color="#1b7866", marker="D", s=44, zorder=5, label=r"Asymptote $\hat{\chi}\to\infty$: $(0\%, 75\%)$")
    ax.annotate(
        r"Cascade window $\hat{\chi}\in[3, 3.075]$" + "\n" + r"$V \in [4.94\%, 5.30\%]$, $D \in [70.88\%, 71.18\%]$",
        xy=(100.0 * vst, 100.0 * dst),
        xytext=(6.6, 58.0),
        arrowprops=dict(arrowstyle="->", color="#8e2949", lw=1.0),
        fontsize=7.7,
        color="#8e2949",
        bbox=dict(boxstyle="round,pad=0.22", fc="#ffffff", ec="#e0c8d0", alpha=0.94),
    )
    ax.set_xlim(-0.8, 26.8)
    ax.set_ylim(34.5, 78.0)
    ax.set_xlabel(r"Transverse filament share $V$ (%)", fontsize=9.3)
    ax.set_ylabel(r"Interior stretch share $D$ (%)", fontsize=9.3)
    ax.set_title(r"(c) Algebraic projection $D(V)$ & tangent drift slope", fontsize=10.0, fontweight="bold")
    ax.grid(True, alpha=0.26)
    ax.legend(fontsize=7.3, loc="lower left")

    # Panel (d): Convergence of the three cascade termination invariants near chi_hat = 3
    ax = axes[1, 1]
    chis_z = np.linspace(2.86, 3.18, 240)
    v_zoom = [100.0 * variational_shares(float(c))[4] for c in chis_z]
    chi_dyn = 3.0 * math.log(1.2 + 2.0 ** (2.0 / 3.0))
    _, _, _, _, v_dyn = variational_shares(chi_dyn)

    ax.plot(chis_z, v_zoom, color="#1f4e79", lw=2.4, label=r"Transverse filament share $V(\hat{\chi})$")
    ax.axhline(100.0 * math.exp(-3.0), color="#1b7866", lw=1.3, ls="--", label=r"Triad volume floor $e^{-3} = 4.9787\%$")
    ax.axvspan(3.0, chi_dyn, color="#8e2949", alpha=0.14)

    pts = [
        (3.0, 100.0 * v3, "#6c3483", r"$\hat{\chi}_{\mathrm{freeze}} = 3$" + f"\n($V = {100.0*v3:.3f}\\%$)", (2.875, 5.62)),
        (chi_star, 100.0 * vst, "#1b7866", r"$\hat{\chi}_\star = 3.0670$" + f"\n($V = e^{{-3}} = {100.0*vst:.3f}\\%$)", (2.885, 4.58)),
        (chi_dyn, 100.0 * v_dyn, "#b83b2a", r"$\hat{\chi}_{\mathrm{dyn}} = 3.0753$" + f"\n($V = {100.0*v_dyn:.3f}\\%$)", (3.065, 5.48)),
    ]
    for cx, vy, col, txt, xy_t in pts:
        ax.axvline(cx, color=col, lw=1.0, ls=":")
        ax.scatter([cx], [vy], color=col, s=48, zorder=6)
        ax.annotate(
            txt,
            xy=(cx, vy),
            xytext=xy_t,
            arrowprops=dict(arrowstyle="->", color=col, lw=0.95),
            fontsize=7.6,
            color=col,
            bbox=dict(boxstyle="round,pad=0.20", fc="#ffffff", ec="#dddddd", alpha=0.94),
        )

    ax.set_xlim(2.86, 3.18)
    ax.set_ylim(4.35, 6.05)
    ax.set_xlabel(r"Rescaled compression depth $\hat{\chi}$", fontsize=9.3)
    ax.set_ylabel(r"Transverse filament share $V(\hat{\chi})$ (%)", fontsize=9.3)
    ax.set_title(r"(d) Three-axis cascade termination window ($\Delta\hat{\chi} = 0.0753$)", fontsize=10.0, fontweight="bold")
    ax.grid(True, alpha=0.26)
    ax.legend(fontsize=7.5, loc="lower right")

    plt.tight_layout()
    save_both(fig, "fig3-neck-cubic-and-cascade")


def main() -> None:
    build_fig1_bounce_geometry()
    build_fig2_variational_budget()
    build_fig3_neck_cascade_and_invariants()


if __name__ == "__main__":
    main()
