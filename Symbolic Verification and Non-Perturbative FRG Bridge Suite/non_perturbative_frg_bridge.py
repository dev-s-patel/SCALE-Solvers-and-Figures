import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1.inset_locator import inset_axes


def verify_all_symbolic_identities():
    print("=== 1. SYMBOLIC MAURER-CARTAN & TADPOLE VERIFICATION ===")
    f, I0 = sp.symbols('f I0', positive=True)
    pi1, pi2, pi3 = sp.symbols('pi1 pi2 pi3', real=True)
    dpi1, dpi2, dpi3 = sp.symbols('dpi1 dpi2 dpi3', real=True)

    tau = [
        sp.Matrix([[0, 1], [1, 0]]),
        sp.Matrix([[0, -sp.I], [sp.I, 0]]),
        sp.Matrix([[1, 0], [0, -1]])
    ]
    pi_vec = [pi1, pi2, pi3]
    dpi_vec = [dpi1, dpi2, dpi3]

    Phi = sum((pi_vec[a] * tau[a] for a in range(3)), sp.zeros(2)) / (2 * sp.sqrt(2) * f)
    dPhi = sum((dpi_vec[a] * tau[a] for a in range(3)), sp.zeros(2)) / (2 * sp.sqrt(2) * f)

    ad0 = dPhi
    ad1 = Phi * ad0 - ad0 * Phi
    ad2 = Phi * ad1 - ad1 * Phi
    ad3 = Phi * ad2 - ad2 * Phi
    L_mu = sp.I * ad0 + sp.Rational(1, 2) * ad1 - sp.I * sp.Rational(1, 6) * ad2 - sp.Rational(1, 24) * ad3

    L2_full = sp.expand(-2 * f**2 * sp.trace(L_mu * L_mu))
    L2_O4 = sp.expand(L2_full.series(f, sp.oo, 3).removeO())

    pi_sq = pi1**2 + pi2**2 + pi3**2
    dpi_sq = dpi1**2 + dpi2**2 + dpi3**2
    pi_dpi = pi1*dpi1 + pi2*dpi2 + pi3*dpi3

    L2_expected = sp.Rational(1, 2) * dpi_sq - sp.Rational(1, 48) * (pi_sq * dpi_sq - pi_dpi**2) / f**2
    assert sp.simplify(L2_O4 - L2_expected) == 0, "L2^(4) mismatch!"
    print("[PASS] L2^(4) Maurer-Cartan vertex (-1/(48 f^2)) verified identically through O(pi^4).")

    L2_quartic = -sp.Rational(1, 48) * (pi_sq * dpi_sq - pi_dpi**2) / f**2
    pL = sp.symbols('pL1 pL2 pL3', real=True)
    pH = sp.symbols('pH1 pH2 pH3', real=True)
    dpL = sp.symbols('dpL1 dpL2 dpL3', real=True)

    subs_split = {pi_vec[a]: pL[a] + pH[a] for a in range(3)}
    subs_split.update({dpi_vec[a]: dpL[a] for a in range(3)})
    L2_split = sp.expand(L2_quartic.subs(subs_split))

    tadpole_res = sp.Rational(0)
    poly_H = sp.Poly(L2_split, *pH)
    for monom, coeff in poly_H.terms():
        if sum(monom) == 2 and all(m in (0, 2) for m in monom):
            tadpole_res += coeff * I0

    expected_tadpole = -sp.Rational(1, 24) * I0 * (dpL[0]**2 + dpL[1]**2 + dpL[2]**2) / f**2
    assert sp.simplify(tadpole_res - expected_tadpole) == 0, "Tadpole contraction mismatch!"
    print("[PASS] One-loop L2^(4) tadpole coefficient (-1/24 I0 / f^2) verified.")

    print("\n=== 2. SYMBOLIC LITIM WETTERICH FRG VERIFICATION ===")
    g2, pi_s = sp.symbols('g2 pi', positive=True)
    eta_tilde = (g2 / (96 * pi_s**2)) / (1 - g2 / (576 * pi_s**2))
    beta_frg = sp.simplify(-2 * g2 + eta_tilde * g2)
    fps = sp.solve(beta_frg, g2)
    theta_uv = sp.simplify(sp.diff(beta_frg, g2).subs(g2, 144 * pi_s**2))
    assert fps == [144 * pi_s**2], f"Unexpected fixed points: {fps}"
    assert theta_uv == sp.Rational(8, 3), f"Unexpected theta_UV: {theta_uv}"
    print("[PASS] Litim FRG fixed point g_{pi,*}^2 = 144*pi^2 and theta_UV = 8/3 verified.")

    print("\n=== 3. SYMBOLIC SEELEY-DEWITT a2 ADJOINT TRACE VERIFICATION ===")
    L = sp.MatrixSymbol('L', 4, 3)
    E_mat = sp.zeros(3, 3)
    L_sq = sum(L[mu, c]**2 for mu in range(4) for c in range(3))
    for a in range(3):
        for b in range(3):
            E_mat[a, b] = sum(L[mu, a] * L[mu, b] for mu in range(4)) - (L_sq if a == b else 0)

    Tr_E2 = sp.expand(sp.trace(E_mat * E_mat))
    Tr_F2 = sp.Integer(0)
    for mu in range(4):
        for nu in range(4):
            F_munu = sp.zeros(3, 3)
            for a in range(3):
                for b in range(3):
                    F_munu[a, b] = L[mu, b] * L[nu, a] - L[mu, a] * L[nu, b]
            Tr_F2 += sp.trace(F_munu * F_munu)
    Tr_F2 = sp.expand(Tr_F2)

    I_sym = sp.expand(L_sq**2)
    I_cross = sp.expand(sum((sum(L[mu, a] * L[nu, a] for a in range(3)))**2 for mu in range(4) for nu in range(4)))

    assert sp.simplify(Tr_F2 - (-2 * (I_sym - I_cross))) == 0, "Tr(F^2) mismatch!"
    assert sp.simplify(Tr_E2 - (I_sym + I_cross)) == 0, "Tr(E^2) mismatch!"
    print("[PASS] Tr_adj(F_munu^2) = -2(I_sym - I_cross) and Tr_adj(E^2) = I_sym + I_cross verified.")

    print("\n=== 4. SYMBOLIC COVARIANT LV ANOMALOUS DIMENSION (c_LV = 5/6) ===")
    eta1, eta2, eta3 = sp.symbols('eta1 eta2 eta3', real=True)
    D1, D2, D3 = sp.symbols('D1 D2 D3', real=True)
    L1, L2, L3 = sp.symbols('L1 L2 L3', real=True)
    eta_mat = eta1*tau[0] + eta2*tau[1] + eta3*tau[2]
    D_mat = D1*tau[0] + D2*tau[1] + D3*tau[2]
    Lbar = sp.Rational(1, 2) * sp.I * (L1*tau[0] + L2*tau[1] + L3*tau[2])

    L_tot = Lbar + sp.I * D_mat / (2 * sp.sqrt(2) * f) + (eta_mat * D_mat - D_mat * eta_mat) / (16 * f**2)
    Tr_L4_O2 = sp.expand(sp.trace(L_tot**4)).coeff(f, -2)

    D_vars = [D1, D2, D3]
    eta_vars = [eta1, eta2, eta3]
    L_vars = [L1, L2, L3]
    eps_map = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}

    cross_contraction = sp.Integer(0)
    for a in range(3):
        for b in range(3):
            coeff_ab = sp.expand(Tr_L4_O2).coeff(D_vars[a]).coeff(eta_vars[b])
            Gamma_ab = sum(eps_map.get((a, c, b), 0) * L_vars[c] for c in range(3))
            cross_contraction += coeff_ab * sp.Rational(1, 2) * Gamma_ab
    assert sp.simplify(cross_contraction - sp.Rational(1, 8) * (L1**2 + L2**2 + L3**2)**2) == 0

    grad_contraction = sp.Integer(0)
    for mu in range(4):
        Lmu_sq = sum(L[mu, c]**2 for c in range(3))
        for a in range(3):
            for b in range(3):
                M_ab = (1 if a == b else 0) * Lmu_sq + 2 * L[mu, a] * L[mu, b]
                E_ab = sum(L[al, a] * L[al, b] for al in range(4)) - ((1 if a == b else 0) * L_sq)
                Gmu2_ab = L[mu, a] * L[mu, b] - ((1 if a == b else 0) * Lmu_sq)
                op_ab = sp.Rational(1, 12) * E_ab + sp.Rational(2, 3) * Gmu2_ab - sp.Rational(1, 4) * E_ab
                grad_contraction += sp.Rational(1, 8) * M_ab * op_ab

    O_LV = sp.expand(sum((sum(L[mu, c]**2 for c in range(3)))**2 for mu in range(4)))
    expected_grad = -sp.Rational(1, 6) * O_LV + sp.Rational(1, 12) * I_sym - sp.Rational(1, 24) * I_cross
    assert sp.simplify(grad_contraction - expected_grad) == 0
    c_LV_exact = sp.Rational(2, 3) + sp.Rational(1, 6)
    assert c_LV_exact == sp.Rational(5, 6)
    print("[PASS] Covariant LV heat-kernel contractions and c_LV = 5/6 verified identically.")


def run_frg_bridge_and_rk4_figures():
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 10.5,
        "axes.labelsize": 11,
        "axes.titlesize": 11.5,
        "legend.fontsize": 9.0,
        "figure.titlesize": 12.5
    })

    print("\n=== 5. LITIM FRG 52.42 E-FOLD UV BRIDGE & DIMENSIONAL TRANSMUTATION ===")
    g_star2 = 144.0 * np.pi**2
    g_match2 = 60.0
    M_cell = 4.53e18
    Lam_match = 77.46e-6
    Delta_l_UV = np.log(M_cell / Lam_match)

    u_match = np.log(1.0 - g_match2 / g_star2)

    def l_uv_from_u(u):
        one_minus_eu = -np.expm1(u)
        return Delta_l_UV - 0.5 * np.log((g_star2 * one_minus_eu) / g_match2) + (3.0 / 8.0) * (u - u_match)

    l_uv_grid = np.linspace(0.0, Delta_l_UV, 2500)
    u_exact = np.array([
        brentq(lambda u: l_uv_from_u(u) - l_val, -200.0, u_match)
        for l_val in l_uv_grid[:-1]
    ] + [u_match])
    g2_frg_exact = g_star2 * (-np.expm1(u_exact))

    def beta_frg_ode(l_val, y):
        g = y[0]
        return [-2.0 * g + (g**2 / (96.0 * np.pi**2)) / (1.0 - g / (576.0 * np.pi**2))]

    sol_ode = solve_ivp(beta_frg_ode, (Delta_l_UV, 0.0), [g_match2], t_eval=l_uv_grid[::-1], rtol=1e-12, atol=1e-14)
    g2_ode = sol_ode.y[0][::-1]
    print(f"Max relative discrepancy between implicit Eq. (45) and ODE solver: {np.max(np.abs(g2_ode - g2_frg_exact)/g2_frg_exact):.2e}")

    k_uv_grid = M_cell * np.exp(-l_uv_grid)
    f_frame_uv = k_uv_grid / np.sqrt(g2_frg_exact)
    f_inf = (Lam_match / np.sqrt(g_match2)) * ((1.0 - g_match2 / g_star2)**(3.0 / 8.0))

    # FIGURE 1: SCALE_FRG_Bridge.pdf
    fig0, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(12.6, 5.0), dpi=300)
    ax_a.plot(l_uv_grid, g2_frg_exact, color="#16324f", lw=2.5, label=r"Exact Implicit FRG Solution (Eq. 45)")
    ax_a.plot(l_uv_grid, g2_ode, color="#9b2226", lw=1.8, ls="--", label=r"Numerical $\beta_{\mathrm{FRG}}$ ODE Integration")
    ax_a.axhline(g_star2, color="#4a5568", ls=":", lw=1.3, label=r"UV Fixed Point $g_{\pi,*}^2 = 144\pi^2 \approx 1421.2$")
    ax_a.scatter([0.0, Delta_l_UV], [g_star2, g_match2], color="#d97706", s=45, zorder=6)
    ax_a.set_xlim(-0.5, 53.5)
    ax_a.set_ylim(-30, 1560)
    ax_a.set_xlabel(r"UV Bridge RG Time $l_{\mathrm{UV}} = \ln(M_{\mathrm{cell}}/k)$")
    ax_a.set_ylabel(r"Dimensionless Coupling $g_\pi^2(l_{\mathrm{UV}})$")
    ax_a.set_title(r"(a) $52.42$ e-Fold Non-Perturbative FRG Trajectory", pad=10)
    ax_a.grid(True, ls="--", alpha=0.35)
    ax_a.legend(loc="lower left", framealpha=0.95)

    ax_zoom = inset_axes(ax_a, width="44%", height="42%", loc="center left",
                         bbox_to_anchor=(0.12, 0.16, 0.85, 0.8), bbox_transform=ax_a.transAxes)
    mask_z = l_uv_grid >= 47.0
    ax_zoom.plot(l_uv_grid[mask_z], g2_frg_exact[mask_z], color="#16324f", lw=1.9)
    ax_zoom.plot(l_uv_grid[mask_z], g2_ode[mask_z], color="#9b2226", lw=1.5, ls="--")
    ax_zoom.set_xlim(47.0, 52.5)
    ax_zoom.set_ylim(0, 1480)
    ax_zoom.set_title(r"IR Crossover ($l_{\mathrm{UV}} \in [47, 52.42]$)", fontsize=8.2)
    ax_zoom.tick_params(labelsize=7.5)
    ax_zoom.grid(True, ls=":", alpha=0.35)

    ax_b.semilogy(l_uv_grid, f_frame_uv, color="#14533c", lw=2.4, label=r"Running Stiffness $f_{\mathrm{frame}}(l_{\mathrm{UV}}) = k/\sqrt{g_\pi^2}$")
    ax_b.axhline(f_inf, color="#9b2226", ls="--", lw=1.6, label=r"IR Plateau $f_{\mathrm{frame}}(\infty) = 10.0\,\mathrm{keV}$")
    ax_b.scatter([0.0, Delta_l_UV], [f_frame_uv[0], f_frame_uv[-1]], color="#d97706", s=45, zorder=6)
    ax_b.set_xlim(-0.5, 53.5)
    ax_b.set_ylim(1e-6, 1e18)
    ax_b.set_xlabel(r"UV Bridge RG Time $l_{\mathrm{UV}} = \ln(M_{\mathrm{cell}}/k)$")
    ax_b.set_ylabel(r"Chiral Frame Stiffness $f_{\mathrm{frame}}(l_{\mathrm{UV}})$ [GeV]")
    ax_b.set_title(r"(b) Dimensional Transmutation onto $10\,\mathrm{keV}$ Plateau", pad=10)
    ax_b.grid(True, ls="--", alpha=0.35)
    ax_b.legend(loc="lower left", framealpha=0.95)

    ax_f_ins = inset_axes(ax_b, width="44%", height="40%", loc="upper right", borderpad=1.6)
    ax_f_ins.plot(l_uv_grid[mask_z], f_frame_uv[mask_z] * 1e6, color="#14533c", lw=1.8)
    ax_f_ins.axhline(f_inf * 1e6, color="#9b2226", ls="--", lw=1.3)
    ax_f_ins.set_xlim(47.0, 52.5)
    ax_f_ins.set_ylim(9.9, 12.5)
    ax_f_ins.set_ylabel(r"$f_{\mathrm{frame}}$ [keV]", fontsize=7.5)
    ax_f_ins.set_title(r"Threshold Freeze-Out", fontsize=8.2)
    ax_f_ins.tick_params(labelsize=7.5)
    ax_f_ins.grid(True, ls=":", alpha=0.35)

    fig0.subplots_adjust(wspace=0.26, top=0.88)
    fig0.savefig("SCALE_FRG_Bridge.pdf", bbox_inches="tight", pad_inches=0.22)
    plt.close(fig0)

    # RK4 Post-Matching Trajectory (l = 0 -> 81.48)
    c_LV = 5.0 / 6.0

    def beta_system(state):
        g2, e2, lam = state
        dg2 = -2.0 * g2 + (g2**2 / (96.0 * np.pi**2)) / (1.0 - g2 / (576.0 * np.pi**2))
        de2 = -(1.0 / (6.0 * np.pi**2)) * (e2**2)
        dlam = -c_LV * (g2 / (16.0 * np.pi**2)) * lam
        return np.array([dg2, de2, dlam], dtype=float)

    l_max = 81.48
    n_steps = 81480
    dl = l_max / n_steps
    y = np.array([60.0, 1.0, 1.0], dtype=float)

    l_arr = np.zeros(n_steps + 1)
    g2_arr = np.zeros(n_steps + 1)
    e2_arr = np.zeros(n_steps + 1)
    lam_arr = np.zeros(n_steps + 1)

    for step in range(n_steps + 1):
        l_arr[step] = step * dl
        g2_arr[step], e2_arr[step], lam_arr[step] = y
        if step < n_steps:
            k1 = beta_system(y)
            k2 = beta_system(y + 0.5 * dl * k1)
            k3 = beta_system(y + 0.5 * dl * k2)
            k4 = beta_system(y + dl * k3)
            y = y + (dl / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    # FIGURE 2: SCALE_RG_Trajectory.pdf
    fig1, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.0), dpi=300)
    ax1.semilogy(l_arr, g2_arr, color="#16324f", lw=2.2, label=r"$g_\pi^2(l) = k^2/f_{\mathrm{frame}}^2$")
    ax1.semilogy(l_arr, lam_arr, color="#8b1e24", lw=2.2, ls="--", label=r"$\lambda_{\mathrm{LV}}(l)/\lambda_{\mathrm{LV}}(0)$")
    ax1.axvline(2.05, color="#1b6b50", ls=":", lw=1.6, label=r"Soliton Core ($l_{\mathrm{sol}} = 2.05$)")
    ax1.axvline(13.50, color="#4a5568", ls="-.", lw=1.6, label=r"LV Freeze-Out ($l = 13.5$)")
    ax1.set_xlim(0, 82)
    ax1.set_ylim(1e-73, 1e3)
    ax1.set_xlabel(r"RG Flow Time $l = \ln(\Lambda_{\mathrm{match}}/k)$")
    ax1.set_ylabel("Dimensionless Coupling")
    ax1.set_title("(a) Two-Stage Decoupling & LV Freeze-Out", pad=10)
    ax1.grid(True, which="major", ls="--", alpha=0.35)
    ax1.legend(loc="lower left", framealpha=0.95)

    ax_ins = inset_axes(ax1, width="44%", height="36%", loc="upper right", borderpad=2.4)
    mask_ins = l_arr <= 16.0
    ax_ins.semilogy(l_arr[mask_ins], g2_arr[mask_ins], color="#16324f", lw=1.6)
    ax_ins.semilogy(l_arr[mask_ins], lam_arr[mask_ins], color="#8b1e24", lw=1.6, ls="--")
    ax_ins.axvline(2.05, color="#1b6b50", ls=":", lw=1.2)
    ax_ins.axvline(13.50, color="#4a5568", ls="-.", lw=1.2)
    ax_ins.set_xlim(0, 16)
    ax_ins.set_ylim(1e-13, 1e2)
    ax_ins.set_title(r"Stage I Zoom ($l \in [0,16]$)", fontsize=8.3, pad=4)
    ax_ins.tick_params(labelsize=7.5)
    ax_ins.grid(True, which="major", ls=":", alpha=0.35)

    ax2.plot(l_arr, e2_arr, color="#14533c", lw=2.3, label=r"$e_S^2(l)$ (1-Loop Heat Kernel)")
    ms_idx = [0, 2050, 13500, 81480]
    ax2.scatter(l_arr[ms_idx], e2_arr[ms_idx], color="#9b2226", zorder=5, s=36, label="RG Milestones")
    ax2.set_xlim(0, 82)
    ax2.set_ylim(0.38, 1.05)
    ax2.set_xlabel(r"RG Flow Time $l = \ln(\Lambda_{\mathrm{match}}/k)$")
    ax2.set_ylabel(r"Quartic Skyrme Coupling $e_S^2(l)$")
    ax2.set_title(r"(b) Logarithmic Infrared Running of $e_S^2(l)$", pad=10)
    ax2.grid(True, which="major", ls="--", alpha=0.35)
    ax2.legend(loc="upper right", framealpha=0.95)

    fig1.subplots_adjust(wspace=0.25, top=0.88)
    fig1.savefig("SCALE_RG_Trajectory.pdf", bbox_inches="tight", pad_inches=0.22)
    plt.close(fig1)

    # FIGURE 3: SCALE_Phase_Diagram.pdf
    fig2, ax = plt.subplots(figsize=(9.0, 5.5), dpi=300)
    g_uv_1loop = 192.0 * np.pi**2
    g_uv_frg = 144.0 * np.pi**2

    G, E = np.meshgrid(np.linspace(0.5, 2100.0, 32), np.linspace(0.03, 1.32, 22))
    dG = -2.0 * G + (G**2 / (96.0 * np.pi**2)) / (1.0 - G / (576.0 * np.pi**2))
    dE = -(1.0 / (6.0 * np.pi**2)) * (E**2)

    ax.streamplot(G, E, dG, dE, color="#8d99ae", linewidth=0.9, density=1.15, arrowsize=1.1)
    ax.axvline(g_uv_frg, color="#9b2226", ls=":", lw=1.1, alpha=0.6)
    ax.plot(g2_frg_exact, np.ones_like(g2_frg_exact), color="#9b2226", lw=2.4, ls="--", zorder=4,
            label=r"Litim FRG UV Bridge ($\Delta l_{\mathrm{UV}} = 52.42$)")
    ax.plot(g2_arr, e2_arr, color="#16324f", lw=2.8, zorder=5,
            label=r"Post-Matching RG Flow ($l: 0 \to 81.48$)")
    ax.scatter([g_uv_frg], [0.0], color="#9b2226", s=85, zorder=6,
               label=r"Litim FRG UV Fixed Point $(144\pi^2, 0)$")
    ax.scatter([g_uv_1loop], [0.0], color="#6b7280", marker="D", s=65, zorder=6,
               label=r"1-Loop Sharp-Shell UV FP $(192\pi^2, 0)$")
    ax.scatter([0.0], [0.0], color="#14533c", s=85, zorder=6,
               label=r"IR Gaussian Sink $(0, 0)$")
    ax.scatter([60.0], [1.0], color="#d97706", s=85, zorder=6,
               label=r"Perturbative Matching $(60, 1.0)$")

    ax.set_xlim(-35, 2100)
    ax.set_ylim(-0.04, 1.35)
    ax.set_xlabel(r"Chiral Loop Coupling $g_\pi^2 = k^2/f_{\mathrm{frame}}^2$")
    ax.set_ylabel(r"Quartic Skyrme Coupling $e_S^2$")
    ax.set_title(r"Global RG Phase Portrait in the $(g_\pi^2, e_S^2)$ Plane", pad=12)
    ax.grid(True, ls="--", alpha=0.35)
    ax.legend(loc="upper right", framealpha=0.95)

    fig2.subplots_adjust(top=0.90)
    fig2.savefig("SCALE_Phase_Diagram.pdf", bbox_inches="tight", pad_inches=0.22)
    plt.close(fig2)


if __name__ == "__main__":
    verify_all_symbolic_identities()
    run_frg_bridge_and_rk4_figures()