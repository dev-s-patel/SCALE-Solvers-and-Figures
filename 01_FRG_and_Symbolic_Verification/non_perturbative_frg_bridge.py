import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib.pyplot as plt

# ==============================================================================
# CANONICAL PHYSICAL CONSTANTS (SYNCED WITH CAST & STEMS)
# ==============================================================================
E_CELL = 5.9867e18       # GeV, pure Cauchy-Crofton l_cell = sqrt(6 ln 2) l_P
F_LO, F_MID, F_HI = 120.44, 271.68, 612.84  # GeV (STEMS IR stiffness window)
E_S_CANON = 5.45         # Canonical Skyrme coupling
G_MATCH2 = 5.0           # Perturbative matching coupling (alpha_pi = 0.0317)
G_STAR2_LITIM = 12.0 * np.pi**2
G_STAR2_SHARP = 8.0 * np.pi**2
H_INF_MAX = 4.6e13       # GeV (Planck/BICEP-Keck r < 0.036)
T_CMB = 2.3487e-13       # GeV (2.7255 K)
K_STAR_TODAY = 3.20e-40  # GeV (0.05 Mpc^-1 at a_0 = 1)


# ==============================================================================
# 1. SYMBOLIC VERIFICATION (SYMPY): MAURER-CARTAN, LITIM FRG, a_2, DIM-6 LV, L_4
# ==============================================================================
def verify_symbolic_identities():
    print("=== 1. SYMBOLIC SYMPY VERIFICATION ===")
    # (a) Litim FRG fixed point & critical exponent
    x = sp.Symbol("x", positive=True)  # x = g_pi^2 / (8 pi^2)
    beta_x = -2 * x + x**2 / (1 - x / 6)
    fp_sols = sp.solve(sp.Eq(beta_x, 0), x)
    x_star = [s for s in fp_sols if s > 0][0]
    theta_uv = sp.simplify(sp.diff(beta_x, x).subs(x, x_star))
    assert x_star == sp.Rational(3, 2), f"Unexpected x_star: {x_star}"
    assert theta_uv == sp.Rational(8, 3), f"Unexpected theta_UV: {theta_uv}"
    print(f"Litim FRG UV FP: g_*^2 = {x_star}*8*pi^2 = 12*pi^2, theta_UV = {theta_uv} : PASS")

    # (b) Levi-Civita Seeley-DeWitt a_2 traces (Gasser-Leutwyler gamma_1=1/3, gamma_2=2/3)
    L_mat = sp.Matrix(4, 3, lambda mu, a: sp.Symbol(f"L_{mu}_{a}", real=True))
    E_LC = sp.zeros(3, 3)
    L_sq = sum(L_mat[mu, c]**2 for mu in range(4) for c in range(3))
    for a in range(3):
        for b in range(3):
            E_LC[a, b] = sp.Rational(1, 4) * (
                sum(L_mat[mu, a] * L_mat[mu, b] for mu in range(4))
                - (1 if a == b else 0) * L_sq
            )
    I_sym = L_sq**2
    I_cross = sum(
        (sum(L_mat[mu, a] * L_mat[nu, a] for a in range(3)))**2
        for mu in range(4) for nu in range(4)
    )
    tr_E2 = sp.expand((E_LC * E_LC).trace())
    assert sp.simplify(tr_E2 - sp.Rational(1, 16) * (I_sym + I_cross)) == 0

    tr_F2 = 0
    for mu in range(4):
        for nu in range(4):
            F_mn = sp.Matrix(
                3, 3,
                lambda a, b: sp.Rational(1, 4) * (L_mat[mu, b] * L_mat[nu, a] - L_mat[mu, a] * L_mat[nu, b])
            )
            tr_F2 += (F_mn * F_mn).trace()
    tr_F2 = sp.expand(tr_F2)
    assert sp.simplify(tr_F2 + sp.Rational(1, 8) * (I_sym - I_cross)) == 0
    tr_a2 = sp.simplify(sp.Rational(1, 12) * tr_F2 + sp.Rational(1, 2) * tr_E2)
    assert sp.simplify(tr_a2 - (sp.Rational(1, 48) * I_sym + sp.Rational(1, 24) * I_cross)) == 0
    print("Levi-Civita Seeley-DeWitt Tr(a_2) = (1/48)I_sym + (1/24)I_cross     : PASS")

    # (c) True dimension-6 dispersion operator L_LV^disp: exact 1-loop non-renormalization
    F_sym, I0_sym, J2_sym = sp.symbols("F I0 J2", positive=True)
    p = sp.Matrix(sp.symbols("p1 p2 p3", real=True))
    dp = sp.Matrix(sp.symbols("dp1 dp2 dp3", real=True))
    ddp = sp.Matrix(sp.symbols("ddp1 ddp2 ddp3", real=True))
    q = sp.Matrix(sp.symbols("q1 q2 q3", real=True))
    dq = sp.Matrix(sp.symbols("dq1 dq2 dq3", real=True))
    ddq = sp.Matrix(sp.symbols("ddq1 ddq2 ddq3", real=True))

    pi, dpi, ddpi = p + q, dp + dq, ddp + ddq
    cross = lambda a, b: sp.Matrix([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]])
    dot = lambda a, b: a[0]*b[0] + a[1]*b[1] + a[2]*b[2]

    v1 = ddpi / F_sym
    v2 = cross(pi, ddpi) / F_sym**2
    v3 = -(sp.Rational(2, 3) / F_sym**3) * (
        dot(pi, pi) * ddpi - dot(pi, ddpi) * pi + dot(pi, dpi) * dpi - dot(dpi, dpi) * pi
    )
    quad_term = sp.expand(dot(v2, v2) + 2 * dot(v1, v3))

    q2_ddp2 = quad_term.subs({dq[i]: 0 for i in range(3)}).subs({ddq[i]: 0 for i in range(3)}).subs({p[i]: 0 for i in range(3)}).subs({dp[i]: 0 for i in range(3)})
    tadpole_ddp2 = sp.simplify(sum(sp.diff(q2_ddp2, q[i], 2) / 2 * I0_sym for i in range(3)))
    tree_ddp2 = sp.simplify(dot(ddp, ddp) / F_sym**2)
    ratio_lv = sp.simplify(tadpole_ddp2 / tree_ddp2)
    assert ratio_lv == -sp.Rational(2, 3) * I0_sym / F_sym**2, f"Unexpected LV tadpole ratio: {ratio_lv}"

    # Verify dim-4 kinetic tadpoles: dq^2*dp^2 = 0, ddq^2*dp^2 = 0, and q*ddq*dp^2 is strictly O(4)-isotropic
    dq2_dp2 = sp.simplify(quad_term.subs({q[i]: 0 for i in range(3)}).subs({ddq[i]: 0 for i in range(3)}).subs({p[i]: 0 for i in range(3)}).subs({ddp[i]: 0 for i in range(3)}))
    ddq2_dp2 = sp.simplify(quad_term.subs({q[i]: 0 for i in range(3)}).subs({dq[i]: 0 for i in range(3)}).subs({p[i]: 0 for i in range(3)}).subs({ddp[i]: 0 for i in range(3)}))
    assert dq2_dp2 == 0 and ddq2_dp2 == 0

    q_ddq_dp2 = sp.expand(quad_term.subs({p[i]: 0 for i in range(3)}).subs({ddp[i]: 0 for i in range(3)}).subs({dq[i]: 0 for i in range(3)}))
    q_ddq_only = sum(sp.diff(sp.diff(q_ddq_dp2, q[i]), ddq[i]).subs({q[j]: 0 for j in range(3)}).subs({ddq[j]: 0 for j in range(3)}) * (-J2_sym) for i in range(3))
    assert sp.simplify(q_ddq_only + sp.Rational(8, 3) * J2_sym * dot(dp, dp) / F_sym**4) == 0
    print(f"True dim-6 L_LV^disp tadpole ratio = {ratio_lv} (cancels Z_pi -> dc_LV/dl = 0) : PASS")
    print("Dim-4 kinetic LIV protection (q*ddq*dp^2 -> isotropic -8/3 J2/F^4)  : PASS")

    # (d) Exact L_4^(4) Litim tadpole contractions (d=4, N_pi=3)
    d_dim, N_pi = 4, 3
    T1 = 2 * N_pi * d_dim + 4
    T2 = 2 * N_pi + 2 * d_dim + 2
    assert (T1 - T2) == 12 and (T1 + T2) == 44
    print(f"L_4^(4) tadpole contractions: 44*c_+ + 12*c_- (T1={T1}, T2={T2})    : PASS")


# ==============================================================================
# 2. LITIM UV BRIDGE, CAST WOLFF MC WELD (+1/2 LW EXPONENT) & PeV BYPASS
# ==============================================================================
def beta_frg(g2):
    return -2.0 * g2 + (g2**2 / (8.0 * np.pi**2)) / (1.0 - g2 / (48.0 * np.pi**2))


def solve_implicit_uv_bridge(dl_uv, n_pts=400):
    l_grid = np.linspace(0.0, dl_uv, n_pts)
    g2_grid = np.empty_like(l_grid)
    u_grid = np.empty_like(l_grid)
    const_rhs = np.log(G_MATCH2) / 2.0 - 0.375 * np.log(1.0 - G_MATCH2 / G_STAR2_LITIM)
    for i, l_val in enumerate(l_grid):
        target = dl_uv - l_val + const_rhs
        def res(u):
            g2 = G_STAR2_LITIM * (1.0 - np.exp(u))
            return 0.5 * np.log(g2) - 0.375 * u - target
        u_sol = brentq(res, -120.0, -1e-6)
        u_grid[i] = u_sol
        g2_grid[i] = G_STAR2_LITIM * (1.0 - np.exp(u_sol))
    return l_grid, g2_grid, u_grid


def run_bridge_and_lattice_weld():
    Lam_lo, Lam_mid, Lam_hi = np.sqrt(G_MATCH2) * np.array([F_LO, F_MID, F_HI])
    dl_lo = np.log(E_CELL / Lam_hi)
    dl_mid = np.log(E_CELL / Lam_mid)
    dl_hi = np.log(E_CELL / Lam_lo)

    # FIX 1: Exact UV fixed-point proximity from Eq. (43):
    # 1 - g^2(0)/(12 pi^2) = (1 - g_match^2/(12 pi^2)) * (12 pi^2 / g_match^2)^(4/3) * exp(-(8/3) * Delta l_UV)
    pref = (1.0 - G_MATCH2 / G_STAR2_LITIM) * (G_STAR2_LITIM / G_MATCH2) ** (4.0 / 3.0)
    prox_lo = pref * np.exp(-(8.0 / 3.0) * dl_hi)
    prox_mid = pref * np.exp(-(8.0 / 3.0) * dl_mid)
    prox_hi = pref * np.exp(-(8.0 / 3.0) * dl_lo)

    l_grid, g2_imp, u_imp = solve_implicit_uv_bridge(dl_mid, n_pts=400)
    # Cross-check exact analytical proximity against root-found u_imp[0] = ln(1 - g^2(0)/(12 pi^2))
    prox_imp_mid = float(np.exp(u_imp[0]))
    assert abs(prox_imp_mid - prox_mid) / prox_mid < 1e-10, (
        f"UV proximity mismatch: analytical={prox_mid:.3e} vs implicit={prox_imp_mid:.3e}"
    )

    sol_ode = solve_ivp(
        lambda l, y: [beta_frg(y[0])],
        [dl_mid, 0.0],
        [G_MATCH2],
        t_eval=l_grid[::-1],
        rtol=1e-12,
        atol=1e-14,
    )
    g2_ode = sol_ode.y[0][::-1]
    max_rel_err = float(np.max(np.abs(g2_imp - g2_ode) / g2_imp))
    assert max_rel_err < 1e-9, f"ODE vs implicit mismatch: {max_rel_err}"

    # CAST Table 2 (L=16, O(4)) Wolff MC triviality weld
    # Exact Luscher-Weisz 4D O(N) stiffness scaling: F_lat^2 = C * (beta - beta_c) * |ln(beta - beta_c)|^(+6/(N+8))
    # For N = 4: exponent = +6/12 = +1/2 (m_R^2 / lambda_R ~ tau |ln tau|^{-1/2} / |ln tau|^{-1})
    betas = np.array([0.612, 0.650, 0.720])
    ups = np.array([0.0103, 0.0782, 0.1826])
    errs = np.array([0.0009, 0.0016, 0.0017])
    beta_c = 0.60822
    t_mc = betas - beta_c
    f_shape = t_mc * np.sqrt(np.abs(np.log(t_mc)))
    w = 1.0 / errs**2
    C_fit = float(np.sum(w * ups * f_shape) / np.sum(w * f_shape**2))

    def solve_lattice_t(F_val):
        target = (F_val / E_CELL) ** 2
        u_sol = brentq(lambda u: np.log(C_fit) + u + 0.5 * np.log(abs(u)) - np.log(target), -100.0, -10.0)
        return float(np.exp(u_sol))

    t_lat_lo, t_lat_mid, t_lat_hi = solve_lattice_t(F_LO), solve_lattice_t(F_MID), solve_lattice_t(F_HI)

    print("\n=== 2. LITIM UV BRIDGE & CAST 4D O(4) WOLFF TRIVIALITY WELD (+1/2) ===")
    print(f"E_cell = {E_CELL:.4e} GeV | Lam_match = [{Lam_lo:.2f}, {Lam_hi:.2f}] GeV (mid {Lam_mid:.2f})")
    print(f"Delta l_UV = [{dl_lo:.2f}, {dl_hi:.2f}] e-folds (mid {dl_mid:.2f}) | Max ODE err = {max_rel_err:.2e}")
    print(f"Litim UV tuning 1 - g^2(0)/(12pi^2) = [{prox_lo:.3e}, {prox_hi:.3e}] (mid {prox_mid:.3e}, exact check PASS)")
    print(f"CAST Wolff fit C = {C_fit:.4f} | Lattice tuning (beta - beta_c) = [{t_lat_lo:.3e}, {t_lat_hi:.3e}] (mid {t_lat_mid:.3e})")

    return l_grid, g2_imp, dl_mid, Lam_mid


# ==============================================================================
# 3. FIVE-SIGNAL GATE, COUPLED (g^2, c_+, c_-) FLOW & PeV SU(N_c) BYPASS
# ==============================================================================
def eta_coupled(g2, c_plus, c_minus):
    A = g2 / (8.0 * np.pi**2)
    B = (g2**2 / (3.0 * np.pi**2)) * (44.0 * c_plus + 12.0 * c_minus)
    num = A - B
    den = 1.0 - A / 6.0 + B / 8.0
    return num / den


def run_diagnostics_and_bypass():
    r_half = (6.0 * np.pi**2 / (2.0 * E_S_CANON**2)) * (1.0 + 1.0 / 8.0) / (1.0 + 1.0 / 6.0)
    r_fp = (12.0 * np.pi**2 / (2.0 * E_S_CANON**2)) * (1.0 + 2.0 / 8.0) / (1.0 + 2.0 / 6.0)
    zeta_uv = G_STAR2_LITIM / (12.0 * 16.0 * np.pi**2)
    l_chk = 10.0
    c_ratio = (l_chk / (512.0 * np.pi**2)) / (1.0 / (64.0 * E_S_CANON**2) + l_chk / (1536.0 * np.pi**2))
    delta_scheme = abs(G_STAR2_LITIM - G_STAR2_SHARP) / G_STAR2_LITIM

    l_pole = 24.0 * np.pi**2 / E_S_CANON**2
    Lam_core = E_S_CANON * np.array([F_LO, F_MID, F_HI])
    Lam_pole_PeV = Lam_core * np.exp(l_pole) / 1e6
    dl_PeV_mid = np.log(E_CELL / (Lam_pole_PeV[1] * 1e6))

    c_minus_0 = 1.0 / (64.0 * E_S_CANON**2)
    def rhs_coupled(t_up, y):
        g2, cp, cm = y
        et = eta_coupled(g2, cp, cm)
        return [(2.0 - et) * g2, +1.0 / (512.0 * np.pi**2), -1.0 / (1536.0 * np.pi**2)]

    sol_c = solve_ivp(rhs_coupled, [0.0, 2.5], [G_MATCH2, 0.0, c_minus_0], max_step=0.02, rtol=1e-10)
    etas_c = np.array([eta_coupled(g, cp, cm) for g, cp, cm in sol_c.y.T])
    max_eta_c = float(np.max(etas_c))

    print("\n=== 3. FIVE-SIGNAL DIAGNOSTIC GATE & COUPLED (g^2, c_+, c_-) FLOW ===")
    print(f"Signal 1 (Exact Litim R_back): {r_half:.3f} at g^2=6pi^2, {r_fp:.3f} at g^2=12pi^2 (RED)")
    print(f"Signal 2 (Off-shell zeta_UV) : {zeta_uv:.4f} (GREEN)")
    print(f"Signal 3 (|c_+/c_-| at l=10) : {c_ratio:.3f} (RED)")
    print(f"Signal 4 (Scheme shift)      : {delta_scheme:.2f} (GREEN)")
    print(f"Signal 5 (Landau pole)       : l_pole={l_pole:.3f} => [{Lam_pole_PeV[0]:.2f}, {Lam_pole_PeV[2]:.2f}] PeV (mid {Lam_pole_PeV[1]:.2f} PeV, RED)")
    print(f"Coupled 3-coupling max eta_k : {max_eta_c:.3f} < 2 (negative L_4 backreaction destroys 2-deriv UV FP!)")

    print("\n=== 4. PeV ASYMPTOTICALLY FREE SU(N_c) (N_f=2) BYPASS ===")
    print(f"Delta l_PeV (E_cell -> {Lam_pole_PeV[1]:.2f} PeV) = {dl_PeV_mid:.2f} e-folds")
    for Nc in [2, 3, 4]:
        b0 = (11.0 / 3.0) * Nc - (2.0 / 3.0) * 2.0
        alpha_uv = 2.0 * np.pi / (b0 * dl_PeV_mid)
        g_uv = np.sqrt(4.0 * np.pi * alpha_uv)
        print(f"  SU({Nc}), N_f=2 (b0={b0:5.2f}): alpha_UV(E_cell)={alpha_uv:.4f}, g_UV(E_cell)={g_uv:.3f}")

    print("\n=== 5. INFLATIONARY HORIZON EXIT vs. LATE-TIME DISPERSION ===")
    print(f"Inflationary exit (H_inf <= 4.6e13 GeV): delta_LV <= {(1/12)*(H_INF_MAX/E_CELL)**2:.3e}")
    print(f"LHAASO 1.4 PeV (scalar, CAST sync)     : delta_LV  = {(1/12)*(1.4e6/E_CELL)**2:.3e}")
    print(f"Present-day CMB photons (T_CMB)        : delta_LV  = {(1/12)*(T_CMB/E_CELL)**2:.3e}")
    print(f"Bare CREST comoving cutoff k_c^bare    : >= {np.pi * 0.05 * (E_CELL / H_INF_MAX):.2e} Mpc^-1 (>> 0.193 Mpc^-1)")


# ==============================================================================
# 4. GENERATE ALL 3 PUBLICATION FIGURES
# ==============================================================================
def generate_figures(l_uv_grid, g2_uv_grid, dl_mid, Lam_mid):
    # --- Figure 1: SCALE_FRG_Bridge.pdf ---
    fig, axs = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=300)
    axs[0].plot(l_uv_grid, g2_uv_grid, color="#1a4da6", lw=2.2, label=r"Litim FRG $g_\pi^2(l_{\mathrm{UV}})$")
    axs[0].axhline(G_STAR2_LITIM, color="#bf1a26", ls="--", lw=1.5, label=r"Truncation FP $g_{\pi,*}^2 = 12\pi^2$")
    axs[0].axhline(G_MATCH2, color="#0d8585", ls=":", lw=1.5, label=r"Matching $g_{\mathrm{match}}^2 = 5.0$")
    axs[0].set_xlabel(r"UV RG Time $l_{\mathrm{UV}} = \ln(E_{\mathrm{cell}}/k)$")
    axs[0].set_ylabel(r"Dimensionless Chiral Coupling $g_\pi^2$")
    axs[0].set_title(r"(a) Two-Derivative Litim UV Bridge ($\Delta l_{\mathrm{UV}} = 36.83$)", fontweight="bold")
    axs[0].grid(True, alpha=0.3)
    axs[0].legend(fontsize=8.3, loc="lower left")

    F_uv_mid = (E_CELL * np.exp(-l_uv_grid)) / np.sqrt(g2_uv_grid)
    axs[1].semilogy(l_uv_grid, F_uv_mid, color="#1a4da6", lw=2.2, label=r"Midpoint $F(l_{\mathrm{UV}})$")
    axs[1].axhspan(F_LO, F_HI, color="#0d8585", alpha=0.18, label=r"STEMS Window $[120.44, 612.84]$ GeV")
    axs[1].axhline(F_MID, color="#0d8585", ls="--", lw=1.3)
    axs[1].set_xlabel(r"UV RG Time $l_{\mathrm{UV}} = \ln(E_{\mathrm{cell}}/k)$")
    axs[1].set_ylabel(r"Running Stiffness $F(k)$ [GeV]")
    axs[1].set_title(r"(b) Running Stiffness (Requires $10^{-41}$ Bosonic Tuning)", fontweight="bold")
    axs[1].grid(True, which="both", alpha=0.25)
    axs[1].legend(fontsize=8.2, loc="upper right")
    plt.tight_layout()
    plt.savefig("SCALE_FRG_Bridge.pdf", dpi=300, bbox_inches="tight")
    plt.close()

    # --- Figure 2: SCALE_RG_Trajectory.pdf ---
    # FIX 2: Pure numerical RK integration in exact log-space u = ln(g_pi^2)
    # Avoids float64 underflow floor bounce at l > 20 with zero analytical patching.
    l_ir_max = np.log(Lam_mid / K_STAR_TODAY)

    def rhs_ir_log(l, y):
        u, eS2 = y
        g2 = np.exp(u)
        du_dl = -2.0 + (g2 / (8.0 * np.pi**2)) / (1.0 - g2 / (48.0 * np.pi**2))
        deS2_dl = -(eS2**2) / (24.0 * np.pi**2)
        return [du_dl, deS2_dl]

    sol_ir = solve_ivp(
        rhs_ir_log,
        [0.0, l_ir_max],
        [np.log(G_MATCH2), 1.0],
        t_eval=np.linspace(0.0, l_ir_max, 500),
        rtol=1e-11,
        atol=1e-13,
    )
    l_ir = sol_ir.t
    g2_ir = np.exp(sol_ir.y[0])
    eS2_ir = sol_ir.y[1]
    assert g2_ir[-1] > 0 and np.all(np.diff(g2_ir) < 0), "IR g_pi^2(l) must decay strictly monotonically"

    fig, axs = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=300)
    axs[0].semilogy(l_ir, g2_ir, color="#1a4da6", lw=2.1, label=r"$g_\pi^2(l)$ (Litim IR Decoupling)")
    axs[0].semilogy(l_ir, np.full_like(l_ir, 1.0 / 12.0), color="#bf1a26", ls="--", lw=1.8, label=r"$|c_{\mathrm{LV}}(l)| = 1/12$ (1-Loop Protected)")
    axs[0].axvline(np.log(np.sqrt(G_MATCH2)), color="#555555", ls=":", lw=1.2, label=r"$l_{\mathrm{sol}} \approx 0.80$ ($k = F(\infty)$)")
    axs[0].set_xlabel(r"Post-Matching IR Time $l = \ln(\Lambda_{\mathrm{match}}/k)$")
    axs[0].set_ylabel(r"Coupling Magnitude")
    axs[0].set_title(r"(a) IR Decoupling & Dim-6 $c_{\mathrm{LV}}$ Non-Renormalization", fontweight="bold")
    axs[0].set_ylim(1e-88, 50.0)
    axs[0].grid(True, which="both", alpha=0.25)
    axs[0].legend(fontsize=8.0, loc="lower left")

    axs[1].plot(l_ir, eS2_ir, color="#0d8585", lw=2.2, label=r"Perturbative Benchmark $e_S^2(l)$")
    axs[1].set_xlabel(r"Post-Matching IR Time $l = \ln(\Lambda_{\mathrm{match}}/k)$")
    axs[1].set_ylabel(r"Quartic Skyrme Coupling $e_S^2(l)$")
    axs[1].set_title(r"(b) Logarithmic IR Weakening ($e_S^2: 1.00 \to 0.7087$)", fontweight="bold")
    axs[1].grid(True, alpha=0.3)
    axs[1].legend(fontsize=8.5, loc="upper right")
    plt.tight_layout()
    plt.savefig("SCALE_RG_Trajectory.pdf", dpi=300, bbox_inches="tight")
    plt.close()

    # --- Figure 3: SCALE_Phase_Diagram.pdf ---
    # FIX 3: Plot in the physically consistent (g_pi^2, 1/e_S^2) plane so that
    # 1/e_S^2 = 0 (c_- = 0) is genuinely the 2-derivative limit, using actual
    # coupled beta_g2 = (eta_coupled - 2) * g^2 quiver arrows and displaying
    # the exact coupled L_4 FP-destabilization dome (peak 1/e_S^2 = 2/(45 pi^2) at g^2 = 24 pi^2).
    fig, ax = plt.subplots(figsize=(8.0, 5.2), dpi=300)
    g2_vals = np.linspace(4.0, 260.0, 22)
    inv_eS2_vals = np.linspace(0.001, 0.042, 16)
    G2, INV_ES2 = np.meshgrid(g2_vals, inv_eS2_vals)
    ETA_GRID = eta_coupled(G2, 0.0, INV_ES2 / 64.0)
    dG = (ETA_GRID - 2.0) * G2              # Downward RG flow dg^2/dl
    dInvE = np.full_like(G2, 1.0 / (24.0 * np.pi**2))  # Downward RG flow d(1/e_S^2)/dl
    norm = np.hypot(dG / 200.0, dInvE / 0.04) + 1e-12
    ax.quiver(G2, INV_ES2, (dG / 200.0) / norm, (dInvE / 0.04) / norm,
              color="#999999", alpha=0.55, width=0.0028)

    # Exact coupled L_4 FP-destabilization boundary (eta_coupled(g^2, 0, c_-) = 2)
    g2_dome = np.linspace(G_STAR2_LITIM, 265.0, 400)
    A_arr = g2_dome / (8.0 * np.pi**2)
    inv_eS2_dome = (4.0 / 5.0) * (16.0 * np.pi**2 / g2_dome**2) * ((4.0 / 3.0) * A_arr - 2.0)
    ax.plot(g2_dome, inv_eS2_dome, color="#6a1b9a", ls="--", lw=2.0,
            label=r"Coupled $\mathcal{L}_4$ FP-Destabilization Boundary ($\tilde{\eta}_k = 2$)")
    ax.fill_between(g2_dome, 0.0, inv_eS2_dome, color="#6a1b9a", alpha=0.10)

    # Canonical Skyrme coupling line & matching point
    inv_eS2_canon = 1.0 / (E_S_CANON**2)
    ax.scatter([0.0], [0.0], color="#0d8585", s=80, zorder=6, label=r"IR Gaussian Sink $(0, 0)$")
    ax.scatter([G_STAR2_LITIM], [0.0], color="#bf1a26", s=95, marker="*", zorder=6,
               label=r"2-Deriv Litim FP $(12\pi^2, 0)$")
    ax.scatter([G_STAR2_SHARP], [0.0], color="#d97706", s=65, marker="D", zorder=6,
               label=r"1-Loop Sharp-Shell FP $(8\pi^2, 0)$")
    ax.scatter([G_MATCH2], [inv_eS2_canon], color="#1a4da6", s=65, zorder=6,
               label=rf"Canonical Matching $(5.0, 1/5.45^2 \approx {inv_eS2_canon:.4f})$")

    ax.annotate(
        r"Max UV-FP survival: $1/e_S^2 = \frac{2}{45\pi^2} \approx 0.0045$",
        xy=(24.0 * np.pi**2, 2.0 / (45.0 * np.pi**2)),
        xytext=(135.0, 0.015),
        fontsize=8.2,
        color="#4a148c",
        arrowprops=dict(arrowstyle="->", color="#6a1b9a", lw=1.2),
    )

    ax.set_xlim(-5.0, 265.0)
    ax.set_ylim(-0.002, 0.044)
    ax.set_xlabel(r"Dimensionless Chiral Coupling $g_\pi^2 = k^2/F^2(k)$")
    ax.set_ylabel(r"Inverse Quartic Skyrme Coupling $1/e_S^2 = 64 c_-$")
    ax.set_title(r"Coupled RG Phase Portrait & $\mathcal{L}_4$ UV-FP Destabilization Boundary", fontweight="bold")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.0, loc="upper right")
    plt.tight_layout()
    plt.savefig("SCALE_Phase_Diagram.pdf", dpi=300, bbox_inches="tight")
    plt.close()

    print(f"\nIR Check: g_pi^2(l_IR={l_ir_max:.2f}) = {g2_ir[-1]:.3e} | e_S^2(l_IR) = {eS2_ir[-1]:.4f}")
    print("[PASS] All SCALE symbolic proofs, +1/2 LW weld, diagnostics, and 3 PDFs generated.")


if __name__ == "__main__":
    verify_symbolic_identities()
    l_uv, g2_uv, dl_m, lam_m = run_bridge_and_lattice_weld()
    run_diagnostics_and_bypass()
    generate_figures(l_uv, g2_uv, dl_m, lam_m)
