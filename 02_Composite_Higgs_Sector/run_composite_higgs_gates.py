import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ==============================================================================
# Core Constants (matched to CAST, STEMS, and SCALE baseline)
# ==============================================================================
E_CELL = 5.9867e18        # GeV (pure Cauchy-Crofton UV cutoff)
LAMBDA_CONF = 1.0e4       # GeV (10 TeV benchmark)
V_EW = 246.22             # GeV
M_H = 125.1               # GeV
E_SKYRME = 5.45           # Canonical Skyrme coupling
G_MATCH_SQ = 5.0          # Perturbative FRG matching boundary
H_INF = 4.6e13            # GeV (upper tensor-bound benchmark)
E_LHAASO = 1.4e6          # GeV (1.4 PeV)
T_CMB = 2.349e-13         # GeV
K_STAR_A0 = 3.20e-40      # GeV (present-day comoving pivot k_*/a_0)

# 4D O(4) L=16 Wolff helicity modulus benchmarks (from CAST / SCALE Sec 3.5)
BETA_C = 0.60822
O4_MC_DATA = [
    (0.612, 0.0103, 0.0009),
    (0.650, 0.0782, 0.0016),
    (0.720, 0.1826, 0.0017),
]

# ==============================================================================
# Helper Functions
# ==============================================================================
def beta_coeffs(C2G, reps):
    """reps: list of (name, n_Weyl, T_R, C2_R)"""
    b0 = (11.0 / 3.0) * C2G - (2.0 / 3.0) * sum(n * T for _, n, T, _ in reps)
    b1 = (34.0 / 3.0) * (C2G ** 2) - sum(
        n * T * ((10.0 / 3.0) * C2G + 2.0 * C2) for _, n, T, C2 in reps
    )
    return b0, b1


def rk4_alpha_trajectory(alpha_ir, b0, b1, mu_ir=LAMBDA_CONF, mu_uv=E_CELL, steps=20000):
    """Integrate 2-loop beta upward from mu_ir to mu_uv; return (log10_mu, alpha)."""
    t_total = math.log(mu_uv / mu_ir)
    dt = t_total / steps
    t_arr = np.linspace(0.0, t_total, steps + 1)
    a_arr = np.empty(steps + 1)
    a = alpha_ir
    a_arr[0] = a
    f = lambda x: -(b0 / (2.0 * math.pi)) * x**2 - (b1 / (8.0 * math.pi**2)) * x**3
    for i in range(steps):
        k1 = f(a)
        k2 = f(a + 0.5 * dt * k1)
        k3 = f(a + 0.5 * dt * k2)
        k4 = f(a + dt * k3)
        a = a + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        a_arr[i + 1] = a
    mu_arr = mu_ir * np.exp(t_arr)
    return np.log10(mu_arr), a_arr


def rk4_lambda_conf_from_uv(alpha_uv, alpha_target, b0, b1, mu_uv=E_CELL, dt_abs=5e-4, max_steps=120000):
    """Integrate 2-loop beta downward from E_cell until alpha crosses alpha_target."""
    dt = -dt_abs
    a = alpha_uv
    t = 0.0
    f = lambda x: -(b0 / (2.0 * math.pi)) * x**2 - (b1 / (8.0 * math.pi**2)) * x**3
    for _ in range(max_steps):
        a_prev, t_prev = a, t
        k1 = f(a)
        k2 = f(a + 0.5 * dt * k1)
        k3 = f(a + 0.5 * dt * k2)
        k4 = f(a + dt * k3)
        a = a + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        t += dt
        if a >= alpha_target:
            frac = (alpha_target - a_prev) / (a - a_prev)
            t_hit = t_prev + frac * dt
            return mu_uv * math.exp(t_hit)
    return float("nan")


def invert_lw_triviality(target_flat_sq, C_amp, beta_c=BETA_C):
    """Solve C_amp * d * |ln d|^(1/2) = target_flat_sq via bisection in u = ln(d)."""
    def g(u):
        return C_amp * math.exp(u) * math.sqrt(abs(u)) - target_flat_sq
    lo, hi = -200.0, -1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) < 0.0:
            lo = mid
        else:
            hi = mid
    return math.exp(0.5 * (lo + hi))


def frg_gpi_sq_at_l(l_target, g0_sq=G_MATCH_SQ, steps_per_efold=200):
    """Integrate d(ln g^2)/dl = -2 + (g^2/(8*pi^2))/(1 - g^2/(48*pi^2)) cleanly (no underflow)."""
    n_steps = max(200, int(round(l_target * steps_per_efold)))
    dl = l_target / n_steps
    y = math.log(g0_sq)
    def rhs(log_g2):
        g2 = math.exp(log_g2) if log_g2 > -700.0 else 0.0
        return -2.0 + (g2 / (8.0 * math.pi**2)) / (1.0 - g2 / (48.0 * math.pi**2))
    for _ in range(n_steps):
        k1 = rhs(y)
        k2 = rhs(y + 0.5 * dl * k1)
        k3 = rhs(y + 0.5 * dl * k2)
        k4 = rhs(y + dl * k3)
        y += (dl / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return math.exp(y)


# ==============================================================================
# 1. Six-Model Diagnostic Matrix (1-Loop, 2-Loop Conformal Window, UV Coupling)
# ==============================================================================
models = [
    ("A1_SU2_colored_chi",  2.0, [("psi", 4, 0.5, 0.75),      ("chi", 6, 2.0, 2.0)]),
    ("A1_SU2_uncolored",    2.0, [("psi", 4, 0.5, 0.75)]),
    ("A2_Sp4_M8+",          3.0, [("psi", 4, 0.5, 1.25),      ("chi_q", 6, 1.0, 2.0), ("chi_l", 1, 1.0, 2.0)]),
    ("B_SU3_Nf4_EW_only",   3.0, [("psi", 8, 0.5, 4.0 / 3.0)]),
    ("B_SU3_Nf7_with_chi",  3.0, [("psi", 8, 0.5, 4.0 / 3.0), ("chi", 6, 0.5, 4.0 / 3.0)]),
    ("B_SU3_chi_sextet",    3.0, [("psi", 8, 0.5, 4.0 / 3.0), ("chi", 6, 2.5, 10.0 / 3.0)]),
]

print("=== 1. SIX-MODEL 1-LOOP & 2-LOOP CONFORMAL WINDOW + UV COUPLING ===")
trajectories = {}
g_uv_m8p = None
b0_m8p, b1_m8p = None, None
ac_min_m8p = None

for name, C2G, reps in models:
    b0, b1 = beta_coeffs(C2G, reps)
    if b0 <= 0:
        print(f"{name:22s} | b0={b0:+.4f} | b1={b1:+.4f} | [FAIL: AF LOST]")
        continue
    a_c_min = min(math.pi / (3.0 * C2) for _, _, _, C2 in reps)
    a_c_max = max(math.pi / (3.0 * C2) for _, _, _, C2 in reps)
    a_star = -4.0 * math.pi * b0 / b1 if b1 < 0 else float("inf")
    phase = "NO-BZ (CONF)" if b1 >= 0 else ("CONF" if a_star > a_c_max else "CONFORMAL?")
    log10_mu, a_arr = rk4_alpha_trajectory(a_c_min, b0, b1)
    a_uv = float(a_arr[-1])
    g_uv = math.sqrt(4.0 * math.pi * a_uv)
    a_star_str = f"{a_star:6.2f}" if math.isfinite(a_star) else "   inf"
    print(f"{name:22s} | b0={b0:+.4f} | b1={b1:+.4f} | a*={a_star_str} | "
          f"ac=[{a_c_min:.3f},{a_c_max:.3f}] | {phase:12s} | a_UV={a_uv:.5f} | g_UV={g_uv:.3f}")
    if name in ("A1_SU2_uncolored", "A2_Sp4_M8+", "B_SU3_Nf7_with_chi"):
        trajectories[name] = (log10_mu, a_arr)
    if name == "A2_Sp4_M8+":
        g_uv_m8p, b0_m8p, b1_m8p, ac_min_m8p = g_uv, b0, b1, a_c_min

ratio_sp4 = math.exp(
    ((1.0 / (math.pi / 6.0)) - (1.0 / (4.0 * math.pi / 15.0))) * (2.0 * math.pi / b0_m8p)
)
print(f"\nSp(4) Model M8+ 1-loop MAC ratio Lambda_chi / Lambda_psi = {ratio_sp4:.4f}")
print(f"Delta_l_conf = ln(E_cell / 10 TeV) = {math.log(E_CELL / LAMBDA_CONF):.4f}")

# 2-loop naturalness check: +/- 1% shift in g_UV(E_cell)
a_uv_m8p = (g_uv_m8p ** 2) / (4.0 * math.pi)
lam_0 = rk4_lambda_conf_from_uv(a_uv_m8p, ac_min_m8p, b0_m8p, b1_m8p)
lam_p = rk4_lambda_conf_from_uv((1.01 * g_uv_m8p) ** 2 / (4.0 * math.pi), ac_min_m8p, b0_m8p, b1_m8p)
lam_m = rk4_lambda_conf_from_uv((0.99 * g_uv_m8p) ** 2 / (4.0 * math.pi), ac_min_m8p, b0_m8p, b1_m8p)
print(f"M8+ 2-loop +/-1% g_UV sensitivity: lam(-1%)={lam_m/1e3:.2f} TeV (x{lam_m/lam_0:.2f}), "
      f"lam(0)={lam_0/1e3:.2f} TeV, lam(+1%)={lam_p/1e3:.2f} TeV (x{lam_p/lam_0:.2f})")

# ==============================================================================
# 2. FRG Bridge, Lattice Triviality Weld & Hypothetical Skyrme Landau Pole
# ==============================================================================
print("\n=== 2. FRG BRIDGE, O(4) LATTICE WELD & HYPOTHETICAL NLSM POLE ===")
xs, ys, ws = [], [], []
for b, y, s in O4_MC_DATA:
    d = b - BETA_C
    x = d * math.sqrt(abs(math.log(d)))
    xs.append(x)
    ys.append(y)
    ws.append(1.0 / (s ** 2))
C_wls = sum(w * x * y for w, x, y in zip(ws, xs, ys)) / sum(w * x * x for w, x, y in zip(ws, xs, ys))
print(f"WLS amplitude C_fit = {C_wls:.4f} (manuscript rounded value = 1.094)")
for (b, y, s), x in zip(O4_MC_DATA, xs):
    print(f"  beta={b:.3f} | MC={y:.4f}({int(round(s*1e4))}) | fit(C_wls)={C_wls*x:.4f} | fit(1.094)={1.094*x:.4f}")

l_pole_skyrme = 24.0 * (math.pi ** 2) / (E_SKYRME ** 2)
print(f"\nPure NLSM Skyrme pole offset l_pole = 24*pi^2 / {E_SKYRME}^2 = {l_pole_skyrme:.4f}")

for f_H in (850.0, 1000.0, 1250.0):
    lam_match = math.sqrt(G_MATCH_SQ) * f_H
    dl_uv = math.log(E_CELL / lam_match)
    prox = (1.0 - G_MATCH_SQ / (12.0 * math.pi**2)) * ((12.0 * math.pi**2 / G_MATCH_SQ) ** (4.0 / 3.0)) * math.exp(-(8.0 / 3.0) * dl_uv)
    f_lat_sq = (f_H / E_CELL) ** 2
    db_wls = invert_lw_triviality(f_lat_sq, C_wls)
    db_1094 = invert_lw_triviality(f_lat_sq, 1.094)
    lam_core = E_SKYRME * f_H
    lam_pole = lam_core * math.exp(l_pole_skyrme)
    dl_below_ecell = math.log(E_CELL / lam_pole)
    l_ir = math.log(lam_match / K_STAR_A0)
    print(f"f_H={f_H:6.0f} GeV | Lam_match={lam_match:7.2f} GeV | dl_UV={dl_uv:.4f} | "
          f"prox={prox:.3e} | F_lat^2={f_lat_sq:.3e} | db(WLS)={db_wls:.3e} | db(1.094)={db_1094:.3e}")
    print(f"             | Lam_core={lam_core/1e3:.3f} TeV | Lam_pole={lam_pole/1e6:.2f} PeV "
          f"(dl={dl_below_ecell:.2f}) | l_IR={l_ir:.2f}")

# ==============================================================================
# 3. Table 2 Post-Matching IR Trajectory & dim-6 LV Shifts (Nominal f_H = 1000 GeV)
# ==============================================================================
print("\n=== 3. TABLE 2 EXACT VALUES (NOMINAL f_H = 1000 GeV) ===")
f_nom = 1000.0
lam_match_nom = math.sqrt(G_MATCH_SQ) * f_nom
l_sol = math.log(math.sqrt(G_MATCH_SQ))
l_cmb = math.log(lam_match_nom / T_CMB)
l_ir_nom = math.log(lam_match_nom / K_STAR_A0)
eS2_sol = 1.0 / (1.0 + l_sol / (24.0 * math.pi**2))
eS2_ir = 1.0 / (1.0 + l_ir_nom / (24.0 * math.pi**2))
g2_sol = frg_gpi_sq_at_l(l_sol)
g2_cmb = frg_gpi_sq_at_l(l_cmb)
g2_ir = frg_gpi_sq_at_l(l_ir_nom)
dl_inf = math.log(E_CELL / H_INF)
dl_tot = math.log(E_CELL / K_STAR_A0)
f_frg_inf = f_nom * ((1.0 - G_MATCH_SQ / (12.0 * math.pi**2)) ** 0.375)

print(f"F_FRG(inf) = {f_frg_inf:.2f} GeV | dl_inf = {dl_inf:.2f} | dl_tot = {dl_tot:.2f}")
print(f"l_sol = {l_sol:.4f} | g_pi^2(l_sol) = {g2_sol:.4f} | e_S^2(l_sol) = {eS2_sol:.4f}")
print(f"l_CMB = {l_cmb:.2f} | g_pi^2(T_CMB) = {g2_cmb:.3e}")
print(f"l_IR  = {l_ir_nom:.2f} | g_pi^2(k_*/a0) = {g2_ir:.3e} | e_S^2(k_*/a0) = {eS2_ir:.4f}")
for lbl, en in [("H_inf", H_INF), ("LHAASO", E_LHAASO), ("M8p_conf", LAMBDA_CONF),
                ("Lam_match", lam_match_nom), ("f_H_nom", f_nom), ("T_CMB", T_CMB), ("k*/a0", K_STAR_A0)]:
    d_lv = (1.0 / 12.0) * ((en / E_CELL) ** 2)
    print(f"  delta_LV({lbl:9s}, {en:.3e} GeV) = {d_lv:.3e}")

# ==============================================================================
# 4. SU(4)/Sp(4) Coleman-Weinberg Higgs Potential Audit
# ==============================================================================
print("\n=== 4. SU(4)/Sp(4) COLEMAN-WEINBERG HIGGS AUDIT ===")
g_ew, gp_ew = 0.6529, 0.3497
c_g = 2.0 * math.log(2.0)
y_t = 0.862
cw_params = []
for f_H in (850.0, 1000.0, 1250.0):
    xi = (V_EW / f_H) ** 2
    kappa_V = math.sqrt(1.0 - xi)
    theta_0 = math.asin(V_EW / f_H)
    f_TeV = f_H / 1000.0
    m_rho_TeV = 4.0 * f_TeV
    B = (M_H**2 * f_H**4) / (2.0 * V_EW**2) / 1e12  # TeV^4
    A = 2.0 * B * math.sqrt(1.0 - xi)
    C_g = (3.0 / (128.0 * math.pi**2)) * c_g * (3.0 * g_ew**2 + gp_ew**2) * (f_TeV**2) * (m_rho_TeV**2)
    C_t = B + C_g
    Lambda_t = math.sqrt(C_t / ((3.0 * y_t**2 / (16.0 * math.pi**2)) * f_TeV**2))
    m_eta = M_H / math.sqrt(xi)
    Delta_A = 2.0 * (1.0 - xi) / xi
    cw_params.append((f_H, A, B, theta_0, xi))
    print(f"f_H={f_H:6.0f} GeV | xi={xi:.4f} | th0={theta_0:.3f} rad | kV={kappa_V:.3f} | "
          f"A={A:.4f} | B={B:.4f} | Cg={C_g:.4f} | Ct={C_t:.4f} TeV^4 | "
          f"Lam_t={Lambda_t:.2f} TeV | m_eta={m_eta:.0f} GeV | Delta_A={Delta_A:.1f}")

# ==============================================================================
# 5. Sp(4) Model M8+ Colored pNGB & Leptoquark QCD-Loop Masses (m_rho = 4.0, 5.0 TeV)
# ==============================================================================
print("\n=== 5. Sp(4) M8+ COLORED pNGB & LEPTOQUARK QCD-LOOP MASSES (alpha_s = 0.085) ===")
alpha_s = 0.085
for m_rho in (4.0, 5.0):
    m8 = math.sqrt(3.0 * 3.0 * alpha_s * math.log(2.0) / (2.0 * math.pi)) * m_rho
    m6 = math.sqrt(3.0 * (10.0 / 3.0) * alpha_s * math.log(2.0) / (2.0 * math.pi)) * m_rho
    m_lq = math.sqrt(3.0 * (4.0 / 3.0) * alpha_s * math.log(2.0) / (2.0 * math.pi)) * m_rho
    print(f"m_rho = {m_rho:.1f} TeV (f_H = {m_rho/4.0:.3f} TeV): pi_8 = {m8:.3f} TeV | "
          f"pi_6 = {m6:.3f} TeV | phi_LQ = {m_lq:.3f} TeV")

# ==============================================================================
# 6. Generate Publication Figure: SCALE_M8_Composite_Higgs.pdf
# ==============================================================================
plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11.5,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "axes.linewidth": 0.9,
})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.35))

# Panel (a): 2-loop alpha_HC running from 10 TeV to E_cell
curve_styles = [
    ("A2_Sp4_M8+",         "#b91c1c", "-",  2.2, r"$Sp(4)$ Model M8+ ($4\psi_{\mathbf{4}}+6\chi_{q,\mathbf{5}}+1\chi_{l,\mathbf{5}}$, $g_{\mathrm{UV}}=0.670$)"),
    ("B_SU3_Nf7_with_chi", "#1d4ed8", "-.", 1.7, r"$SU(3)$, $N_f=7$ ($g_{\mathrm{UV}}=0.590$, 48 pNGBs)"),
    ("A1_SU2_uncolored",   "#047857", "--", 1.7, r"$SU(2)$, $4\psi_{\mathbf{2}}$ ($g_{\mathrm{UV}}=0.603$, no top PC)"),
]
for key, color, ls, lw, label in curve_styles:
    lx, ay = trajectories[key]
    ax1.plot(lx, ay, color=color, linestyle=ls, linewidth=lw, label=label)

ax1.axhline(math.pi / 6.0, color="#64748b", linestyle=":", linewidth=1.2,
            label=r"$\alpha_c^{\mathrm{SD}}(\mathbf{5}) = \pi/6 \approx 0.524$")
ax1.axhline(4.0 * math.pi / 15.0, color="#94a3b8", linestyle=(0, (3, 2, 1, 2)), linewidth=1.1,
            label=r"$\alpha_c^{\mathrm{SD}}(\mathbf{4}) = 4\pi/15 \approx 0.838$")
ax1.axvline(math.log10(E_CELL), color="#334155", linestyle="--", linewidth=0.9, alpha=0.7)
ax1.text(math.log10(E_CELL) - 0.25, 1.32, r"$E_{\mathrm{cell}}$", rotation=90,
         va="top", ha="right", fontsize=8.5, color="#334155")

ax1.set_xlim(3.8, 19.3)
ax1.set_ylim(0.0, 1.50)
ax1.set_xlabel(r"$\log_{10}(\mu / \mathrm{GeV})$")
ax1.set_ylabel(r"Hypercolor coupling $\alpha_{\mathrm{HC}}(\mu)$")
ax1.set_title(r"(a) Two-Loop $\alpha_{\mathrm{HC}}(\mu)$ Running ($\Lambda_{\mathrm{conf}}=10\,\mathrm{TeV} \to E_{\mathrm{cell}}$)")
ax1.grid(True, linestyle=":", alpha=0.45)
ax1.legend(loc="upper right", frameon=True, framealpha=0.92, edgecolor="#cbd5e1")

# Panel (b): SU(4)/Sp(4) Coleman-Weinberg potential Delta V_eff(theta)
theta_grid = np.linspace(0.0, 0.48, 600)
cw_styles = [
    (850.0,  "#047857", "--", 1.8, r"$f_H = 0.85\,\mathrm{TeV}$ ($\xi=0.084$, lower edge)"),
    (1000.0, "#b91c1c", "-",  2.2, r"$f_H = 1.00\,\mathrm{TeV}$ ($\xi=0.061$, nominal)"),
    (1250.0, "#1d4ed8", "-.", 1.8, r"$f_H = 1.25\,\mathrm{TeV}$ ($\xi=0.039$, upper edge)"),
]
for (f_H, A, B, th0, xi), (_, color, ls, lw, label) in zip(cw_params, cw_styles):
    dV = (-A * np.cos(theta_grid) - B * (np.sin(theta_grid) ** 2) + A) * 1e4
    ax2.plot(theta_grid, dV, color=color, linestyle=ls, linewidth=lw, label=label)
    dV_min = (-A * math.cos(th0) - B * (math.sin(th0) ** 2) + A) * 1e4
    ax2.plot(th0, dV_min, marker="o", markersize=5.2, color=color, zorder=5)

ax2.axhline(0.0, color="#64748b", linestyle=":", linewidth=1.0)
ax2.set_xlim(0.0, 0.48)
ax2.set_ylim(-1.55, 2.20)
ax2.set_xlabel(r"Misalignment angle $\theta = h / f_H$ [rad]")
ax2.set_ylabel(r"$[V_{\mathrm{eff}}(\theta) - V_{\mathrm{eff}}(0)] \;\;[10^{-4}\,\mathrm{TeV}^4]$")
ax2.set_title(r"(b) $SU(4)/Sp(4)$ Coleman--Weinberg Higgs Potential ($m_h = 125.1\,\mathrm{GeV}$)")
ax2.grid(True, linestyle=":", alpha=0.45)
ax2.legend(loc="upper left", frameon=True, framealpha=0.92, edgecolor="#cbd5e1")

fig.tight_layout(pad=1.6)
out_pdf = "SCALE_M8_Composite_Higgs.pdf"
fig.savefig(out_pdf, format="pdf", bbox_inches="tight")
print(f"\nSaved figure: {out_pdf}")