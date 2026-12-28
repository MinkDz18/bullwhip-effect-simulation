import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

mu = 100.0
sigma_eps = 10.0
N = 1000
N_burn = 200
pad = 10
R_MC = 500
seeds = {0.3: 2026, 0.5: 2027, 0.8: 2028}


def simulate_demand(rho, seed):
    rng = np.random.default_rng(seed)
    total = N + pad
    sigma_D = sigma_eps / np.sqrt(1 - rho**2)
    D = np.empty((R_MC, total))
    for rep in range(R_MC):
        D[rep, 0] = rng.normal(mu, sigma_D)
        eps = rng.normal(0.0, sigma_eps, size=total - 1)
        for t in range(1, total):
            D[rep, t] = mu + rho * (D[rep, t - 1] - mu) + eps[t - 1]
    return D


def bwe_theory(K, rho):
    return 1.0 + 2.0 * K * (1.0 - rho) * (1.0 + K)


def run_opt(D, rho, tau, T):
    total = N + pad
    K_R = rho * (1.0 - rho**(T + 1)) / (1.0 - rho)
    K_D = rho * (1.0 - rho**(tau + T + 1)) / (1.0 - rho)
    K_M = rho * (1.0 - rho**(tau + 2 * T + 1)) / (1.0 - rho)

    O_R = np.full((R_MC, total), mu)
    O_D = np.full((R_MC, total), mu)
    O_M = np.full((R_MC, total), mu)

    idx = np.arange(pad, total)
    O_R[:, idx] = D[:, idx] + K_R * (D[:, idx] - D[:, idx - 1])
    O_D[:, idx] = D[:, idx - tau] + K_D * (D[:, idx - tau] - D[:, idx - tau - 1])
    O_M[:, idx] = D[:, idx - tau] + K_M * (D[:, idx - tau] - D[:, idx - tau - 1])

    NS_R = np.cumsum(O_R[:, idx - T - 1] - D[:, idx], axis=1)
    NS_D = np.cumsum(O_D[:, idx - T - 1] - O_R[:, idx], axis=1)
    NS_M = np.cumsum(O_M[:, idx - T - 1] - O_D[:, idx], axis=1)

    sl = slice(pad + N_burn, total)
    sl_ns = slice(N_burn, N)

    var_D = np.var(D[:, sl], axis=1, ddof=1)
    bwe_R = np.mean(np.var(O_R[:, sl], axis=1, ddof=1) / var_D)
    bwe_D = np.mean(np.var(O_D[:, sl], axis=1, ddof=1) / var_D)
    bwe_M = np.mean(np.var(O_M[:, sl], axis=1, ddof=1) / var_D)

    lt_R, lt_D, lt_M = bwe_theory(K_R, rho), bwe_theory(K_D, rho), bwe_theory(K_M, rho)
    err_max = max(
        abs(bwe_R - lt_R) / lt_R * 100,
        abs(bwe_D - lt_D) / lt_D * 100,
        abs(bwe_M - lt_M) / lt_M * 100,
    )

    return {
        "BWE_R_MP": bwe_R, "BWE_R_LT": lt_R,
        "BWE_D_MP": bwe_D, "BWE_D_LT": lt_D,
        "BWE_M_MP": bwe_M, "BWE_M_LT": lt_M,
        "Err_max_pct": err_max,
        "Std_OR": np.mean(np.std(O_R[:, sl], axis=1, ddof=1)),
        "Std_OD": np.mean(np.std(O_D[:, sl], axis=1, ddof=1)),
        "Std_OM": np.mean(np.std(O_M[:, sl], axis=1, ddof=1)),
        "Var_NSR": np.mean(np.var(NS_R[:, sl_ns], axis=1, ddof=1)),
        "Var_NSD": np.mean(np.var(NS_D[:, sl_ns], axis=1, ddof=1)),
        "Var_NSM": np.mean(np.var(NS_M[:, sl_ns], axis=1, ddof=1)),
        "Neg_OR_pct": np.mean(O_R[:, sl] < 0) * 100,
        "Neg_OD_pct": np.mean(O_D[:, sl] < 0) * 100,
        "Neg_OM_pct": np.mean(O_M[:, sl] < 0) * 100,
    }


scenarios = [
    ("Gốc (τ=5, T=2)", 5, 2),
    ("Giảm T (τ=5, T=1)", 5, 1),
    ("Giảm τ (τ=1, T=2)", 1, 2),
    ("Kết hợp (τ=1, T=1)", 1, 1),
]

rows, change_rows, res_08 = [], [], []

for rho in [0.3, 0.5, 0.8]:
    D = simulate_demand(rho, seeds[rho])
    base = None
    for name, tau, T in scenarios:
        r = run_opt(D, rho, tau, T)
        if base is None:
            base = r
        row = {"rho": rho, "Kịch bản": name, "tau": tau, "T": T}
        row.update(r)
        rows.append(row)

        if name != scenarios[0][0]:
            change_rows.append({
                "rho": rho,
                "Kịch bản": name,
                "ΔBWE_R (%)": (r["BWE_R_MP"] - base["BWE_R_MP"]) / base["BWE_R_MP"] * 100,
                "ΔBWE_D (%)": (r["BWE_D_MP"] - base["BWE_D_MP"]) / base["BWE_D_MP"] * 100,
                "ΔBWE_M (%)": (r["BWE_M_MP"] - base["BWE_M_MP"]) / base["BWE_M_MP"] * 100,
                "ΔVar(NS_R) (%)": (r["Var_NSR"] - base["Var_NSR"]) / base["Var_NSR"] * 100,
                "ΔVar(NS_D) (%)": (r["Var_NSD"] - base["Var_NSD"]) / base["Var_NSD"] * 100,
                "ΔVar(NS_M) (%)": (r["Var_NSM"] - base["Var_NSM"]) / base["Var_NSM"] * 100,
            })

        if rho == 0.8:
            res_08.append((name, r))

# 1. Xuất file Excel chứa toàn bộ số liệu cần thiết
df_all = pd.DataFrame(rows)
df_change = pd.DataFrame(change_rows)
with pd.ExcelWriter("ket_qua_cai_tien_3_3.xlsx", engine="openpyxl") as writer:
    df_all.round(4).to_excel(writer, sheet_name="Tong_hop_so_lieu", index=False)
    df_change.round(2).to_excel(writer, sheet_name="Phan_tram_thay_doi", index=False)

# 2. Xuất 1 ảnh biểu đồ so sánh (ρ = 0.8, Tối ưu)
labels = ["Gốc\n(τ=5, T=2)", "Giảm T\n(τ=5, T=1)", "Giảm τ\n(τ=1, T=2)", "Kết hợp\n(τ=1, T=1)"]
x, w = np.arange(len(labels)), 0.25
colors = ["#1f77b4", "#ff7f0e", "#2ca02c"]
names = ["Bán lẻ (R)", "Phân phối (D)", "Sản xuất (M)"]
bwe_keys = ["BWE_R_MP", "BWE_D_MP", "BWE_M_MP"]
vns_keys = ["Var_NSR", "Var_NSD", "Var_NSM"]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7))

for i in range(3):
    vals_bwe = [r[bwe_keys[i]] for _, r in res_08]
    vals_vns = [r[vns_keys[i]] for _, r in res_08]

    bars1 = ax1.bar(x + (i - 1) * w, vals_bwe, w, label=names[i], color=colors[i])
    bars2 = ax2.bar(x + (i - 1) * w, vals_vns, w, label=names[i], color=colors[i])

    for b in bars1:
        ax1.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.12, f"{b.get_height():.2f}",
                 ha="center", va="bottom", fontsize=8.2)
    for b in bars2:
        ax2.text(b.get_x() + b.get_width() / 2, b.get_height() + 220, f"{b.get_height():,.0f}",
                 ha="center", va="bottom", fontsize=7.8)

ax1.axhline(1.0, color="gray", linestyle=":", linewidth=1.1, label="BWE = 1")
ax1.set_xticks(x)
ax1.set_xticklabels(labels, fontsize=9.5)
ax1.set_ylim(0, 9.0)
ax1.set_ylabel("Chỉ số BWE", fontsize=10)
ax1.set_title("Chỉ số BWE (ρ = 0.8, Tối ưu)", fontsize=11, fontweight="bold")
ax1.grid(axis="y", alpha=0.3)
ax1.legend(fontsize=8.8)

ax2.set_xticks(x)
ax2.set_xticklabels(labels, fontsize=9.5)
ax2.set_ylim(0, 14500)
ax2.set_ylabel("Phương sai tồn kho ròng Var(NS)", fontsize=10)
ax2.set_title("Biến động tồn kho ròng Var(NS) (ρ = 0.8, Tối ưu)", fontsize=11, fontweight="bold")
ax2.grid(axis="y", alpha=0.3)
ax2.legend(fontsize=8.8)

plt.tight_layout()
plt.savefig("so_sanh_cai_tien_3_3.png", dpi=200)
plt.close()

print("Đã xuất ket_qua_cai_tien_3_3.xlsx và so_sanh_cai_tien_3_3.png")