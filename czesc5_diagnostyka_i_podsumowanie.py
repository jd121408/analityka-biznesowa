
from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
import mi_engine as mi

WORK_DIR = Path(".")
DATA_FILE = WORK_DIR / "ka02.csv"
OUT_DIR = WORK_DIR / "wyniki_5"

M = 500
SEED = 2012
OUT_DIR.mkdir(exist_ok=True)
pd.set_option("display.width", 200, "display.max_columns", 20,
              "display.float_format", lambda v: f"{v:,.4f}")

df = pd.read_csv(DATA_FILE)
df["chg"] = df["y_t2"] - df["y_t1"]

# 1. Zestawienie CC (MCAR) oraz MI MAR (model wspólny vs osobny by="trt")
res_cc = mi.complete_case(df)
imps_shared = mi.impute(df, m=M, seed=SEED, delta=0.0, by=None)
res_mar_shared = mi.analyze(imps_shared)
imps_by = mi.impute(df, m=M, seed=SEED, delta=0.0, by="trt")
res_mar_by = mi.analyze(imps_by)

key_params = ["LSM trt=1", "LSM trt=2", "LSM diff 1-2"]
cols_est = ["estimate", "se", "ci_low", "ci_high", "df", "t", "p"]

comp_tab = pd.concat({
    "CC (MCAR)": res_cc.loc[key_params, cols_est],
    "MI MAR (wspolny)": res_mar_shared.loc[key_params, cols_est],
    "MI MAR (osobny by=trt)": res_mar_by.loc[key_params, cols_est]
}, axis=1)

print("1. POROWNANIE MODELI:")
print(comp_tab.to_string(), "\n")
comp_tab.to_csv(OUT_DIR / "porownanie_cc_mar_warianty.csv")

# 2. Miary diagnostyczne Rubina
diag_cols = ["within", "between", "total", "r", "gamma", "lambda_", "efficiency"]
diag_tab = pd.concat({
    "MI MAR (wspolny)": res_mar_shared.loc[key_params, diag_cols],
    "MI MAR (osobny by=trt)": res_mar_by.loc[key_params, diag_cols]
}, axis=1)
print("2. MIARY DIAGNOSTYCZNE RUBINA:")
print(diag_tab.to_string(), "\n")
diag_tab.to_csv(OUT_DIR / "diagnostyka_rubin.csv")

# 3. Porównanie rozkładów wartości obserwowanych i imputowanych
all_shared = pd.concat(imps_shared, ignore_index=True)
all_by = pd.concat(imps_by, ignore_index=True)

dist_rows = []
for g in [1, 2]:
    obs_vals = df.loc[(df["trt"] == g) & (df["y_t2"].notna()), "chg"]
    imp_sh_vals = all_shared.loc[(all_shared["trt"] == g) & (all_shared["imp"] == 1), "chg"]
    imp_by_vals = all_by.loc[(all_by["trt"] == g) & (all_by["imp"] == 1), "chg"]
    ks_sh = stats.ks_2samp(obs_vals, imp_sh_vals)
    ks_by = stats.ks_2samp(obs_vals, imp_by_vals)
    dist_rows.append({
        "grupa_trt": g,
        "obs_mean": obs_vals.mean(), "obs_sd": obs_vals.std(),
        "imp_shared_mean": imp_sh_vals.mean(), "imp_shared_sd": imp_sh_vals.std(),
        "ks_stat_shared": ks_sh.statistic, "ks_p_shared": ks_sh.pvalue,
        "imp_by_mean": imp_by_vals.mean(), "imp_by_sd": imp_by_vals.std(),
        "ks_stat_by": ks_by.statistic, "ks_p_by": ks_by.pvalue
    })

dist_df = pd.DataFrame(dist_rows).set_index("grupa_trt")
print("3. POROWNANIE ROZKLADOW:")
print(dist_df.to_string(), "\n")
dist_df.to_csv(OUT_DIR / "porownanie_rozkladow_obs_imp.csv")

# 4. Wykres 1: Stabilność estymacji względem liczby imputacji m
m_grid = np.unique(np.concatenate([np.arange(5, 50, 5), np.arange(50, M + 1, 10)]))
stab_est, stab_low, stab_high, stab_se = [], [], [], []
fits_shared = [mi.ancova(d) for d in imps_shared]
vcom = fits_shared[0]["df_resid"]
q_all = [f["est"]["LSM diff 1-2"] for f in fits_shared]
u_all = [f["var"]["LSM diff 1-2"] for f in fits_shared]

for m_cur in m_grid:
    r_cur = mi.rubin(q_all[:m_cur], u_all[:m_cur], vcom=vcom)
    stab_est.append(r_cur["estimate"])
    stab_low.append(r_cur["ci_low"])
    stab_high.append(r_cur["ci_high"])
    stab_se.append(r_cur["se"])

fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
ax[0].plot(m_grid, stab_est, color="#2b5c8f", lw=2, label="Oszacowanie β₁ (MI)")
ax[0].fill_between(m_grid, stab_low, stab_high, color="#2b5c8f", alpha=0.18, label="95% przedział ufności")
ax[0].axhline(res_mar_shared.loc["LSM diff 1-2", "estimate"], color="k", ls="--", lw=1, label=f"Wartość końcowa (m={M})")
ax[0].set(title="Stabilność oceny β₁ i 95% CI względem liczby imputacji m", xlabel="Liczba imputacji (m)", ylabel="Efekt leczenia β₁")
ax[0].grid(alpha=0.25); ax[0].legend(loc="lower right")

ax[1].plot(m_grid, stab_se, color="#c44e52", lw=2, label="Błąd standardowy SE(β₁)")
ax[1].axhline(res_mar_shared.loc["LSM diff 1-2", "se"], color="k", ls="--", lw=1, label=f"SE końcowe (m={M})")
ax[1].set(title="Stabilność błędu standardowego SE(β₁) względem m", xlabel="Liczba imputacji (m)", ylabel="SE(β₁)")
ax[1].grid(alpha=0.25); ax[1].legend(loc="upper right")
fig.tight_layout()
fig.savefig(OUT_DIR / "diag_stabilnosc_m.png", dpi=140)
plt.close(fig)

# 5. Wykres 2: Porównanie rozkładów gęstości
fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
for idx, g in enumerate([1, 2]):
    ax_g = axes[idx]
    obs_g = df.loc[(df["trt"] == g) & (df["y_t2"].notna()), "chg"]
    imp_sh_g = all_shared.loc[(all_shared["trt"] == g) & (all_shared["imp"] == 1), "chg"]
    imp_by_g = all_by.loc[(all_by["trt"] == g) & (all_by["imp"] == 1), "chg"]
    grid_x = np.linspace(-9, 9, 300)
    ax_g.plot(grid_x, stats.gaussian_kde(obs_g)(grid_x), color="black", lw=2.2, label=f"Obserwowane (SD={obs_g.std():.2f})")
    ax_g.plot(grid_x, stats.gaussian_kde(imp_sh_g)(grid_x), color="#2b5c8f", lw=2, ls="--", label=f"Model wspólny (SD={imp_sh_g.std():.2f})")
    ax_g.plot(grid_x, stats.gaussian_kde(imp_by_g)(grid_x), color="#2e8b57", lw=2, ls=":", label=f"Model osobny (SD={imp_by_g.std():.2f})")
    ax_g.set(title=f"Grupa TRT = {g}", xlabel="Zmiana CHG", ylabel="Gęstość" if idx == 0 else "")
    ax_g.grid(alpha=0.25); ax_g.legend(fontsize=8.5)
fig.tight_layout()
fig.savefig(OUT_DIR / "diag_rozklady_obs_vs_imp.png", dpi=140, bbox_inches="tight")
plt.close(fig)