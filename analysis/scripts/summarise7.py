#!/usr/bin/env python3
"""Summarise round-7 ARCTIC results (sim7.R, latentcure 0.4.2).
Usage: python3 summarise7.py <round7 dir (holds results7/ and design7_*.csv)> <truth_I.csv> <mixture_kl.csv> <outdir>"""
import sys, glob, os, numpy as np, pandas as pd
from scipy.stats import chi2, norm, ncx2
D, TRUTH_I, KL, OUT = sys.argv[1:5]; os.makedirs(OUT, exist_ok=True)
crit = chi2.ppf(0.95, 1); z = norm.ppf(0.975)
def load(s): return pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{D}/results7/{s}_*.csv"))], ignore_index=True)
def rate(x):
    x = pd.Series(x).dropna().astype(float); p = x.mean() if len(x) else np.nan
    return p, np.sqrt(p * (1 - p) / len(x)) if len(x) else np.nan
def save(df, name): df.to_csv(f"{OUT}/{name}.csv", index=False); print(f"\n== {name} ==\n" + df.round(4).to_string(index=False))

## M: mixture truth (rho = p0 - 1); Poisson fit vs working (negative-binomial) fit
M = load("M"); kl = pd.read_csv(KL); rows = []
for (c), d in M.groupby("cell"):
    k = d.iloc[0]; a = d[d.conv0 == 0]; b = d[d.conv1 == 0]; L = d.LRT[(d.conv0 == 0) & (d.conv1 == 0)]
    K = kl[(np.isclose(kl.p0, k.p0)) & (np.isclose(kl.u_tau, k.u_tau))]
    lam = 2 * k.n * K.KL.iloc[0] if len(K) else np.nan
    r, se = rate(L > crit)
    rows.append(dict(n=int(k.n), p0=k.p0, u_tau=k.u_tau, reps=len(d), conv_pois=(d.conv0 == 0).mean(), conv_work=(d.conv1 == 0).mean(),
        mean_events=d.events.mean(), bias_pois=a.p0_pois.mean() - k.p0, sd_pois=a.p0_pois.std(),
        cover_pois=rate((a.lo_pois <= k.p0) & (k.p0 <= a.hi_pois))[0],
        bias_work=b.p0_work.mean() - k.p0, sd_work=b.p0_work.std(), cover_work=rate((b.lo_work <= k.p0) & (k.p0 <= b.hi_work))[0],
        reject_LRT=r, mcse=se, power_KL=(1 - ncx2.cdf(crit, 1, lam)) if np.isfinite(lam) else np.nan,
        p0_limit_KL=K.p0_fit.iloc[0] if len(K) else np.nan, median_rho=b.rho_hat.median(), true_rho=k.p0 - 1, at_bound=b.atb.mean()))
save(pd.DataFrame(rows).sort_values(["u_tau", "n", "p0"], ascending=[False, True, True]), "M_mixture")

## L2: local alternatives at large n
L2 = load("L2"); rows = []
for c, d in L2.groupby("cell"):
    k = d.iloc[0]; ok = (d.conv0 == 0) & (d.conv1 == 0); r, se = rate(d.LRT[ok] > crit)
    rows.append(dict(n=int(k.n), p0=k.p0, rho=k.rho, target=k.target, reps=ok.sum(), reject=r, mcse=se,
                     mean_LRT=d.LRT[ok].mean(), at_bound=d.atb[ok].mean(), bias_pois=d.p0_pois[d.conv0 == 0].mean() - k.p0))
save(pd.DataFrame(rows).sort_values(["target", "p0", "n"]), "L2_local")

## A: model averaging over eight models in study-S3 settings (lognormal Poisson truth)
A = load("A"); rows = []
for c, d in A.groupby("cell"):
    k = d.iloc[0]; e = d[d.models > 0]
    rows.append(dict(n=int(k.n), p0=k.p0, u_tau=k.u_tau, reps=len(e), mean_models=e.models.mean(),
        cover_avg_wald=e.cover_avg.mean(), cover_avg_cloglog=e.cover_avg_cloglog.mean(), cover_selected=e.cover_sel.mean(),
        cover_env_dAIC2=e.cover_env2.mean(), cover_env_all=e.cover_envall.mean(),
        width_avg=e.width_avg.median(), width_selected=e.width_sel.median(), width_env2=e.width_env2.median(),
        bias_avg=e.p0_avg.mean() - k.p0, bias_selected=e.p0_sel.mean() - k.p0,
        sel_true_lat=(e.sel_lat == 2).mean(), sel_true_model=((e.sel_lat == 2) & (e.sel_law == 1)).mean()))
save(pd.DataFrame(rows).sort_values(["u_tau", "p0", "n"], ascending=[False, True, True]), "A_average")

## P: shared-latency joint fits with n from V_shared; C: accrual and dropout; Q: dispersed designs at multiples of (24)
def two(d, k, extra):
    e = d[(d.conv == 0) & np.isfinite(d.se)]; r, se = rate(e.reject)
    return dict(**extra, reps=len(e), reject=r, mcse=se, cover=rate(e.cover)[0], bias=e["diff"].mean() - k.delta,
                sd=e["diff"].std(), mean_se=e.se.mean())
P = load("P"); rows = []
for c, d in P.groupby("cell"):
    k = d.iloc[0]; x = two(d, k, dict(law=k.law, p00=k.p00, delta=k.delta, power=k.power, u_tau=k.u_tau, n=int(k.n), n_separate=int(k.n_separate)))
    x["at_bound"] = d.atb.mean() if k.law == "nb" else np.nan; rows.append(x)
save(pd.DataFrame(rows).sort_values(["law", "delta", "power", "p00", "u_tau"]), "P_shared")
C = load("C"); save(pd.DataFrame([two(d, d.iloc[0], dict(p00=d.iloc[0].p00, delta=d.iloc[0].delta, u_f=d.iloc[0].u_f, dropout=d.iloc[0].lam,
     accrual=d.iloc[0].a, followup=d.iloc[0].f, duration=d.iloc[0].duration, n=int(d.iloc[0].n), n_admin=int(d.iloc[0].n_admin)))
     for c, d in C.groupby("cell")]).sort_values(["delta", "p00", "u_f", "dropout"], ascending=[False, True, True, True]), "C_accrual")
Q = load("Q"); save(pd.DataFrame([two(d, d.iloc[0], dict(p00=d.iloc[0].p00, delta=d.iloc[0].delta, u_tau=d.iloc[0].u_tau, mult=d.iloc[0].mult,
     n24=int(d.iloc[0].n24), n=int(d.iloc[0].n))) for c, d in Q.groupby("cell")]).sort_values(["delta", "p00", "u_tau", "mult"],
     ascending=[False, True, True, True]), "Q_dispersed")

## W: study S1 with lognormal latency, administrative or uniform censoring
W = load("W"); rows = []
for c, d in W.groupby("cell"):
    k = d.iloc[0]; a = d[d.conv0 == 0]; ok = (d.conv0 == 0) & (d.conv1 == 0); r, se = rate(d.LRT[ok] > crit)
    rows.append(dict(n=int(k.n), p0=k.p0, u_tau=k.u_tau, cens=k.cens, reps=len(d), conv_pois=(d.conv0 == 0).mean(),
        conv_work=(d.conv1 == 0).mean(), bias_pois=a.p0_pois.mean() - k.p0, sd_pois=a.p0_pois.std(), mean_se=a.se_pois.mean(),
        cover_cloglog=rate((a.lo_pois <= k.p0) & (k.p0 <= a.hi_pois))[0], reject_rho=r, mcse=se, at_bound=d.atb[ok].mean()))
save(pd.DataFrame(rows).sort_values(["cens", "u_tau", "p0", "n"], ascending=[True, False, True, True]), "W_lognormal")

## R: refits of the study-T data with other parameterizations of rho
R = load("R"); rows = []
for c, d in R.groupby("cell"):
    k = d.iloc[0]; base = d.ll1_default
    x = dict(n=int(k.n), p0=k.p0, cens=k.cens, reps=len(d), reject_default=rate(2 * (d.ll1_default - d.ll0).clip(lower=0) > crit)[0],
             at_bound_default=d.atb_default.mean())
    for m in ["wide", "multi", "rho", "asinh"]:
        ll = d[f"ll1_{m}"]; ok = np.isfinite(ll) & np.isfinite(base)
        x[f"reject_{m}"] = rate(2 * (ll[ok] - d.ll0[ok]).clip(lower=0) > crit)[0]
        x[f"higher_{m}"] = (ll[ok] > base[ok] + 1e-3).mean()
        x[f"decision_differs_{m}"] = ((2 * (ll[ok] - d.ll0[ok]) > crit) != (2 * (base[ok] - d.ll0[ok]) > crit)).mean()
        x[f"maxabs_dp0_{m}"] = (d[f"p0_{m}"] - d.p0_default).abs()[ok].max()
    rows.append(x)
save(pd.DataFrame(rows).sort_values(["cens", "p0", "n"]), "R_reparam")

## I: data simulated from the fitted Wilms and BMT models, truncated follow-up
I = load("I"); tr = pd.read_csv(TRUTH_I); rows = []
for ds, d in I.groupby("dataset"):
    nb = max(int(c.split("_")[1]) for c in d.columns if c.startswith("tau_"))
    long = pd.concat([pd.DataFrame({"rep": d.rep, "tau": d[f"tau_{b}"], "pattern": d[f"pattern_{b}"], "p0": d[f"p0_{b}"],
                      "se": d[f"se_{b}"], "u": d[f"u_trunc_{b}"], "IF_pred": d[f"IF_pred_{b}"], "conv": d[f"conv_{b}"]})
                      for b in range(1, nb + 1)], ignore_index=True)
    full = long[np.isinf(long.tau)].groupby("pattern").p0.var()
    for (tau, pat), e in long.groupby(["tau", "pattern"]):
        t = tr[(tr.dataset == ds) & (tr.pattern == pat)].iloc[0]; ok = e[(e.conv == 0) & np.isfinite(e.p0)]
        rows.append(dict(dataset=ds, tau=tau, pattern=int(pat), n=int(t.n), true_p0=t.p0, true_u=np.nan if np.isinf(tau) else np.nan,
            reps=len(ok), bias=ok.p0.mean() - t.p0, sd=ok.p0.std(), mean_se=ok.se.mean(),
            u_trunc_median=ok.u.median(), IF_pred_median=ok.IF_pred.median(), IF_pred_missing=ok.IF_pred.isna().mean(),
            IF_empirical=np.sqrt(ok.p0.var() / full.loc[pat])))   # SE ratio, as IF in (23)
Idf = pd.DataFrame(rows).drop(columns="true_u"); save(Idf, "I_inflation")

## E: E1684 bootstrap, 1000 resamples stratified by arm
E = load("E"); LATS = ["weibull", "lognormal", "loglogistic", "gengamma"]; MODELS = [(l, w) for l in LATS for w in ["poisson", "nb"]]
aic = np.column_stack([E[f"aic_{l}_{w}"] for l, w in MODELS]); ok = np.isfinite(aic).all(1)
dA = aic - np.nanmin(aic, 1, keepdims=True); w = np.exp(-dA / 2); w = w / np.nansum(w, 1, keepdims=True)
rows = []
for q in ["dp0", "dS5"]:
    X = np.column_stack([E[f"{q}_{l}_{w_}"] for l, w_ in MODELS]); avg = np.nansum(w * X, 1)[ok]
    sel = X[np.arange(len(X)), np.nanargmin(np.where(np.isfinite(aic), aic, np.inf), 1)][ok]
    rows.append(dict(quantity=q, resamples=ok.sum(), boot_mean_avg=avg.mean(), boot_se_avg=avg.std(ddof=1),
                     pct_lo_avg=np.quantile(avg, 0.025), pct_hi_avg=np.quantile(avg, 0.975),
                     boot_se_selected=sel.std(ddof=1), pct_lo_selected=np.quantile(sel, 0.025), pct_hi_selected=np.quantile(sel, 0.975)))
save(pd.DataFrame(rows), "E_average_boot")
selc = pd.Series(np.nanargmin(np.where(np.isfinite(aic), aic, np.inf), 1)[ok]).map(lambda i: f"{MODELS[i][0]}_{MODELS[i][1]}")
save(pd.DataFrame(dict(model=[f"{l}_{w_}" for l, w_ in MODELS], mean_weight=np.nanmean(w[ok], 0),
     share_selected=[(selc == f"{l}_{w_}").mean() for l, w_ in MODELS],
     share_at_bound=[E[f"atb_{l}_{w_}"].mean() for l, w_ in MODELS])), "E_selection")
rows = []
for l in LATS:
    t10 = E[f"tau10_{l}"]; t25 = E[f"tau25_{l}"]; IF = E[f"IF_obs_{l}"]; u = E[f"u_obs_{l}"]
    rows.append(dict(latency=l, resamples=t10.notna().sum(), tau10_median=t10.median(), tau10_q05=t10.quantile(0.05),
        tau10_q95=t10.quantile(0.95), share_tau10_gt15=(t10 > 15).mean(), tau25_median=t25.median(), share_tau25_gt15=(t25 > 15).mean(),
        u_obs_median=u.median(), u_obs_q05=u.quantile(0.05), IF_obs_median=IF.median(), IF_obs_q95=IF.quantile(0.95)))
save(pd.DataFrame(rows), "E_followup_boot")
