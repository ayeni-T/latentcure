"""Summaries of the round-6 simulation results (latentcure 0.4.2): one CSV per study in <out>/.
Reads results6/<study>_*.csv and tables6/theory_variance.csv from the round-6 results folder.
Usage: python3 summarise6.py <round6 results folder> <out folder>"""
import sys, os, glob
import pandas as pd, numpy as np
from scipy.stats import chi2, norm
R6, OUT = sys.argv[1], sys.argv[2]
res = {s: pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{R6}/results6/{s}_*.csv"))], ignore_index=True)
       for s in ["S", "D", "L", "B", "X", "N", "T", "Z"]}
crit = chi2.ppf(0.95, 1); z = norm.ppf(0.975)
th = pd.read_csv(f"{R6}/tables6/theory_variance.csv")
os.makedirs(OUT, exist_ok=True)
def rate(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if len(x) == 0: return (np.nan, np.nan, 0)
    p = x.mean(); return (p, np.sqrt(p*(1-p)/len(x)), len(x))

# ---- S1, S2, S3 (summarize_cure.R definitions) ----
S = res["S"]; rows = []
for c, d in S.groupby("cell"):
    k = d.iloc[0]; tot = len(d)
    ok = (d.conv0 == 0) & (d.conv1 == 0) & np.isfinite(d.se_pois) & np.isfinite(d.LRT); e = d[ok]; R = len(e)
    bp = e.p0_pois.mean() - k.p0; sp = e.p0_pois.std(); bw = e.p0_work.mean() - k.p0; sw = e.p0_work.std()
    rej = (e.LRT > crit).mean()
    rows.append(dict(cell=c, study=k.study, n=k.n, p0=k.p0, u_tau=k.u_tau, rho=k.rho, true_lat=k.true_lat, fit_lat=k.fit_lat,
        reps=R, conv_rate=R/tot, mean_events=e.events.mean(), bias_pois=bp, sd_pois=sp, mean_se_pois=e.se_pois.mean(),
        cov_pois=(abs(e.p0_pois - k.p0) <= z*e.se_pois).mean(),
        cov_pois_cloglog=((e.lo_pois <= k.p0) & (k.p0 <= e.hi_pois)).mean(),
        bias_work=bw, sd_work=sw, cov_work=(abs(e.p0_work - k.p0) <= z*e.se_work).mean(),
        rmse_pois=np.sqrt(bp**2 + (R-1)/R*sp**2), rmse_work=np.sqrt(bw**2 + (R-1)/R*sw**2),
        reject=rej, mcse_reject=np.sqrt(rej*(1-rej)/R), atb=e.atb.mean(),
        score_na=(~np.isfinite(e.score)).mean(), R_obs_median=e.R_obs.median(), R_score_median=e.R_score.median(),
        bias_pois_all=d.p0_pois.mean() - k.p0))
SS = pd.DataFrame(rows)
ref = SS[SS.u_tau == 1][["study","n","p0","rho","true_lat","fit_lat","sd_pois"]].rename(columns={"sd_pois":"sd_full"})
SS = SS.merge(ref, how="left"); SS["IF_emp"] = SS.sd_pois / SS.sd_full
SS = SS.merge(th.rename(columns={"IF_P":"IF_asym"})[["p0","u_tau","IF_asym"]], how="left", on=["p0","u_tau"])
SS.loc[(SS.true_lat != "weibull") | (SS.rho != 0), "IF_asym"] = np.nan
SS = SS.sort_values("cell"); SS.to_csv(f"{OUT}/summary_S.csv", index=False)

# ---- single-arm (L, X; summarize2.R single()) ----
def single(d, k):
    ok0 = (d.conv0 == 0) & np.isfinite(d.se_pois); ok1 = (d.conv1 == 0) & np.isfinite(d.se_work)
    okL = ok0 & ok1 & np.isfinite(d.LRT); a = d[ok0]; b = d[ok1]
    rj = rate(d.LRT[okL] > crit)
    return dict(conv_pois=ok0.mean(), conv_nb=ok1.mean(), reps_LRT=okL.sum(), mean_events=d.events.mean(),
        bias_pois=a.p0_pois.mean() - k.p0, sd_pois=a.p0_pois.std(), mean_se_pois=a.se_pois.mean(),
        cover_wald=rate(abs(a.p0_pois - k.p0) <= z*a.se_pois)[0], cover_cloglog=rate((a.lo_pois <= k.p0) & (k.p0 <= a.hi_pois))[0],
        bias_work=b.p0_work.mean() - k.p0, sd_work=b.p0_work.std(), cover_cloglog_work=rate((b.lo_work <= k.p0) & (k.p0 <= b.hi_work))[0],
        reject_rho=rj[0], mcse_reject=rj[1], median_rho_hat=b.rho_hat.median(), atb=b.atb.mean(),
        LRT_gt20=(d.LRT[okL] > 20).mean(), max_ll1=b.ll1.max())
XS = pd.DataFrame([dict(cell=c, **{kk: d.iloc[0][kk] for kk in ["scenario","n","p0","u_tau","true_lat","fit_lat","law","cens"]}, **single(d, d.iloc[0]))
                   for c, d in res["X"].groupby("cell")])
ref = XS[XS.u_tau == 1][["scenario","n","p0","sd_pois"]].rename(columns={"sd_pois":"sd_full"})
XS = XS.merge(ref, how="left"); XS["IF_emp"] = XS.sd_pois / XS.sd_full
XS = XS.sort_values("cell"); XS.to_csv(f"{OUT}/summary_X.csv", index=False)
LS = pd.DataFrame([dict(cell=c, **{kk: d.iloc[0][kk] for kk in ["n","p0","target","u_tau","rho"]}, **single(d, d.iloc[0]))
                   for c, d in res["L"].groupby("cell")]).sort_values("cell")
LS.to_csv(f"{OUT}/summary_L.csv", index=False)

# ---- D ----
desD = pd.read_csv(f"{R6}/design6_D.csv"); rows = []
for c, d in res["D"].groupby("cell"):
    k = desD[desD.cell == c].iloc[0]; tot = len(d)
    e = d[(d.conv == 0) & np.isfinite(d.se)]; r = rate(e.reject); cv = rate(e.cover)
    rows.append(dict(cell=c, p00=k.p00, delta=k.delta, power=k.power, u_tau=k.u_tau, law=k.law, n=k.n, reps=len(e), conv_rate=len(e)/tot,
        reject=r[0], mcse_reject=r[1], cover=cv[0], bias_diff=e["diff"].mean() - k.delta, sd_diff=e["diff"].std(), mean_se=e.se.mean()))
DS = pd.DataFrame(rows).sort_values("cell"); DS.to_csv(f"{OUT}/summary_D.csv", index=False)

# ---- B ----
rows = []
for c, d in res["B"].groupby("cell"):
    k = d.iloc[0]; tot = len(d); e = d[np.isfinite(d.p_boot) & (d.B_used >= 0.95*499)]
    ra = rate(e.p_asym < 0.05); rb = rate(e.p_boot <= 0.05)
    rows.append(dict(cell=c, n=k.n, p0=k.p0, rho=k.rho, u_tau=k.u_tau, reps=len(e), usable=len(e)/tot, mean_B=e.B_used.mean(),
                     reject_asym=ra[0], mcse_asym=ra[1], reject_boot=rb[0], mcse_boot=rb[1]))
BS = pd.DataFrame(rows); BS.to_csv(f"{OUT}/summary_B.csv", index=False)

# ---- N ----
rows = []
for c, d in res["N"].groupby("cell"):
    k = d.iloc[0]
    for b in "ABCD":
        L = d[f"LRT_{b}"]; LC = d.LRT_C; ok = np.isfinite(L) & np.isfinite(LC); r = rate(L > crit)
        okc = np.isfinite(d[f"lo_{b}"]); atb = d[f"atb_{b}"] == 1
        cov = ((d[f"lo_{b}"] <= k.p0) & (k.p0 <= d[f"hi_{b}"]))
        rows.append(dict(cell=c, n=k.n, p0=k.p0, u_tau=k.u_tau, rho=k.rho, bounds=b, reject=rate((L > crit)[np.isfinite(L)])[0],
            at_bound=atb[np.isfinite(L)].mean(), decision_differs_vs_C=((L[ok] > crit) != (LC[ok] > crit)).mean(),
            q95_abs_dp0_vs_C=np.nanquantile(abs(d[f"p0_{b}"] - d.p0_C), 0.95), share_dp0_gt010=np.nanmean(abs(d[f"p0_{b}"] - d.p0_C) > 0.10),
            cover_interior=cov[okc & ~atb].mean(), cover_boundary=cov[okc & atb].mean(), n_boundary=(okc & atb).sum(),
            cover_pois=((d.lo_pois <= k.p0) & (k.p0 <= d.hi_pois))[np.isfinite(d.lo_pois)].mean()))
NS = pd.DataFrame(rows); NS.to_csv(f"{OUT}/summary_N.csv", index=False)

# ---- T ----
rows = []
for c, d in res["T"].groupby("cell"):
    k = d.iloc[0]; ob = d.atb_obs == 1
    sd = np.isfinite(d.p_boot_score)
    rows.append(dict(cell=c, n=k.n, p0=k.p0, cens=k.cens, reps=len(d), mean_events=d.events.mean(),
        size_asym=rate(d.p_asym <= 0.05)[0], size_boot=rate(d.p_boot <= 0.05)[0], size_score=rate((d.p_score <= 0.05)[np.isfinite(d.p_score)])[0],
        size_boot_score_cond=(d.p_boot_score[sd] <= 0.05).mean(), score_undefined=1 - sd.mean(),
        size_boot_score_uncond=((d.p_boot_score <= 0.05) & sd).mean(),
        obs_at_bound=ob.mean(), size_boot_obs_interior=(d.p_boot[~ob] <= 0.05).mean(), size_boot_obs_bound=(d.p_boot[ob] <= 0.05).mean(),
        boot_at_bound=d.boot_atb.mean()))
TS = pd.DataFrame(rows); TS.to_csv(f"{OUT}/summary_T.csv", index=False)

# ---- Z ----
rows = []
for c, d in res["Z"].groupby("cell"):
    k = d.iloc[0]; ok = np.isfinite(d.LRT) & np.isfinite(d.score); sd = np.isfinite(d.score)
    rows.append(dict(cell=c, n=k.n, p0=k.p0, u_tau=k.u_tau, rho=k.rho, dist=k.dist, reps=len(d), mean_events=d.events.mean(),
        reject_LRT=rate(d.LRT > crit)[0], score_undefined=1 - sd.mean(), reject_score_cond=(d.score[sd] > crit).mean(),
        reject_score_uncond=((d.score > crit) & sd).mean(), agree=((d.LRT[ok] > crit) == (d.score[ok] > crit)).mean(),
        cor_stat=np.corrcoef(d.LRT[ok], d.score[ok])[0,1] if ok.sum() > 2 else np.nan, median_R_score=d.R_score.median(), at_bound=(d.atb == 1).mean()))
ZS = pd.DataFrame(rows); ZS.to_csv(f"{OUT}/summary_Z.csv", index=False)
# spot checks against the current manuscript (S1 p0=0.5, u=0.8, n=1000: bias -0.004, cov 0.950, IF_emp 2.16, size 0.046, RMSE 0.035/0.146)
q = SS[(SS.study=="S1") & (SS.rho==0) & (SS.p0==0.5) & (SS.u_tau==0.8) & (SS.n==1000)]
print(q[["bias_pois","cov_pois","IF_emp","IF_asym","reject","rmse_pois","rmse_work"]].round(3).to_string(index=False))
print(XS[XS.scenario=="gengamma_fit"][["n","p0","u_tau","conv_nb","bias_pois","cover_wald","cover_cloglog","reject_rho","LRT_gt20","max_ll1"]].round(3).to_string(index=False))