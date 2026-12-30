"""Build the LaTeX tables added in round 7 (main text and Supplement) and numbers7.json from the round-7
ARCTIC summaries (summarise7.py) and the local analyses (local7.R, local8.R), all with latentcure 0.4.2.
Companion to make_tables6.py, which builds the round-6 tables; same formatting rules.
Usage: python3 make_tables7.py <sum7 dir> <local7 dir> <out dir>"""
import sys, os, json, math
import numpy as np, pandas as pd
S7, L7, OUT = sys.argv[1:4]
TAB = os.path.join(OUT, "tables"); os.makedirs(TAB, exist_ok=True); NUM = {}

def f(x, d=3, sign=True):
    if x is None or (isinstance(x, float) and (math.isnan(x) or math.isinf(x))): return "---"
    s = f"{x:.{d}f}"
    if s.startswith("-"):
        if float(s) == 0: s = s[1:]
        else: return f"$-${s[1:]}" if sign else s
    return s
def n0(x): return "---" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{int(round(x))}"  # plain, as in make_tables6
def big(x, d=1):
    if x is None or (isinstance(x, float) and math.isnan(x)): return "---"
    if x >= 1e4: e = int(math.floor(math.log10(x))); return f"${x / 10**e:.1f}\\times10^{{{e}}}$"
    return f(x, d)
def write(name, rows):  # a row ending in \addlinespace gets it after the row end
    out = [(r[:-len(r"\addlinespace")] + r"\\\addlinespace") if r.endswith(r"\addlinespace") else r + r"\\" for r in rows]
    open(os.path.join(TAB, name + ".tex"), "w").write("\n".join(out) + "\n")
def put(k, v): NUM[k] = v
def rd(p): return pd.read_csv(os.path.join(p))
LAT = {"weibull": "Weibull", "lognormal": "Lognormal", "loglogistic": "Log-logistic", "gengamma": "Gen.\\ gamma"}
LAW = {"poisson": "Poisson", "nb": "Dispersed"}

# ---------------- main: latency-family design table (Nadarajah 3) ----------------
d = rd(f"{L7}/design_latency_family.csv"); us = [0.7, 0.8, 0.9, 0.95, 1.0]; rows = []
for lat in ["weibull", "lognormal", "loglogistic"]:
    for law in ["poisson", "nb"]:
        x = d[(d.latency == lat) & (d.law == law)]
        if not len(x): continue
        cells = [n0(x[(np.isclose(x.p00, p)) & (np.isclose(x.u_tau, u))].n.iloc[0]) for p in [0.2, 0.4] for u in us]
        rows.append(" & ".join([LAT[lat] if law == "poisson" else "", LAW[law]] + cells[:5] + [""] + cells[5:]))
write("tab7_family", rows); put("family", d.to_dict("records"))

# ---------------- main: mixture truth (study M) ----------------
M = rd(f"{S7}/M_mixture.csv"); rows = []
for u in [1.0, 0.8]:
    for n in [1500, 5000]:
        for _, r in M[(np.isclose(M.u_tau, u)) & (M.n == n)].sort_values("p0").iterrows():
            rows.append(" & ".join([f(u, 1) if (n == 1500 and np.isclose(r.p0, 0.2)) else "", n0(n) if np.isclose(r.p0, 0.2) else "",
                f(r.p0, 1), f(r.bias_pois), f(r.cover_pois), f(r.bias_work), f(r.cover_work), f(r.p0_limit_KL), f(r.reject_LRT), f(r.power_KL)]))
        if not (u == 0.8 and n == 5000): rows[-1] += r"\addlinespace"
write("tab7_mix", rows); put("M", M.to_dict("records"))
kl = rd(f"{L7}/mixture_kl.csv"); put("KL", kl.to_dict("records"))
write("supp7_kl", [" & ".join([f(r.u_tau, 1), f(r.p0, 1), f"{r.KL:.2e}".replace("e-0", "\\times10^{-").replace("e-", "\\times10^{-") + "}" if False else f"{r.KL*1e4:.2f}",
        n0(r.n80), f(r.p0_fit), f(r.bias)]) for _, r in kl.sort_values(["u_tau", "p0"], ascending=[False, True]).iterrows()])

# ---------------- supplement: L2, A, W, R ----------------
L2 = rd(f"{S7}/L2_local.csv"); put("L2", L2.to_dict("records"))
write("supp7_L2", [" & ".join([f(r.target, 1), f(r.p0, 1), n0(r.n), f(r.rho), f"{f(r.reject)} ({f(r.mcse)})", f(r.mean_LRT, 2), f(r.at_bound)])
                   for _, r in L2.sort_values(["target", "p0", "n"]).iterrows()])
A = rd(f"{S7}/A_average.csv"); put("A", A.to_dict("records"))
write("supp7_A", [" & ".join([f(r.u_tau, 1), f(r.p0, 1), n0(r.n), f(r.cover_selected), f(r.cover_avg_wald), f(r.cover_avg_cloglog), f(r.cover_env_dAIC2),
        f(r.cover_env_all), f(r.width_selected), f(r.width_avg), f(r.width_env2), f(r.sel_true_lat), f(r.sel_true_model)])
        for _, r in A.sort_values(["u_tau", "p0", "n"], ascending=[False, True, True]).iterrows()])
W = rd(f"{S7}/W_lognormal.csv"); put("W", W.to_dict("records"))
write("supp7_W", [" & ".join([{"admin": "Admin.", "uniform": "Uniform"}[r.cens], f(r.u_tau, 2), f(r.p0, 1), n0(r.n), f(r.conv_work), f(r.bias_pois), f(r.sd_pois),
        f(r.mean_se), f(r.cover_cloglog), f"{f(r.reject_rho)} ({f(r.mcse)})", f(r.at_bound)])
        for _, r in W.sort_values(["cens", "u_tau", "p0", "n"], ascending=[True, False, True, True]).iterrows()])
R = rd(f"{S7}/R_reparam.csv"); put("R", R.to_dict("records"))
write("supp7_R", [" & ".join([{"fixed": "Fixed", "km": "Rev.\\ KM"}[r.cens], f(r.p0, 1), n0(r.n), f(r.at_bound_default), f(r.reject_default)]
        + [f(r[f"reject_{m}"]) for m in ["wide", "multi", "rho", "asinh"]] + [f(r[f"higher_{m}"]) for m in ["wide", "multi", "rho", "asinh"]]
        + [f(max(r[f"decision_differs_{m}"] for m in ["wide", "multi", "rho", "asinh"]))]) for _, r in R.iterrows()])

# ---------------- supplement: design studies P, C, Q ----------------
P = rd(f"{S7}/P_shared.csv"); put("P", P.to_dict("records"))
rows = []
for law in ["poisson", "nb"]:
    for _, r in P[P.law == law].sort_values(["delta", "power", "p00", "u_tau"], ascending=[False, True, True, True]).iterrows():
        rows.append(" & ".join([LAW[law], f(r.delta, 2), f(r.power, 1), f(r.p00, 1), f(r.u_tau, 1), n0(r.n), n0(r.n_separate),
            f"{f(r.reject)} ({f(r.mcse)})", f(r.cover), f(r.bias), f(r.sd), f(r.mean_se), "---" if law == "poisson" else f(r.at_bound)]))
write("supp7_P", rows)
C = rd(f"{S7}/C_accrual.csv"); put("C", C.to_dict("records"))
write("supp7_C", [" & ".join([f(r.delta, 2), f(r.p00, 1), f(r.u_f, 1), f(r.dropout, 1), f(r.accrual, 2), f(r.duration, 2), n0(r.n), n0(r.n_admin),
        f"{f(r.reject)} ({f(r.mcse)})", f(r.cover), f(r.sd), f(r.mean_se)]) for _, r in C.iterrows()])
Q = rd(f"{S7}/Q_dispersed.csv"); put("Q", Q.to_dict("records"))
write("supp7_Q", [" & ".join([f(r.delta, 2), f(r.p00, 1), f(r.u_tau, 1), f(r.mult, 2), n0(r.n24), n0(r.n), f"{f(r.reject)} ({f(r.mcse)})", f(r.cover),
        f(r.sd), f(r.mean_se)]) for _, r in Q.iterrows()])
ad = rd(f"{L7}/design_accrual_dropout.csv"); put("accrual", ad.to_dict("records")); rows = []
for (p, u, a), x in ad.groupby(["p00", "u_min", "accrual"]):
    rows.append(" & ".join([f(p, 1), f(u, 1), f(a, 2), f(x.duration.iloc[0], 2)] + [n0(x[np.isclose(x.dropout, l)].n.iloc[0]) for l in [0, 0.05, 0.1]]))
write("supp7_accrual", rows)
ep = rd(f"{L7}/e1684_endpoints.csv"); put("endpoints", ep.to_dict("records"))

# ---------------- supplement: study I ----------------
I = rd(f"{S7}/I_inflation.csv"); I = I[np.isfinite(I.tau)]; tr = rd(f"{S7}/truth_I.csv"); put("I", I.to_dict("records"))
I["ratio"] = I.IF_pred_median / I.IF_empirical
for ds in ["Wilms", "BMT"]:
    x = I[I.dataset == ds]; put(f"I_ratio_{ds}", [float(x.ratio.min()), float(x.ratio.median()), float(x.ratio.max())])
    for lo in [0.8]:
        y = x[x.u_trunc_median >= lo]; put(f"I_ratio_{ds}_u{lo}", [float(y.ratio.min()), float(y.ratio.max())] if len(y) else [])
write("supp7_I", [" & ".join([r.dataset if (r.pattern == 1) else "", f(r.tau, 1) if r.pattern == 1 else "", str(int(r.pattern)), n0(r.n), f(r.true_p0),
        f(r.bias), f(r.sd), f(r.mean_se), f(r.u_trunc_median), f(r.IF_pred_median, 2), f(r.IF_empirical, 2), f(r.IF_pred_missing)])
        for _, r in I.sort_values(["dataset", "tau", "pattern"], ascending=[False, True, True]).iterrows()])

# ---------------- supplement: clinical diagnostics ----------------
np_ = rd(f"{L7}/followup_tests_np.csv"); put("np", np_.to_dict("records"))
def lbl(g): return "All" if g == "all" else g.replace("unfav=1", "Unfavorable").replace("unfav=0", "Favorable").replace("trt=0", "Observation").replace("trt=1", "Interferon").replace("grp=", "")
def pe(x): return f"{x:.3f}" if x >= 1e-3 else f"$<10^{{-3}}$"
write("supp7_np", [" & ".join([r.dataset if r.group == "all" else "", lbl(r.group), n0(r.n), n0(r.events), f(r.t_max, 2), f(r.t_event_max, 2), f(r.q_n, 4), pe(r.alpha_n),
        f(r.p_n), f(r.p_G), f(r.T_n, 4), f(r.p_value)]) for _, r in np_.iterrows()])
ut = rd(f"{L7}/u_tau_eight_models.csv"); g = ut.groupby(["dataset", "law"]).u_tau.agg(["min", "max"]).reset_index(); put("utau_range", g.to_dict("records"))
sp = rd(f"{L7}/spline_cure.csv"); put("spline", sp.to_dict("records")); sc = rd(f"{L7}/spline_contrast_e1684.csv"); put("spline_contrast", sc.to_dict("records"))
write("supp7_spline", [" & ".join([r.dataset, str(int(r.df)), f(r.AIC, 1), r.pattern.replace("unfav=1", "unfav.").replace("unfav=0", "fav.").replace(",stage=", ", stage ").replace("grp=", "").replace("trt=0", "observation").replace("trt=1", "interferon"),
        f(r.p0), f"({f(r.lower)}, {f(r.upper)})"]) for _, r in sp[sp.df == 4].iterrows()])
write("supp7_spline_c", [" & ".join([str(int(r.df)), {"p0": "$\\Delta p_0$", "S2": "$\\Delta S(2)$", "S5": "$\\Delta S(5)$", "S9": "$\\Delta S(9)$"}[r.quantity],
        f(r.difference), f(r.se), f"({f(r.lower)}, {f(r.upper)})"]) for _, r in sc.iterrows()])
pr = rd(f"{L7}/e1684_rho_profile.csv"); put("rho_profile", pr.to_dict("records")); rows = []
for rho in sorted(pr.rho.unique()):
    x = pr[np.isclose(pr.rho, rho)]; c = []
    for lat in ["weibull", "lognormal", "loglogistic", "gengamma"]:
        y = x[x.latency == lat].iloc[0]; c += [f(y["diff"]), f"({f(y.lo)}, {f(y.hi)})", f(y.lr_vs_max, 2)]
    rows.append(" & ".join([f"{rho:g}".replace("-", "$-$")] + c))
write("supp7_rho", rows)
ie = rd(f"{L7}/expected_vs_observed_info.csv"); put("info_exp", ie.to_dict("records"))
write("supp7_info", [" & ".join([LAT[r.latency], f(r.R_expected, 4), f(r.R_obs_poisson, 4), f(r.R_obs_dispersed, 4)]) for _, r in ie.iterrows()])
rk = rd(f"{L7}/RK_compounded.csv"); put("RK", rk.to_dict("records"))
write("supp7_RK", [" & ".join([LAT[lat]] + [f(abs(v) if abs(v) < 5e-5 else v, 4) for v in rk[rk.latency == lat].sort_values("u_tau").R_K]) for lat in ["weibull", "lognormal", "loglogistic"]])
ct = rd(f"{L7}/cutoff_T.csv"); put("cutoff", ct.to_dict("records")); rows = []
for c, x in ct.groupby("cell"):
    k = x.iloc[0]; cells = []
    for cu in [0.7, 0.8, 0.9, 0.95]:
        y = x[np.isclose(x.cutoff, cu)].iloc[0]; cells += [f(y.inconclusive), f(y.reject_cond)]
    rows.append(" & ".join([{"fixed": "Fixed", "km": "Rev.\\ KM"}[k.cens], f(k.p0, 1), n0(k.n)] + cells))
write("supp7_cutoff", rows)
cal = rd(f"{L7}/design_calendar.csv"); put("calendar", cal.to_dict("records")); yrs = [3, 5, 7, 10, 15, 20, 30]; rows = []
for lat in ["weibull", "lognormal", "loglogistic", "gengamma"]:
    x = cal[cal.latency == lat]
    rows.append(" & ".join([LAT[lat], f(x.p00.iloc[0]), f(x.S2.iloc[0]), f(x.S5.iloc[0]), "$u_\\tau$"] + [f(x[x.years == y].u_tau.iloc[0]) for y in yrs]))
    rows.append(" & ".join(["", "", "", "", "$n$"] + [n0(x[x.years == y].n_delta10.iloc[0]) for y in yrs]))
write("supp7_calendar", rows)

# ---------------- E1684: model averaging and bootstrap (study E) ----------------
mw = rd(f"{L7}/e1684_model_weights.csv"); ma = rd(f"{L7}/e1684_model_average.csv"); eb = rd(f"{S7}/E_average_boot.csv")
es = rd(f"{S7}/E_selection.csv"); ef = rd(f"{S7}/E_followup_boot.csv")
put("E_weights", mw.to_dict("records")); put("E_average", ma.to_dict("records")); put("E_boot", eb.to_dict("records"))
put("E_selection", es.to_dict("records")); put("E_followup", ef.to_dict("records"))
rows = []
for _, r in mw.iterrows():
    s = es[es.model == f"{r.latency}_{r.law}"].iloc[0]
    rows.append(" & ".join([LAT[r.latency] if r.law == "poisson" else "", LAW[r.law], f(r.dAIC, 2), f(r.w), f(r.dp0), f(r.dS5), f(s.mean_weight), f(s.share_selected), f(s.share_at_bound)]))
write("supp7_Eweights", rows)
q = {r.quantity: r for _, r in ma.iterrows()}; b = {r.quantity: r for _, r in eb.iterrows()}
write("supp7_Eavg", [" & ".join([lab, f(q[k].estimate), f(q[k].se_buckland), f"({f(q[k].lower)}, {f(q[k].upper)})", f(b[bk].boot_se_avg),
        f"({f(b[bk].pct_lo_avg)}, {f(b[bk].pct_hi_avg)})", f"({f(q[k].env_lower)}, {f(q[k].env_upper)})", f(b[bk].boot_se_selected),
        f"({f(b[bk].pct_lo_selected)}, {f(b[bk].pct_hi_selected)})"])
        for lab, k, bk in [("$\\Delta p_0$", "cure_fraction_difference", "dp0"), ("$\\Delta S(5)$", "survival5_difference", "dS5")]])
write("supp7_Efollow", [" & ".join([LAT[r.latency], n0(r.resamples), f(r.tau10_median, 1), f"{f(r.tau10_q05, 1)}--{big(r.tau10_q95)}", f(r.share_tau10_gt15),
        f(r.tau25_median, 1), f(r.share_tau25_gt15), f(r.u_obs_median), f(r.u_obs_q05), f(r.IF_obs_median, 2), f(r.IF_obs_q95, 2)]) for _, r in ef.iterrows()])

json.dump(NUM, open(os.path.join(OUT, "numbers7.json"), "w"), indent=1, default=float)
print("tables:", sorted(x for x in os.listdir(TAB) if x.startswith(("tab7", "supp7"))))
