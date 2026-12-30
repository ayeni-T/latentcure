"""Build every LaTeX table of the main text and the Supplement, and numbers.json, from the
round-6 results (latentcure 0.4.2). One source of unrounded values, so main-text and
supplement entries cannot disagree.

Inputs : results/sum6/summary_*.csv   (simulation summaries, computed from round-6 raw results)
         paper/round6res/tables6/*.csv (clinical analyses from real6.R and boot6.R)
         paper/round6res/compare6_summary.csv (paired comparison with the archived results)
Output : paper/ms2/tables/*.tex, paper/ms2/numbers.json
Usage  : python3 make_tables6.py <sum6 dir> <tables6 dir> <round6res dir> <out dir>
"""
import sys, os, json, math
import numpy as np, pandas as pd

SUM, T6, R6, OUT = sys.argv[1:5]
TAB = os.path.join(OUT, "tables"); os.makedirs(TAB, exist_ok=True)
NUM = {}

# ---------------------------------------------------------------- formatting
def f(x, d=3, sign=True):
    """Fixed decimals; LaTeX minus; '---' for missing."""
    if x is None or (isinstance(x, float) and (math.isnan(x) or math.isinf(x))):
        return "---"
    s = f"{x:.{d}f}"
    if s.startswith("-"):
        if float(s) == 0:  # -0.000 -> 0.000
            s = s[1:]
        else:
            return f"$-${s[1:]}" if sign else s
    return s

def pv(p):
    if p is None or (isinstance(p, float) and math.isnan(p)): return "---"
    if p < 1e-8: return "$<10^{-8}$"
    if p < 1e-5: return "$<10^{-5}$"
    if p < 1e-3: return "$<10^{-3}$"
    if p < 0.001: return f"{p:.4f}"
    return f"{p:.3f}"

def n0(x): return f"{int(round(x))}"

def write(name, body):
    with open(os.path.join(TAB, name + ".tex"), "w") as fh: fh.write(body)

def rng(a, d=3):  # "lo--hi"
    a = np.asarray(a, float); a = a[~np.isnan(a)]
    return f"{f(a.min(),d,False)}--{f(a.max(),d,False)}"

def put(key, val): NUM[key] = val

LATNAME = {"weibull": "Weibull", "lognormal": "lognormal", "loglogistic": "log-logistic", "gengamma": "gen.\\ gamma"}

# ---------------------------------------------------------------- read
S = pd.read_csv(f"{SUM}/summary_S.csv"); X = pd.read_csv(f"{SUM}/summary_X.csv")
D = pd.read_csv(f"{SUM}/summary_D.csv"); L = pd.read_csv(f"{SUM}/summary_L.csv")
B = pd.read_csv(f"{SUM}/summary_B.csv"); N = pd.read_csv(f"{SUM}/summary_N.csv")
Tt = pd.read_csv(f"{SUM}/summary_T.csv"); Z = pd.read_csv(f"{SUM}/summary_Z.csv")
law = pd.read_csv(f"{T6}/law_tests.csv"); cf = pd.read_csv(f"{T6}/cure_fractions.csv")
cc = pd.read_csv(f"{T6}/cure_contrasts.csv"); pc = pd.read_csv(f"{T6}/profile_contrasts.csv")
ft = pd.read_csv(f"{T6}/e1684_finite_time.csv"); fr = pd.read_csv(f"{T6}/e1684_followup_required.csv")
dc = pd.read_csv(f"{T6}/e1684_design_calendar.csv"); tr = pd.read_csv(f"{T6}/truncation_study.csv")
nar = pd.read_csv(f"{T6}/numbers_at_risk.csv"); ms = pd.read_csv(f"{T6}/multistart.csv")
lb = pd.read_csv(f"{T6}/law_tests_bounds.csv"); td = pd.read_csv(f"{T6}/theory_design.csv")
tv = pd.read_csv(f"{T6}/theory_variance.csv"); km = pd.read_csv(f"{T6}/e1684_km.csv")
boot = pd.concat([pd.read_csv(f"{T6}/boot/boot_{i}.csv") for i in range(1, 9)], ignore_index=True)
cmp6 = pd.read_csv(f"{R6}/compare6_summary.csv")

# ================================================================ MAIN TEXT
# ---- Table 1: design sample sizes (theory)
rows = []
for p00 in [0.2, 0.4, 0.6]:
    for j, dl in enumerate([0.05, 0.10, 0.15]):
        r = [f"{p00:.1f}" if j == 0 else "", f"{dl:.2f}"]
        for lw in ["poisson", "nb"]:
            for u in [0.8, 0.9, 0.95, 1.0]:
                v = td[(np.isclose(td.p00, p00)) & np.isclose(td.delta, dl) & np.isclose(td.u_tau, u) & (td.law == lw) & np.isclose(td.power, 0.8)].n
                r.append(n0(v.iloc[0]) if len(v) else "---")
            if lw == "poisson": r.append("")
        rows.append(" & ".join(r) + r"\\")
write("tab_design", "\n".join(rows) + "\n")
g = lambda p, dl, u, lw: int(td[np.isclose(td.p00, p) & np.isclose(td.delta, dl) & np.isclose(td.u_tau, u) & (td.law == lw) & np.isclose(td.power, .8)].n.iloc[0])
put("design_p02_d10_u1_P", g(.2, .1, 1, "poisson")); put("design_p02_d10_u08_P", g(.2, .1, .8, "poisson")); put("design_p02_d10_u08_D", g(.2, .1, .8, "nb"))
for u in [0.8, 0.9, 0.95]:
    r = tv[np.isclose(tv.p0, .4) & np.isclose(tv.u_tau, u)].iloc[0]
    put(f"IF_P_p04_u{u}", round(r.IF_P, 2)); put(f"IF_D_p04_u{u}", round(r.IF_D, 2)); put(f"IF2_P_p04_u{u}", round(r.IF_P ** 2, 1))
    put(f"sd_P_p04_u{u}", round(r.sd_P, 2)); put(f"sd_D_p04_u{u}", round(r.sd_D, 2))

# ---- Table 3a: S1 Poisson (rho = 0), n in 50, 200, 1000
S1 = S[S.study == "S1"]
rows = []
for p0 in [0.2, 0.5]:
    blk = S1[np.isclose(S1.p0, p0) & (S1.rho == 0) & S1.n.isin([50, 200, 1000])].sort_values(["u_tau", "n"])
    for i, (_, r) in enumerate(blk.iterrows()):
        lead = (f"\\multirow{{12}}{{*}}{{{p0:.1f}}}" if i == 0 else "")
        ut = f"{r.u_tau:.2f}" if r.n == 50 else ""
        rows.append(f"{lead} & {ut} & {int(r.n)} & {f(r.bias_pois)} & {f(r.cov_pois)} & {f(r.IF_emp,2)} & {f(r.IF_P,2)} & {f(r.reject)} & {f(r.rmse_pois)} & {f(r.rmse_work)}\\\\")
    if p0 == 0.2: rows.append(r"\midrule")
write("tab_sim_S1", "\n".join(rows) + "\n")
s1 = S1[S1.rho == 0]
put("S1_bias_n1000_max", round(s1[s1.n == 1000].bias_pois.abs().max(), 3))
put("S1_cov_n1000", rng(s1[s1.n == 1000].cov_pois))
put("S1_cov_n50_u08", rng(s1[(s1.n == 50) & np.isclose(s1.u_tau, .8)].cov_pois))
put("S1_bias_n50_u08_min", round(s1[(s1.n == 50) & np.isclose(s1.u_tau, .8)].bias_pois.min(), 3))
put("S1_size_n50", rng(s1[s1.n == 50].reject)); put("S1_size_n1000", rng(s1[s1.n == 1000].reject))
q = s1[(s1.n == 1000) & (s1.u_tau < 1)]; put("S1_rmse_ratio_max", round((q.rmse_work / q.rmse_pois).max(), 1))
q = s1[(s1.n == 1000)]; put("S1_IF_gap_n1000_max", round((q.IF_emp - q.IF_P).abs().max(), 2))
q = s1[np.isclose(s1.p0, .5) & np.isclose(s1.u_tau, .8) & (s1.n <= 200)]; put("S1_IF_emp_p05_u08_small", rng(q.IF_emp, 2))
# sensitivity: bias over all replicates vs converged
put("S1_bias_all_minus_conv_max", round((s1.bias_pois_all - s1.bias_pois).abs().max(), 3))
put("S1_conv_min", round(S1.conv_rate.min(), 3))

# ---- Table 3b: S3 latency misspecification (lognormal data), u_tau 0.9, 1
S3 = S[S.study == "S3"]
rows = []
for u in [0.9, 1.0]:
    for fit in ["weibull", "lognormal"]:
        blk = S3[np.isclose(S3.u_tau, u) & (S3.fit_lat == fit) & S3.n.isin([50, 200, 1000])].sort_values(["n"])
        for i, n in enumerate([50, 200, 1000]):
            a = blk[(blk.n == n) & np.isclose(blk.p0, .2)].iloc[0]; b = blk[(blk.n == n) & np.isclose(blk.p0, .5)].iloc[0]
            lead = f"{u:.1f} & {LATNAME[fit]}" if i == 0 else " & "
            rows.append(f"{lead} & {n} & {f(a.bias_pois)} & {f(a.cov_pois)} & {f(a.reject)} && {f(b.bias_pois)} & {f(b.cov_pois)} & {f(b.reject)}\\\\")
        if not (u == 1.0 and fit == "lognormal"): rows.append(r"\addlinespace[2pt]")
write("tab_sim_S3", "\n".join(rows) + "\n")
w = S3[S3.fit_lat == "weibull"]; ln = S3[S3.fit_lat == "lognormal"]
put("S3_rej_weib_n50", rng(w[w.n == 50].reject, 2)); put("S3_rej_weib_n500plus", rng(w[w.n >= 500].reject, 2))
put("S3_cov_weib_min", round(w.cov_pois.min(), 2)); put("S3_rej_logn", rng(ln.reject))
put("S3_bias_weib", rng(w.bias_pois)); put("S3_cov_logn", rng(ln.cov_pois))

# ---- Table 4: study D (main)
rows = []
for lw, lab in [("poisson", "Poisson"), ("nb", "Dispersed")]:
    first = True
    for u in [0.8, 0.9, 1.0]:
        for p00 in [0.2, 0.4]:
            def gd(dl, pw):
                return D[(D.law == lw) & np.isclose(D.u_tau, u) & np.isclose(D.p00, p00) & np.isclose(D.delta, dl) & np.isclose(D.power, pw)].iloc[0]
            a8, a9, b8, b9, z0 = gd(.10, .8), gd(.10, .9), gd(.15, .8), gd(.15, .9), gd(0.0, .8)
            l1 = lab if first else ""; first = False
            ut = f"{u:.1f}" if p00 == 0.2 else ""
            rows.append(f"{l1} & {ut} & {p00:.1f} & {int(a8.n)} & {f(a8.reject)} & {f(a9.reject)} & {int(b8.n)} & {f(b8.reject)} & {f(b9.reject)} & {f(z0.reject)}\\\\")
    if lw == "poisson": rows.append(r"\midrule")
write("tab_dsim", "\n".join(rows) + "\n")
Dp = D[(D.law == "poisson") & (D.delta > 0)]; Dd = D[(D.law == "nb") & (D.delta > 0)]
put("D_P_u1_pw08", rng(Dp[np.isclose(Dp.u_tau, 1) & np.isclose(Dp.power, .8)].reject)); put("D_P_u1_pw09", rng(Dp[np.isclose(Dp.u_tau, 1) & np.isclose(Dp.power, .9)].reject))
put("D_P_ult1_pw08", rng(Dp[(Dp.u_tau < 1) & np.isclose(Dp.power, .8)].reject)); put("D_P_ult1_pw09", rng(Dp[(Dp.u_tau < 1) & np.isclose(Dp.power, .9)].reject))
put("D_P_size", rng(D[(D.law == "poisson") & (D.delta == 0)].reject)); put("D_D_size_ult1", rng(D[(D.law == "nb") & (D.delta == 0) & (D.u_tau < 1)].reject))
put("D_D_ult1_pw08", rng(Dd[(Dd.u_tau < 1) & np.isclose(Dd.power, .8)].reject))
r = D[(D.law == "nb") & np.isclose(D.u_tau, .8) & np.isclose(D.p00, .4) & np.isclose(D.delta, .15) & np.isclose(D.power, .8)].iloc[0]
put("D_D_example", dict(n=int(r.n), power=round(r.reject, 3), sd=round(r.sd_diff, 4), sd_asym=round(r.sd_asym, 4), mean_se=round(r.mean_se, 4)))
put("D_D_meanse_over_sd_ult1", rng((Dd[Dd.u_tau < 1].mean_se / Dd[Dd.u_tau < 1].sd_diff), 2))
put("D_D_sd_over_asym_ult1", rng((Dd[Dd.u_tau < 1].sd_diff / Dd[Dd.u_tau < 1].sd_asym), 2))
put("D_P_sd_over_asym", rng((Dp.sd_diff / Dp.sd_asym), 2))

# ---- Table 5: clinical model comparison (Wilms, E1684 main; BMT supplement)
def lawrows(ds):
    d = law[law.dataset == ds].copy()
    out = []
    bmap = {(r.dataset, r.latency): r for _, r in boot.iterrows()}
    for i, (_, r) in enumerate(d.iterrows()):
        lat = r.latency
        bt = bmap.get((ds, lat))
        pb = (f"{bt.p_boot:.4f}" if bt.p_boot < 0.001 else f"{bt.p_boot:.3f}") if bt is not None else "---"
        ll = lat == "loglogistic"
        Rd = "---$^a$" if ll else (f(r.R_dispersed, 3 if r.R_dispersed >= 0.001 else 4) if not math.isnan(r.R_dispersed) else "---$^b$")
        Rp = "---$^a$" if ll else (f(r.R_poisson, 3 if abs(r.R_poisson) >= 0.001 else 4) if r.R_poisson > 0 else "$\\le0^c$")
        ps = pv(r.p_score) if not math.isnan(r.p_score) else "---$^c$"
        if ll: ps = "---$^a$"
        lrt = f(r.LRT, 2)
        p = pv(r.p)
        if r.rho_at_bound: lrt += "$^b$"
        lead = ds if i == 0 else ""
        out.append(f"{lead} & {LATNAME[lat]} & {r.AIC_pois:.1f} & {r.AIC_nb:.1f} & {r.dAIC_all:.1f} & {lrt} & {p} & {pb} & {ps} & {Rd} & {Rp}\\\\")
    return out
write("tab_law", "\n".join(lawrows("Wilms") + [r"\midrule"] + lawrows("E1684")) + "\n")
write("supp_law_bmt", "\n".join(lawrows("BMT")) + "\n")
e = law[law.dataset == "E1684"]
put("E1684_AIC_nb", rng(e.AIC_nb, 1)); put("E1684_AIC_pois_min", round(e.AIC_pois.min(), 1))
put("E1684_AIC_all_spread_nb", round(e.AIC_nb.max() - e.AIC_nb.min(), 1))
put("R_disp_range", rng(law[(law.latency != "loglogistic") & law.R_dispersed.notna()].R_dispersed, 4))
wl = law[law.dataset == "Wilms"]; put("Wilms_ll_nb_AIC", round(float(wl[wl.latency == "loglogistic"].AIC_nb.iloc[0]), 1)); put("Wilms_logn_pois_AIC", round(float(wl[wl.latency == "lognormal"].AIC_pois.iloc[0]), 1))

# ---- Table 6: E1684 (a) eight models; (b) contrasts
e1 = cf[cf.dataset == "E1684"]
aicall = pd.concat([e[["latency"]].assign(law="poisson", AIC=e.AIC_pois, k=e.k_pois), e[["latency"]].assign(law="nb", AIC=e.AIC_nb, k=e.k_nb)])
amin = aicall.AIC.min()
rows = []
for lat in ["weibull", "loglogistic", "lognormal", "gengamma"]:
    for lw in ["poisson", "nb"]:
        a = aicall[(aicall.latency == lat) & (aicall.law == lw)].iloc[0]
        o = e1[(e1.latency == lat) & (e1.pattern.astype(str) == "0")].iloc[0]; t = e1[(e1.latency == lat) & (e1.pattern.astype(str) == "1")].iloc[0]
        sfx = "pois" if lw == "poisson" else "nb"
        uo = o.u_tau if lw == "poisson" else o.u_tau_nb; ut = t.u_tau if lw == "poisson" else t.u_tau_nb
        c = cc[(cc.dataset == "E1684") & (cc.latency == lat) & (cc.law == lw)].iloc[0]
        p = pc[(pc.dataset == "E1684") & (pc.latency == lat) & (pc.law == lw)].iloc[0]
        def g2(q, tt):
            x = ft[(ft.latency == lat) & (ft.law == lw) & (ft.quantity == q) & (ft.time == tt)].iloc[0]
            return x
        s2, s5, s9, rm = g2("survival", 2), g2("survival", 5), g2("survival", 9), g2("rmst", 9)
        lead = LATNAME[lat] if lw == "poisson" else ""
        lwlab = "Poisson" if lw == "poisson" else "dispersed"
        rows.append(f"{lead} & {lwlab} & {int(a.k)} & {a.AIC - amin:.1f} & {f(o[f'p0_{sfx}'])} & {f(t[f'p0_{sfx}'])} & {f(min(uo, ut))} & "
                    f"{f(c['diff'])} ({f(c.diff_lo)}, {f(c.diff_hi)}) & ({f(p.profile_lower)}, {f(p.profile_upper)}) & "
                    f"{f(s5.difference)} ({f(s5.lower)}, {f(s5.upper)})\\\\")
    rows.append(r"\addlinespace[2pt]")
write("tab_e1684a", "\n".join(rows[:-1]) + "\n")
# finite-time (b): S(2), S(9), RMST(9) per model, + KM
rows = []
for lat in ["weibull", "loglogistic", "lognormal", "gengamma"]:
    for lw in ["poisson", "nb"]:
        def g2(q, tt):
            return ft[(ft.latency == lat) & (ft.law == lw) & (ft.quantity == q) & (ft.time == tt)].iloc[0]
        s2, s9, rm = g2("survival", 2), g2("survival", 9), g2("rmst", 9)
        lead = LATNAME[lat] if lw == "poisson" else ""
        rows.append(f"{lead} & {'Poisson' if lw=='poisson' else 'dispersed'} & {f(s2.difference)} ({f(s2.lower)}, {f(s2.upper)}) & {f(s9.difference)} ({f(s9.lower)}, {f(s9.upper)}) & {f(rm.difference,2)} ({f(rm.lower,2)}, {f(rm.upper,2)})\\\\")
rm = pd.read_csv(f"{T6}/e1684_km_rmst.csv")
def kmd(t):
    a = km[(km.trt == 0) & (km.time == t)].iloc[0]; b = km[(km.trt == 1) & (km.time == t)].iloc[0]
    d = b.surv - a.surv; se = math.hypot(a.se, b.se); return d, d - 1.959964 * se, d + 1.959964 * se
r0, r1 = rm.iloc[0], rm.iloc[1]; dr = r1.rmean - r0.rmean; ser = math.hypot(r0["se(rmean)"], r1["se(rmean)"])
k2, k9 = kmd(2), kmd(9); k5 = kmd(5)
rows.append(r"\midrule")
rows.append(f"Kaplan--Meier & & {f(k2[0])} ({f(k2[1])}, {f(k2[2])}) & {f(k9[0])} ({f(k9[1])}, {f(k9[2])}) & {f(dr,2)} ({f(dr-1.959964*ser,2)}, {f(dr+1.959964*ser,2)})\\\\")
put("KM_dS2", [round(x, 3) for x in k2]); put("KM_dS5", [round(x, 3) for x in k5]); put("KM_dS9", [round(x, 3) for x in k9]); put("KM_dRMST9", [round(dr, 2), round(dr - 1.959964 * ser, 2), round(dr + 1.959964 * ser, 2)])
write("tab_e1684b", "\n".join(rows) + "\n")
put("km_cols", list(km.columns))
cE = cc[cc.dataset == "E1684"]; put("E1684_dp0_range", rng(cE["diff"])); put("E1684_dp0_pois_range", rng(cE[cE.law == "poisson"]["diff"]))
fE = ft[ft.quantity == "survival"]
put("E1684_dS2", rng(fE[fE.time == 2].difference)); put("E1684_dS5", rng(fE[fE.time == 5].difference)); put("E1684_dS9", rng(fE[fE.time == 9].difference))
put("E1684_dRMST9", rng(ft[ft.quantity == "rmst"].difference, 2))
put("E1684_dS2_lower_min", round(fE[fE.time == 2].lower.min(), 3)); put("E1684_dS5_lower_min", round(fE[fE.time == 5].lower.min(), 3))
put("E1684_dRMST_lower_min", round(ft[ft.quantity == "rmst"].lower.min(), 2))
pE = pc[pc.dataset == "E1684"]; put("E1684_profile_minus_wald_max", round(max((pE.profile_lower - pE.wald_lower).abs().max(), (pE.profile_upper - pE.wald_upper).abs().max()), 3))
uE = []
for lat in ["weibull", "loglogistic", "lognormal", "gengamma"]:
    for lw in ["poisson", "nb"]:
        q = e1[e1.latency == lat]; uE.append((q.u_tau if lw == "poisson" else q.u_tau_nb).min())
put("E1684_u_range_all8", rng(uE))

# numbers at risk (E1684 and Wilms) for text
put("nar", {f"{r.dataset}|{r.group}|{r.time}": int(r.n_risk) for _, r in nar.iterrows()})

# ================================================================ SUPPLEMENT
# S-full S1 and S2 table
rows = []
for _, r in S1.sort_values(["rho", "p0", "u_tau", "n"]).iterrows():
    rows.append(f"{r.rho:.0f} & {r.p0:.1f} & {r.u_tau:.2f} & {int(r.n)} & {r.mean_events:.0f} & {f(r.conv_rate)} & {f(r.bias_pois)} & {f(r.bias_pois_all)} & {f(r.cov_pois)} & {f(r.cov_pois_cloglog)} & {f(r.IF_emp,2)} & {f(r.IF_P,2)} & {f(r.reject)} & {f(r.atb)} & {f(r.rmse_pois)} & {f(r.rmse_work)}\\\\")
write("supp_S1", "\n".join(rows) + "\n")
S2 = S[S.study == "S2"]; rows = []
for _, r in S2.sort_values(["rho", "p0", "u_tau", "n"]).iterrows():
    rows.append(f"{r.rho:.1f} & {r.p0:.1f} & {r.u_tau:.1f} & {int(r.n)} & {r.mean_events:.0f} & {f(r.bias_pois)} & {f(r.cov_pois)} & {f(r.reject)} ({f(r.mcse_reject)}) & {f(r.power_asym)} & {f(r.atb)}\\\\")
write("supp_S2", "\n".join(rows) + "\n")
q = S2[(S2.rho == 2) & (S2.n == 200)]; put("S2_rho2_n200", rng(q.reject, 2))
q = S2[(S2.rho == 2) & (S2.n == 1000) & np.isclose(S2.u_tau, 1)].sort_values("p0"); put("S2_rho2_n1000_u1", [round(x, 2) for x in q.reject]); put("S2_rho2_n1000_u1_asym", [round(x, 2) for x in q.power_asym])
q = S2[S2.rho == 0.5]; put("S2_rho05", rng(q.reject, 2))
rows = []
for _, r in S3.sort_values(["fit_lat", "p0", "u_tau", "n"], ascending=[False, True, True, True]).iterrows():
    rows.append(f"{LATNAME[r.fit_lat]} & {r.p0:.1f} & {r.u_tau:.1f} & {int(r.n)} & {f(r.conv_rate)} & {f(r.bias_pois)} & {f(r.cov_pois)} & {f(r.cov_pois_cloglog)} & {f(r.reject)} & {f(r.atb)}\\\\")
write("supp_S3", "\n".join(rows) + "\n")
# L
rows = [f"{r.p0:.1f} & {r.target:.1f} & {int(r.n)} & {r.rho:.3f} & {f(r.reject_rho)} ({f(r.mcse_reject)}) & {f(r.cover_wald)} & {r.median_rho_hat:.3f}\\\\" for _, r in L.sort_values(["p0", "target", "n"]).iterrows()]
write("supp_L", "\n".join(rows) + "\n")
q = L[L.n == 5000].sort_values(["target", "p0"]); put("L_n5000_t05", rng(q[q.target == .5].reject_rho, 2)); put("L_n5000_t08", rng(q[q.target == .8].reject_rho, 2))
put("L_rho_n5000", rng(L[L.n == 5000].rho, 2))
# B
rows = [f"{r.rho:.0f} & {r.p0:.1f} & {int(r.n)} & {f(r.reject_asym)} ({f(r.mcse_asym)}) & {f(r.reject_boot)} ({f(r.mcse_boot)})\\\\" for _, r in B.sort_values(["rho", "p0", "n"]).iterrows()]
write("supp_B", "\n".join(rows) + "\n")
b0 = B[B.rho == 0]
put("B_n50", [round(x, 3) for x in b0[b0.n == 50].sort_values("p0").reject_boot]); put("B_n200", [round(x, 3) for x in b0[b0.n == 200].sort_values("p0").reject_boot])
put("B_rho2_n200", rng(B[(B.rho == 2) & (B.n == 200)].reject_boot, 2))
# X
SCN = {"loglogistic": "log-logistic", "high_cure": "high cure", "random_cens": "random censoring", "binomial_count": "binomial count", "gengamma_fit": "gen.\\ gamma fit"}
rows = []
for _, r in X.iterrows():
    nm = SCN.get(r.scenario, r.scenario.replace("_", "\\_"))
    ifp = f(r.IF_P, 3) if (r.u_tau < 1 and not math.isnan(r.IF_P)) else "---"
    ife = f(r.IF_emp, 3) if r.u_tau < 1 else "---"
    rows.append(f"{nm} & {r.p0:.1f} & {r.u_tau:.1f} & {int(r.n)} & {r.mean_events:.0f} & {f(r.conv_pois)} & {f(r.conv_nb)} & {f(r.bias_pois)} & {f(r.cover_wald)} & {f(r.cover_cloglog)} & {f(r.reject_rho)} & {f(r.LRT_gt20)} & {ife} & {ifp}\\\\")
write("supp_X", "\n".join(rows) + "\n")
put("X_scenarios", sorted(X.scenario.unique().tolist()))
gg = X[X.scenario.str.contains("gg|gamma", regex=True)]
put("X_gg_rej", rng(gg.reject_rho)); put("X_gg_LRTgt20_max", round(gg.LRT_gt20.max(), 3)); put("X_gg_conv_nb_n50", rng(gg[gg.n == 50].conv_nb, 2))
bi = X[X.scenario.str.contains("binom")]; put("X_binom_bias_n200plus_max", round(bi[bi.n >= 200].bias_pois.abs().max(), 3)); put("X_binom_cloglog_n200plus", rng(bi[bi.n >= 200].cover_cloglog)); put("X_binom_rej", rng(bi.reject_rho))
bi9 = bi[(bi.n == 1000) & np.isclose(bi.u_tau, .9)]; put("X_binom_IF_n1000", rng(bi9.IF_emp, 2)); put("X_binom_IFP", rng(bi9.IF_P, 2))
hc = X[X.scenario.str.contains("high")]; r = hc[np.isclose(hc.p0, .9) & (hc.n == 50) & np.isclose(hc.u_tau, .9)].iloc[0]; put("X_hc_p09_n50", dict(bias=round(r.bias_pois, 3), wald=round(r.cover_wald, 3)))
r = hc[np.isclose(hc.p0, .9) & (hc.n == 200) & np.isclose(hc.u_tau, .9)].iloc[0]; put("X_hc_p09_n200_IF", dict(emp=round(r.IF_emp, 2), P=round(r.IF_P, 2)))
rc = X[X.scenario.str.contains("rand")]; r = rc[np.isclose(rc.p0, .5) & (rc.n == 50) & np.isclose(rc.u_tau, .9)].iloc[0]; put("X_rc_p05_n50", dict(wald=round(r.cover_wald, 3), cloglog=round(r.cover_cloglog, 3)))
ll = X[X.scenario.str.contains("loglog")]; put("X_ll_IF_n1000", rng(ll[(ll.n == 1000) & (ll.u_tau < 1)].IF_emp, 2))
put("X_gg_ll1_max", round(gg.max_ll1.max(), 1))
# D full
rows = []
for _, r in D.sort_values(["delta"], key=lambda s: s == 0).iterrows():
    rows.append(f"{'Poisson' if r.law=='poisson' else 'Dispersed'} & {r.u_tau:.1f} & {r.p00:.1f} & {r.delta:.2f} & {r.power:.1f} & {int(r.n)} & {f(r.reject)} & {f(r.cover)} & {f(r.bias_diff,4)} & {f(r.sd_diff,4)} & {f(r.sd_asym,4)} & {f(r.mean_se,4)}\\\\")
write("supp_D", "\n".join(rows) + "\n")
# N
rows = []
for c, d in N.groupby("cell"):
    d = d.set_index("bounds"); r = d.loc["C"]
    diff = d.loc[["A", "B", "D"]].decision_differs_vs_C.max()
    rows.append(f"{r.rho:.0f} & {int(r.n)} & {r.p0:.1f} & {r.u_tau:g} & " + " & ".join(f(d.loc[k].reject) for k in "ABCD") + " & " + " & ".join(f"{d.loc[k].at_bound:.2f}" for k in "ABCD") + f" & {f(diff)} & {f(d.loc['A'].q95_abs_dp0_vs_C)} & {f(d.loc['A'].share_dp0_gt010)}\\\\")
write("supp_N", "\n".join(rows) + "\n")
put("N_diff_max", round(N.decision_differs_vs_C.max(), 3)); put("N_atb_range_C", rng(N[N.bounds == "C"].at_bound, 2))
q = N[(N.bounds == "A") & np.isclose(N.u_tau, .8)]; put("N_share_gt010_u08_max", round(q.share_dp0_gt010.max(), 3))
q = N[N.bounds == "C"]; put("N_cov_boundary", rng(q.cover_boundary, 2)); put("N_cov_interior", rng(q.cover_interior, 2)); put("N_cov_pois", rng(q.cover_pois, 2))
put("N_rej_range_spread_max", round(N.groupby("cell").reject.agg(lambda s: s.max() - s.min()).max(), 3))
# T
rows = []
for _, r in Tt.sort_values(["cens", "n", "p0"], ascending=[True, True, True]).iterrows():
    rows.append(f"{int(r.n)} & {r.p0:.1f} & {'fixed' if r.cens=='fixed' else 'reverse KM'} & {r.mean_events:.1f} & {f(r.size_asym)} & {f(r.size_boot)} & {f(r.size_score)} & {f(r.size_boot_score_cond)} & {f(r.size_boot_score_uncond)} & {f(r.score_undefined)} & {f(r.obs_at_bound)} & {f(r.boot_at_bound)} & {f(r.size_boot_obs_interior)} & {f(r.size_boot_obs_bound)}\\\\")
write("supp_T", "\n".join(rows) + "\n")
put("T_cond", rng(Tt.size_boot_score_cond)); put("T_uncond", rng(Tt.size_boot_score_uncond)); put("T_undef_n50", rng(Tt[Tt.n == 50].score_undefined, 3)); put("T_undef_n100_max", round(Tt[Tt.n == 100].score_undefined.max(), 3))
put("T_score_asym", rng(Tt.size_score)); put("T_obs_bound_n50", rng(Tt[Tt.n == 50].obs_at_bound, 2)); put("T_boot_bound_n50", rng(Tt[Tt.n == 50].boot_at_bound, 2))
put("T_bootrej_interior", rng(Tt.size_boot_obs_interior)); put("T_bootrej_bound", rng(Tt[Tt.n == 50].size_boot_obs_bound, 2))
q = Tt.pivot_table(index=["n", "p0"], columns="cens", values="size_boot"); put("T_cens_diff_max", round((q.iloc[:, 0] - q.iloc[:, 1]).abs().max(), 4))
# main-text T rows (fixed censoring)
rows = []
for _, r in Tt[Tt.cens == "fixed"].sort_values(["p0", "n"]).iterrows():
    rows.append(f"{int(r.n)} & {r.p0:.1f} & {r.mean_events:.1f} & {f(r.size_asym)} & {f(r.size_boot)} & {f(r.size_boot_score_cond)} & {f(r.score_undefined)} & {f(r.size_boot_score_uncond)} & {f(r.obs_at_bound)}\\\\")
write("tab_T_main", "\n".join(rows) + "\n")
# Z
rows = []
for _, r in Z.sort_values(["dist", "rho", "u_tau", "p0", "n"], ascending=[False, True, True, True, True]).iterrows():
    rows.append(f"{LATNAME[r.dist]} & {r.rho:.0f} & {r.u_tau:g} & {r.p0:.1f} & {int(r.n)} & {r.mean_events:.1f} & {f(r.reject_LRT)} & {f(r.reject_score_cond)} & {f(r.reject_score_uncond)} & {f(r.score_undefined)} & {f(r.cor_stat,2)}\\\\")
write("supp_Z", "\n".join(rows) + "\n")
zw = Z[(Z.dist == "weibull") & np.isclose(Z.u_tau, .8)]; put("Z_undef_u08_max", round(zw.score_undefined.max(), 3))
zl = Z[Z.dist == "loglogistic"]; put("Z_undef_ll", rng(zl.score_undefined, 2))
zc = Z[(Z.dist == "weibull") & np.isclose(Z.u_tau, 1) & (Z.n >= 200) & (Z.rho == 0)]; put("Z_cor_u1_n200plus_rho0", rng(zc.cor_stat, 2))
zc2 = Z[(Z.dist == "weibull") & np.isclose(Z.u_tau, 1) & (Z.n >= 200)]; put("Z_cor_u1_n200plus_all", rng(zc2.cor_stat, 2))
put("Z_score_cond_u08_rho0", rng(Z[(Z.dist == "weibull") & np.isclose(Z.u_tau, .8) & (Z.rho == 0)].reject_score_cond))
# Clinical supplement: cure fractions for Wilms (lognormal, gengamma) and BMT (Weibull, gengamma), both laws
PAT_W = {"0,0,0,0": "favorable, stage I", "0,1,0,0": "favorable, stage II", "0,0,1,0": "favorable, stage III", "0,0,0,1": "favorable, stage IV",
         "1,0,0,0": "unfavorable, stage I", "1,1,0,0": "unfavorable, stage II", "1,0,1,0": "unfavorable, stage III", "1,0,0,1": "unfavorable, stage IV"}
PAT_B = {"0,0": "ALL", "1,0": "AML low risk", "0,1": "AML high risk"}
rows = []
for ds, lats, pm in [("Wilms", ["lognormal", "gengamma"], PAT_W), ("BMT", ["weibull", "gengamma"], PAT_B)]:
    for lat in lats:
        d = cf[(cf.dataset == ds) & (cf.latency == lat)]
        for k, (pat, lab) in enumerate(pm.items()):
            r = d[d.pattern.astype(str) == pat].iloc[0]
            lead = f"{ds} & {LATNAME[lat]}" if k == 0 else " & "
            mark = "$^\\dagger$" if (ds == "BMT" and lat == "gengamma") else ""
            rows.append(f"{lead}{mark} & {lab} & {int(r.n)} & {int(r.events)} & {f(r.p0_pois)} ({f(r.lo_pois)}, {f(r.hi_pois)}) & {f(r.p0_nb)} ({f(r.lo_nb)}, {f(r.hi_nb)}) & {f(r.u_tau)}\\\\")
        rows.append(r"\addlinespace[2pt]")
write("supp_cure", "\n".join(rows[:-1]) + "\n")
w = cf[(cf.dataset == "Wilms") & (cf.latency == "lognormal")]
put("Wilms_u_min", round(w.u_tau.min(), 4)); put("Wilms_IF_max", round(w.IF.max(), 4)); put("Wilms_p0_range", rng(w.p0_pois)); put("Wilms_pois_nb_maxdiff", round((w.p0_pois - w.p0_nb).abs().max(), 4))
cw = cc[cc.dataset == "Wilms"]; put("Wilms_contrasts", [dict(d=round(-r["diff"], 2), lo=round(-r.diff_hi, 2), hi=round(-r.diff_lo, 2)) for _, r in cw.iterrows()])
cb = cc[(cc.dataset == "BMT")]; put("BMT_contrasts", {f"{r.latency}|{r.contrast}": [round(r['diff'], 3), round(r.diff_lo, 3), round(r.diff_hi, 3)] for _, r in cb.iterrows()})
pb = pc[pc.dataset == "BMT"]; put("BMT_profile", {f"{r.latency}|{r.law}": [None if math.isnan(r.profile_lower) else round(r.profile_lower, 3), None if math.isnan(r.profile_upper) else round(r.profile_upper, 3)] for _, r in pb.iterrows()})
# multistart + bounds
rows = []
for ds in ["Wilms", "BMT", "E1684"]:
    for lat in ["weibull", "lognormal", "loglogistic", "gengamma"]:
        a = ms[(ms.dataset == ds) & (ms.latency == lat) & (ms.law == "poisson")].iloc[0]; b = ms[(ms.dataset == ds) & (ms.latency == lat) & (ms.law == "nb")].iloc[0]
        l = lb[(lb.dataset == ds) & (lb.latency == lat)]
        lead = ds if lat == "weibull" else ""
        rows.append(f"{lead} & {LATNAME[lat]} & {f(a.reported,3)} & {f(a.best - a.worst,3)} & {f(b.reported,3)} & {f(b.reported_minus_best,3)} & {f(b.best-b.worst,3)} & {f(l.LRT.min(),2)}--{f(l.LRT.max(),2)} & {int(l.at_bound.sum())}/{len(l)}\\\\")
    if ds != "E1684": rows.append(r"\midrule")
write("supp_multistart", "\n".join(rows) + "\n")
put("ms_starts", int(ms.starts.iloc[0]))
# truncation study
rows = []
for _, r in tr[tr.tau < tr.groupby("dataset").tau.transform("max")].iterrows():
    pat = PAT_W.get(r.pattern, PAT_B.get(r.pattern, r.pattern))
    rows.append(f"{r.dataset} & {r.tau:g} & {pat} & {int(r.events)} & {f(r.u_tau_trunc)} & {f(r.IF_pred_trunc,2)} & {f(r.u_tau_full)} & {f(r.IF_pred_full,2)} & {f(r.IF_obs,2)} & {f(r.IF_pred_full / r.IF_obs,2)}\\\\")
write("supp_trunc", "\n".join(rows) + "\n")
tt = tr[tr.tau < tr.groupby("dataset").tau.transform("max")]
put("trunc_n", len(tt)); put("trunc_ratio_full", rng(tt.IF_pred_full / tt.IF_obs, 2)); put("trunc_ratio_trunc", rng(tt.IF_pred_trunc / tt.IF_obs, 2))
put("trunc_over_full", int((tt.IF_pred_full > tt.IF_obs).sum())); put("trunc_over_trunc", int((tt.IF_pred_trunc > tt.IF_obs).sum()))
put("trunc_median_ratio_full", round(float(np.median(tt.IF_pred_full / tt.IF_obs)), 2)); put("trunc_median_ratio_trunc", round(float(np.median(tt.IF_pred_trunc / tt.IF_obs)), 2))
put("trunc_IFobs_lt1", int((tt.IF_obs < 1).sum()))
# follow-up required and calendar design
put("fr", {f"{r.latency}|{r.c}": [round(r.u_tau, 3), round(r.tau, 1)] for _, r in fr.iterrows()})
put("dc", {f"{r.latency}|{int(r.years)}": int(r.n_delta10) for _, r in dc.iterrows()})
# version comparison
rows = []
for st in ["S", "X", "D", "L", "B", "N", "T", "Z"]:
    d = cmp6[cmp6.study == st]
    dd = d.decisions_differ
    sd = d.same_data.dropna()
    same = "yes" if (len(sd) and sd.min() == 1) else ("n/a" if not len(sd) else "no")
    rows.append(f"{st} & {len(d)} & {same} &{f(dd.max(),4)} & {int((dd > 0).sum())} & {f(d.max_abs_dp0.max()) if d.max_abs_dp0.notna().any() else '---'}\\\\")
write("supp_version", "\n".join(rows) + "\n")
xg = cmp6[(cmp6.study == "X") & (cmp6.decisions_differ > 0)]; put("cmp_X_cells_changed", xg.cell.tolist()); put("cmp_X_maxdiff", round(xg.decisions_differ.max(), 3))
put("cmp_nonX_maxdiff", round(cmp6[cmp6.study != "X"].decisions_differ.max(), 4))
# E1684 dispersed fits: rho, at bound
put("E1684_rho", {r.latency: round(r.rho, 3) for _, r in e.iterrows()})
put("boot", {f"{r.dataset}|{r.latency}": [round(r.p_boot, 4), int(r.B_used), round(r.boot_at_bound, 3)] for _, r in boot.iterrows()})

rg = pd.read_csv(f"{T6}/theory_R_grid.csv")
put("R_rho_p04", {f"{r.dist}|{r.u_tau:g}": round(r.R, 4) for _, r in rg[np.isclose(rg.p0, .4) & rg.u_tau.round(3).isin([.8, .9, 1.0])].iterrows()})
put("R_rho_max", {d: round(rg[rg.dist == d].R.max(), 4) for d in ["weibull", "lognormal"]})
with open(os.path.join(OUT, "numbers.json"), "w") as fh: json.dump(NUM, fh, indent=1, default=float)
print("tables:", sorted(os.listdir(TAB)))
