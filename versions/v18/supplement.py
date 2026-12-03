"""v18 补充：配对无禁食基线（与 B1/B2/B3/B4 共用同一份 n=150 抽样，
消除 B0(n=200) 与主分析 (n=150) 非配对比较的抽样噪声）+ 诊断核查
（消融臂终点不变是真无效应还是代码 bug：比较个体连续值）。
诊断核查不计入正式模拟总数（沿用 v4 diagnostics.py 的口径），但如实披露。
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from simulate import (FAST_NONE, PROFILES, build_profile_random,
                      fast_spec, metrics_v18, run_arm, simulate_v18_batch,
                      summarise_v18)

OUTDIR = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(OUTDIR, "results.json")))

# ---------- B0p：配对无禁食基线，n=150，与 B1/B2/B3/B4 同一样本 ----------
R["V18_B0p_paired_baseline_n150"] = {}
for pk in ["A", "B", "C", "D", "E", "F"]:
    base150 = build_profile_random(pk, n=150)
    R["V18_B0p_paired_baseline_n150"][pk] = {}
    for sched in (2, 3):
        s, _, _ = run_arm(pk, base150, sched=sched, fast=FAST_NONE)
        R["V18_B0p_paired_baseline_n150"][pk][f"sched{sched}"] = s
        print(f"[B0p {pk} sched{sched}] closure90={s['closure_90d']:.3f} "
              f"tol90={s['tolerable_closure_90d']:.3f} escape90={s['escape_90d']:.3f} "
              f"toxic={s['N_toxic_frac']:.3f}")
    R["total_simulations_v18"] = int(R["total_simulations_v18"]) + 2 * 150
print("TOTAL now:", R["total_simulations_v18"])

# ---------- 诊断：prot / dalt 扫过时个体连续值到底动没动 ----------
# C 与 E 画像，同一份 n=150 抽样，周期禁食 drop 0.20，持续给药。
diag = {}
for pk in ["C", "E"]:
    base150 = build_profile_random(pk, n=150)
    prof = PROFILES[pk]
    bp0 = {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
           "k_elim": 1.3862943611198906, "S0": 1.0, "r_scale": prof["r_scale"],
           "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"]}
    arms = {
        "prot0": fast_spec("cyclic", 0.20, 0.0, 0.15),
        "prot0.6": fast_spec("cyclic", 0.20, 0.60, 0.15),
        "dalt0": fast_spec("cyclic", 0.20, 0.30, 0.0),
        "dalt0.3": fast_spec("cyclic", 0.20, 0.30, 0.30),
    }
    outs = {}
    for key, fs in arms.items():
        P = dict(base150)
        P["eff_auto"] = np.full(150, 0.6)
        P["eff_fao"] = np.full(150, 0.6)
        P["sched"] = np.full(150, 2, dtype=int)
        bp = dict(bp0); bp["fast"] = fs
        res = simulate_v18_batch(P, bp)
        outs[key] = res
    for a, b in (("prot0", "prot0.6"), ("dalt0", "dalt0.3")):
        ra, rb = outs[a], outs[b]
        dL90 = np.abs(ra["L"][5] - rb["L"][5])
        dNt = np.abs(ra["N_trough"] - rb["N_trough"])
        dH90 = np.abs(ra["H"][5] - rb["H"][5])
        diag[f"{pk}_{a}_vs_{b}"] = {
            "mean_abs_dL90": float(dL90.mean()),
            "max_abs_dL90": float(dL90.max()),
            "frac_L90_changed_gt1e6": float((dL90 > 1e-6).mean()),
            "mean_abs_dN_trough": float(dNt.mean()),
            "max_abs_dN_trough": float(dNt.max()),
            "frac_Ntrough_changed_gt1e6": float((dNt > 1e-6).mean()),
            "mean_abs_dH90": float(dH90.mean()),
            "max_abs_dH90": float(dH90.max()),
            "mean_L90_a": float(ra["L"][5].mean()),
            "mean_L90_b": float(rb["L"][5].mean()),
            "mean_N_trough_a": float(ra["N_trough"].mean()),
            "mean_N_trough_b": float(rb["N_trough"].mean()),
        }
        print(f"[diag {pk} {a} vs {b}] mean|dL90|={dL90.mean():.2e} max={dL90.max():.2e} "
              f"changed={(dL90 > 1e-6).mean():.2f} | mean|dNtrough|={dNt.mean():.2e} "
              f"max={dNt.max():.2e} changed={(dNt > 1e-6).mean():.2f} | "
              f"mean|dH90|={dH90.mean():.2e}")
R["V18_diag_ablation_continuous_values"] = diag
R["diagnostics_note"] = ("Diagnostic re-runs (4 arms x 150 x 2 profiles = 1200 sims) "
                         "excluded from total_simulations_v18, following the v4 "
                         "diagnostics.py convention; disclosed here.")

with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
    json.dump(R, f, ensure_ascii=False, indent=2)
print("WROTE results.json (supplement)")
