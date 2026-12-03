"""v11 诊断补充:系数翻转边界、按 K 分层、A 画像 a=0.9 毒性归因。
不计入主模拟总数;结果写入 diagnostics.json 并合并进 results.json。
"""
import json
import os

import numpy as np

import simulate as sim

OUTDIR = os.path.dirname(os.path.abspath(__file__))
diag = {}


def arm(pk, a_v, sched, vasc, n=150, seed=20261206):
    base_P = sim.build_profile_random(pk, n=n, seed=seed)
    bp = sim.profile_bp(pk)
    return sim.run_arm(base_P, bp, a_v, sched, vasc)


# ---- D1 系数翻转边界:a=0.6,持续给药,画像 A/C/F ----
diag["D1_flip_boundary_a06_cont"] = {}
for pk in ("A", "C", "F"):
    diag["D1_flip_boundary_a06_cont"][pk] = {}
    variants = {
        "baseline_full_gdeliv0.55_ghypox0.8": dict(sim.FULL),
        "hypoxia_off_ghypox0": dict(sim.FULL, g_hypox=0.0),
        "hypoxia_strong_ghypox2.0": dict(sim.FULL, g_hypox=2.0),
        "delivery_halved_gdeliv0.275": dict(sim.FULL, g_deliv=0.275),
        "delivery_halved_and_growth0.9": dict(sim.FULL, g_deliv=0.275, g_growth=0.9),
        "delivery_off_growth_only": {"use_growth": True, "use_delivery": False,
                                     "use_hypoxia": False, "window_on": False},
    }
    for name, vasc in variants.items():
        s, _, _ = arm(pk, 0.6, 2, vasc)
        diag["D1_flip_boundary_a06_cont"][pk][name] = s
        print(f"[D1 {pk} {name}] tol90={s['tolerable_closure_90d']:.3f} "
              f"clos90={s['closure_90d']:.3f} esc90={s['escape_90d']:.3f}")

# ---- D2 按 K 分层:画像 A/C,a in {0,0.3,0.6},持续给药 ----
diag["D2_by_K"] = {}
for pk in ("A", "C"):
    base_P = sim.build_profile_random(pk, n=150)
    bp = sim.profile_bp(pk)
    diag["D2_by_K"][pk] = {}
    for a_v in (0.0, 0.3, 0.6):
        P = dict(base_P)
        P["eff_auto"] = np.full(150, 0.6)
        P["eff_fao"] = np.full(150, 0.6)
        P["sched"] = np.full(150, 2, dtype=int)
        P["a_vegf"] = np.full(150, a_v)
        res = sim.simulate_v11_batch(P, bp, dict(sim.FULL))
        mm = sim.metrics_v11(res, bp, 90)
        K = base_P["K"]
        bins = {"K_0.05-0.15": (K >= 0.05) & (K < 0.15),
                "K_0.15-0.30": (K >= 0.15) & (K < 0.30),
                "K_0.30-1.0": (K >= 0.30)}
        diag["D2_by_K"][pk][f"a{a_v}"] = {}
        for bname, m in bins.items():
            diag["D2_by_K"][pk][f"a{a_v}"][bname] = {
                "n": int(m.sum()),
                "closure_90d": float(mm["closure"][m].mean()) if m.sum() else None,
                "tolerable_closure_90d": float(mm["tolerable_closure"][m].mean()) if m.sum() else None,
                "escape_90d": float(mm["L_take"][m].mean()) if m.sum() else None,
                "N_toxic_frac": float(mm["toxic"][m].mean()) if m.sum() else None,
            }
        print(f"[D2 {pk} a{a_v}] " +
              " | ".join(f"{b}: tol={d['tolerable_closure_90d']:.2f} (n={d['n']})"
                         for b, d in diag["D2_by_K"][pk][f"a{a_v}"].items()))

# ---- D3 A 画像 a=0.9 毒性归因:beta_v=0 对照 ----
sim.BETA_V = 0.0
s_nobv, _, _ = arm("A", 0.9, 2, dict(sim.FULL))
sim.BETA_V = 0.05
s_bv, _, _ = arm("A", 0.9, 2, dict(sim.FULL))
diag["D3_A_a09_toxicity_betaV"] = {
    "beta_v_0.05": s_bv, "beta_v_0.0": s_nobv,
    "note": "同一批抽样(n=150),仅 beta_v 不同。",
}
print(f"[D3 A a0.9 cont] toxic beta_v=0.05: {s_bv['N_toxic_frac']:.3f} vs "
      f"beta_v=0: {s_nobv['N_toxic_frac']:.3f}; "
      f"tol {s_bv['tolerable_closure_90d']:.3f} vs {s_nobv['tolerable_closure_90d']:.3f}")

with open(os.path.join(OUTDIR, "diagnostics.json"), "w", encoding="utf-8") as f:
    json.dump(diag, f, ensure_ascii=False, indent=2)

# 合并进 results.json(主结果不动,只追加 diagnostics 键)
rp = os.path.join(OUTDIR, "results.json")
R = json.load(open(rp, encoding="utf-8"))
R["diagnostics"] = diag
with open(rp, "w", encoding="utf-8") as f:
    json.dump(R, f, ensure_ascii=False, indent=2)
print("WROTE diagnostics.json; merged into results.json")
