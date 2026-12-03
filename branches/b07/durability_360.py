"""b07 补充 S5：360 天耐久复核（事后追加，计入总数）。

问题：前列腺癌的优势（慢生长 ×0.65 + 高 K ×1.25）与 v13 的 IDH 优势
机制相同——慢生长推迟逃逸。v13 的教训是 90 天好数字到 180 天崩塌；
本分支主臂的 180 天保留率虽好（前列腺持续给药 91–100%），但对慢生长
癌种 180 天仍可能只是“还没到时候”。本脚本把积分延到 360 天，复核
前列腺 B/D/F（持续）与肺 B（持续）、肝 B（5给2停）的可耐受闭环
90 → 180 → 270 → 360 天。n=500/臂，共 5 臂 × 500 = 2,500 次。
"""
import json
import os

import numpy as np

import importlib.util
spec = importlib.util.spec_from_file_location("b07sim", os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "simulate.py"))
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

# 延长积分到 360 天
m.T_END = 360.0
m.DT = 0.2
m.NSTEP = int(m.T_END / m.DT)
m.SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120, 180, 270, 360]
m.SNAP_IDX = [int(d / m.DT) for d in m.SNAP_DAYS]

ARMS = [
    ("prostate", "B", 2),
    ("prostate", "D", 2),
    ("prostate", "F", 2),
    ("lung", "B", 2),
    ("liver", "B", 3),
]

out = {}
for ck, pk, sched in ARMS:
    P, geno, r_mult_g = m.build_cancer_random(pk, ck, n=500)
    s, res, Pc, bp = m.run_cancer_arm(P, r_mult_g, ck, pk, sched)
    row = {}
    for day in (90, 180, 270, 360):
        mm = m.metrics(res, bp, day)
        row[f"tol_{day}d"] = float(mm["tolerable_closure"].mean())
        row[f"closure_{day}d"] = float(mm["closure"].mean())
        row[f"escape_{day}d"] = float(mm["L_take"].mean())
        row[f"L_mean_{day}d"] = float(mm["L"].mean())
    row["n"] = 500
    out[f"{ck}_{pk}_{m.SCHED_NAMES[sched]}"] = row
    print(f"[S5 {ck} {pk} {m.SCHED_NAMES[sched]}] tol "
          f"90={row['tol_90d']:.3f} 180={row['tol_180d']:.3f} "
          f"270={row['tol_270d']:.3f} 360={row['tol_360d']:.3f} "
          f"escape360={row['escape_360d']:.3f} Lmean360={row['L_mean_360d']:.4f}",
          flush=True)

path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")
with open(path, encoding="utf-8") as f:
    results = json.load(f)
results["durability_360d"] = out
results["total_simulations_b07"] = int(results["total_simulations_b07"]) + 2500
with open(path, "w", encoding="utf-8") as f:
    json.dump(results, f, ensure_ascii=False, indent=2)
print("WROTE durability_360d; TOTAL b07 =", results["total_simulations_b07"])
