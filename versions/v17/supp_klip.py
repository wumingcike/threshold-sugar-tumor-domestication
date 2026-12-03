"""v17 补充敏感性：K_LIP=1.0（脂质半饱和常数放大 3.3 倍，脂质因子更敏感），
检验“FASN 不值得”的 verdict 是否由 K_LIP=0.3 这一假设单方面决定。
只跑 A、C 画像 × dual_fasn / triple_fasn（持续给药，n=250/臂），共 1000 次。
结果追加写入 results.json 的 V17_S_klip_sensitivity，并更新总数。"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simulate as sim

sim.K_LIP = 1.0  # 脂质因子对 Q 更敏感

results = json.load(open(os.path.join(sim.OUTDIR, "results.json"), encoding="utf-8"))
out = {}
total_add = 0
for pk in ["A", "C"]:
    base_P = sim.build_profile_random(pk, n=250)
    for regimen in ["dual_fasn", "triple_fasn"]:
        s, _, _, _ = sim.run_arm(base_P, pk, regimen, sched=2)
        out[f"{pk}_{regimen}_Klip1.0"] = s
        total_add += s["n"]
        print(f"[Klip1.0 {pk} {regimen}] closure90={s['closure_90d']:.3f} "
              f"tol90={s['tolerable_closure_90d']:.3f} escape90={s['escape_90d']:.3f} "
              f"toxic={s['N_toxic_frac']:.3f} QH90={s['QH_mean_90d']:.2f}")

results["V17_S_klip_sensitivity"] = {
    "K_LIP": 1.0,
    "note": "K_LIP 从 0.3 放大到 1.0 后脂质因子对脂质池更敏感；若 verdict 翻转，"
            "说明主结论依赖该假设；若不翻转，verdict 对该假设稳健。",
    "arms": out,
}
results["total_simulations_v17"] = int(results["total_simulations_v17"]) + total_add
with open(os.path.join(sim.OUTDIR, "results.json"), "w", encoding="utf-8") as f:
    json.dump(results, f, ensure_ascii=False, indent=2)
print("ADDED", total_add, "TOTAL now", results["total_simulations_v17"])
