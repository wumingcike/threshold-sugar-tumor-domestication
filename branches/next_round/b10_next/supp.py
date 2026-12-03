"""b10-next 补充分解臂：把 v15 两道关在中度/重度压力下的 c、d 单因素拆开，
找 c 的耐受阈值与 d 开始 binding 的阈值，并检验“滴定把安全裕度花光”
这一机制解释（固定基底 vs 滴定基底在同一 c 下的对照）。
与主运行同种子、同 n=200、同批 base_P；结果追加进 results.json 的
"supplementary" 键，不改动主结果。"""

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simulate as S

OUTDIR = os.path.dirname(os.path.abspath(__file__))

SUPP_ARMS = {
    "T-R4-c005": dict(delivery="R4", prodrug=True, geno="typed", dosing="titr",
                      c=0.05, d=1.0),
    "T-R4-c03":  dict(delivery="R4", prodrug=True, geno="typed", dosing="titr",
                      c=0.3, d=1.0),
    "T-R4-d02":  dict(delivery="R4", prodrug=True, geno="typed", dosing="titr",
                      c=0.0, d=0.2),
    "T-R4-d01":  dict(delivery="R4", prodrug=True, geno="typed", dosing="titr",
                      c=0.0, d=0.1),
    "F-R4-c01":  dict(delivery="R4", prodrug=True, geno="typed", dosing="5on2off",
                      c=0.1, d=1.0),
    "F-R4-d05":  dict(delivery="R4", prodrug=True, geno="typed", dosing="5on2off",
                      c=0.0, d=0.5),
}


def main():
    results = json.load(open(os.path.join(OUTDIR, "results.json"), encoding="utf-8"))
    total = 0
    results["supplementary"] = {"arms": {}, "profile_means": {}}
    for arm_idx, arm_key in enumerate(SUPP_ARMS):
        spec = SUPP_ARMS[arm_key]
        coeffs = S.combined_coefficients(spec["delivery"],
                                         use_prodrug=spec["prodrug"],
                                         d=spec.get("d", 1.0))
        cbeta = S.beta_carrier(spec.get("c", 0.0), S.R_DEL[spec["delivery"]])
        results["supplementary"]["arms"][arm_key] = {
            "spec": dict(spec), "coeffs": coeffs, "carrier_beta": cbeta,
            "profiles": {}}
        for pk in ["A", "B", "C", "D", "E", "F"]:
            results["supplementary"]["arms"][arm_key]["profiles"][pk] = {}
            for gk in ["KRAS", "IDH"]:
                base_P = S.build_random(pk, gk, n=200)
                bp = S.profile_bp(pk)
                titr = S.titration_for(pk) if spec["dosing"] == "titr" else None
                sched = 3 if spec["dosing"] == "5on2off" else 2
                s = S.run_arm(base_P, bp, coeffs, titration=titr, sched=sched,
                              carrier_beta=cbeta, noise_seed=777100 + arm_idx)
                results["supplementary"]["arms"][arm_key]["profiles"][pk][gk] = s
                total += s["n"]
            t90 = float(np.mean([results["supplementary"]["arms"][arm_key]
                                 ["profiles"][pk][gk]["tolerable_closure_90d"]
                                 for gk in ["KRAS", "IDH"]]))
            print(f"[{arm_key} {pk}] tol90_mean={t90:.3f} "
                  + " ".join(
                      f"{gk}:tol90={results['supplementary']['arms'][arm_key]['profiles'][pk][gk]['tolerable_closure_90d']:.2f}"
                      f"/tox={results['supplementary']['arms'][arm_key]['profiles'][pk][gk]['N_toxic_frac']:.2f}"
                      f"/dose={results['supplementary']['arms'][arm_key]['profiles'][pk][gk].get('mean_dose_mult', float('nan')):.2f}"
                      for gk in ["KRAS", "IDH"]), flush=True)
        pm = {}
        for f in ("tolerable_closure_90d", "tolerable_closure_180d", "N_toxic_frac"):
            pm[f] = {pk: float(np.mean([results["supplementary"]["arms"][arm_key]
                                        ["profiles"][pk][gk][f]
                                        for gk in ["KRAS", "IDH"]]))
                     for pk in ["A", "B", "C", "D", "E", "F"]}
        pm["mean_tol90_all_profiles"] = float(np.mean(list(pm["tolerable_closure_90d"].values())))
        pm["mean_tox"] = float(np.mean(list(pm["N_toxic_frac"].values())))
        results["supplementary"]["profile_means"][arm_key] = pm
    results["supplementary"]["total_simulations"] = int(total)
    results["total_simulations_b10_next"] = int(
        results["total_simulations_b10_next"]) + int(total)
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE supplementary; TOTAL supp =", total,
          "; GRAND TOTAL =", results["total_simulations_b10_next"])


if __name__ == "__main__":
    main()
