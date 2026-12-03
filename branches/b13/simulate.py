"""
分支 b13：v19 前药 + 靶向递送联合（酶切连接子 h=5 × 靶向 R=4 / R=10）
================================================================================
定位：本文件是“假说 + 计算建模”研究的分支模拟，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

父版本：v19（pH 敏感前药）+ b04（酶切连接子最优 h=5，六画像均值 89.3%）
        + v09（靶向递送机制 c）+ b01（组合的教训：结局只由 (E_T, E_N) 决定）。

想法一句话：把 b04 最优的前药（酶切连接子，h=5）装进靶向载体——靶向先把
前药多送进肿瘤、少送进正常组织，前药再在酸性微环境里激活，看两道选择性
叠起来是继续往上走，还是撞上 b01 那个平台；以及靶向能不能修好前药在弱酸化
肿瘤（pH 6.8）下的崩盘。

联合规则（B13-1，乘积规则，串联过滤——本分支唯一新增内容，预先定好）：
  靶向递送与前药激活是先后作用于同一分子的两道过滤：分布 → 激活。
  设靶向因子为 (g_T, g_N)，前药激活系数为 b04 的酶切化学
  （pH50=6.9、leak=0.03、cap=0.90、h=5、A=5 固定剂量），则
      E_T_core^combo = min(10, g_T * A * act(pH_core))
      E_T_rim^combo  = min(10, g_T * A * act(pH_rim))
      E_N^combo      = max(0.1, g_N * A * act_N_eff)
  两道上限沿用 b01（v09 已自标“非常乐观/无先例”）：
      E_T ≤ 10：纳米粒肿瘤蓄积相对游离药通常只有约 2-3 倍（v09 §2.2）；
      E_N ≥ 0.1：正常摄取降 90% 对葡萄糖类似物没有先例（v09 §2.2）。
  上限/下限命中时记为 cap_hit / floor_hit。无上限诊断臂（C2）去掉两道
  上限，只为量“上限本身在结论里起了多大作用”（沿用 b01 的 C2u 思路）。

靶向分档（预先定好，沿用 v09 自己的 D 梯子——固定 E_N=0.5、E_T 递增）：
      R=4  → (g_T=2, g_N=0.5)   (= v09 D2 的数值；E_T=2 在 EPR 约 2-3 倍范围内)
      R=10 → (g_T=5, g_N=0.5)   (= v09 D3 的数值；E_T=5 已超过 EPR 量级，属乐观档)
  注意：R=10 的另一种合理拆分是固定 g_T=2、降 g_N 到 0.2；本分支不另设
  规则 S 臂，因为 E_N 下限 0.1 会让两种拆分在前药 E_N 已很低时退化为同一臂
  （见报告 §3.5 的事前推演与事后验证），改以无上限诊断臂 C2 检验规则敏感性。

单机制对照（同种子、同分母，配对比较）：
  S1 单前药：酶切 h=5（b04 最优），pH_T=6.5 与 6.8。
  S2 单靶向：(E_T, E_N)=(2, 0.5) R=4 与 (5, 0.5) R=10，无 pH 依赖，
      故 E_T_core=E_T_rim=g_T、E_N=g_N。
  V1 验证臂：单靶向强档 (10, 0.1)——联合 R=10（pH 6.5，主规则）封顶后应与
      此臂系数完全相同，用于数值验证“联合退化为单机制”的结构性结论。

基础模型：逐字复用 v19 的 simulate_v19_batch（v4 三药 + v19 核心/边缘空间
结构 + 画像定义 + 终点定义 + 采样框，n=200/臂，seed=20261203，同 v19/b04）。
给药只用持续（2）与 5给2停（3）。主分析固定剂量 A=5（v19/b04 主分析）。

扫描设计（B13-2）：
- G0 基线：无前药、无靶向三药（E_T=E_N=1），6 画像 x 2 给药 x 200 = 2,400
- S1 单前药：酶切 h=5，pH_T {6.5, 6.8}，6 x 2 x 200 = 4,800
- S2 单靶向：R {4, 10}，6 x 2 x 200 = 4,800
- C1 联合主规则 P（乘积 + 上限）：R {4, 10} x pH_T {6.5, 6.8}，6 x 2 x 200 = 9,600
- C2 联合无上限诊断：同 C1 网格、去掉 E_T 上限与 E_N 下限，= 9,600
- V1 单靶向强档 (10, 0.1) 验证臂：6 x 2 x 200 = 2,400
- 合计 33,600 次。

终点：与 v19/v4 相同（90 天闭环、可耐受闭环、逃逸、毒性；180 天复核）。
配对 Δ：同画像、同给药下所有臂共用同一批 200 个抽样参数，故臂间差值是
配对差值，报告配对 Δ 及其标准误（配对差的标准差 / √n），不按独立比例差算。
抽样噪声：每臂 n=200，50% 附近独立标准误约 3.5 个百分点；配对标准误通常
<2 个百分点。

参数来源标注：酶切化学 (pH50=6.9, leak=0.03, cap=0.90, h=5) 全部沿用 b04
的假设（h≥5 无先例、泄漏为假设值）；靶向 (g_T, g_N) 沿用 v09 机制 (c) 的
范围（E_T=5 已超 EPR 量级、E_N=0.1 无先例）；联合规则与两道上限是本分支
新增的建模假设，无实测数据。不编造实验数据。
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.expanduser("~/workspace/tumor-threshold-sim/versions/v19"))
import simulate as v19  # noqa: E402  (复用 v19 的 ODE、画像、终点、采样框)

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

PH_NORMAL = 7.4
CORE_RIM_DPH = 0.3
A_DOSE = 5.0

# 酶切连接子化学（逐字沿用 b04 的 CHEM["enzyme"]；全部是假设）
ENZYME = dict(pH50=6.9, leak=0.03, cap=0.90, h=5)
# 靶向递送分档（沿用 v09 D 梯子；E_T=5 已超 EPR 约 2-3 倍量级，属乐观档）
TARGET = {"R4": (2.0, 0.5), "R10": (5.0, 0.5)}
# 两道上限（沿用 b01；v09 已自标“非常乐观/无先例”）
ET_CAP = 10.0
EN_FLOOR = 0.1
N_PER_ARM = 200
PROFILES = ["A", "B", "C", "D", "E", "F"]


def prodrug_coeffs(pH_T, A=A_DOSE, chem=ENZYME):
    """b04 酶切前药系数（与 b04 chem_coefficients('enzyme', ...) 同构）。"""
    h, pH50, leak, cap = chem["h"], chem["pH50"], chem["leak"], chem["cap"]
    pH_core, pH_rim = pH_T - CORE_RIM_DPH, pH_T + CORE_RIM_DPH
    a_core = cap * float(v19.act_ph(pH_core, h, pH50))
    a_rim = cap * float(v19.act_ph(pH_rim, h, pH50))
    a_T_avg = 0.5 * (a_core + a_rim)
    a_N_raw = cap * float(v19.act_ph(PH_NORMAL, h, pH50))
    a_N_eff = min(1.0, a_N_raw + leak * (1.0 - a_N_raw))
    E_Tc, E_Tr, E_N = A * a_core, A * a_rim, A * a_N_eff
    R_eff = (0.5 * (E_Tc + E_Tr)) / E_N if E_N > 0 else float("inf")
    return {"E_T_core": E_Tc, "E_T_rim": E_Tr, "E_N": E_N, "R_eff": R_eff,
            "act_core": a_core, "act_rim": a_rim, "act_T_avg": a_T_avg,
            "act_N_eff": a_N_eff, "pH_core": pH_core, "pH_rim": pH_rim,
            "pH50": pH50, "leak": leak, "cap": cap, "A": A, "h": h}


def combine_coeffs(pd, g_T, g_N, caps=True):
    """B13-1 联合规则：靶向（分布）x 前药（激活），乘积 + 上限/下限。"""
    raw_Tc = g_T * pd["E_T_core"]
    raw_Tr = g_T * pd["E_T_rim"]
    raw_N = g_N * pd["E_N"]
    if caps:
        E_Tc = min(ET_CAP, raw_Tc)
        E_Tr = min(ET_CAP, raw_Tr)
        E_N = max(EN_FLOOR, raw_N)
    else:
        E_Tc, E_Tr, E_N = raw_Tc, raw_Tr, raw_N
    R_eff = (0.5 * (E_Tc + E_Tr)) / E_N if E_N > 0 else float("inf")
    return {"E_T_core": E_Tc, "E_T_rim": E_Tr, "E_N": E_N, "R_eff": R_eff,
            "raw_E_T_core": raw_Tc, "raw_E_T_rim": raw_Tr, "raw_E_N": raw_N,
            "cap_hit_core": bool(raw_Tc > ET_CAP) if caps else False,
            "cap_hit_rim": bool(raw_Tr > ET_CAP) if caps else False,
            "floor_hit_N": bool(raw_N < EN_FLOOR) if caps else False,
            "g_T": g_T, "g_N": g_N, "caps": caps,
            "prodrug": {k: pd[k] for k in ("E_T_core", "E_T_rim", "E_N", "R_eff")}}


def run_arm(base_P, bp, coeffs, sched):
    """返回 (summary, booleans)：summary 含 90/180 天终点；booleans 供配对 Δ 用。"""
    P = dict(base_P)
    m = len(base_P["K"])
    P["eff_auto"] = np.full(m, 0.6)
    P["eff_fao"] = np.full(m, 0.6)
    P["sched"] = np.full(m, sched, dtype=int)
    P["E_T_core"] = np.full(m, coeffs["E_T_core"])
    P["E_T_rim"] = np.full(m, coeffs["E_T_rim"])
    P["E_N"] = np.full(m, coeffs["E_N"])
    res = v19.simulate_v19_batch(P, bp)
    s = v19.summarise_v19("arm", res, bp)
    bools = {}
    for day in (90, 180):
        mm = v19.metrics_v19(res, bp, day)
        bools[f"tol_{day}"] = mm["tolerable_closure"]
        bools[f"closure_{day}"] = mm["closure"]
        bools[f"escape_{day}"] = mm["L_take"]
        bools[f"toxic_{day}"] = mm["toxic"]
    return s, bools


def main():
    results = {
        "branch": "b13",
        "parents": ["v19", "b04", "v09", "b01"],
        "idea": "v19/b04 最优前药（酶切连接子，h=5）+ v09 靶向递送（R=4、10）联合",
        "combination_rule": {
            "name": "B13-1 乘积规则（串联过滤：分布 -> 激活）",
            "formula": "E_T_core=min(10, g_T*A*act(pH_core)); "
                       "E_T_rim=min(10, g_T*A*act(pH_rim)); "
                       "E_N=max(0.1, g_N*A*act_N_eff)",
            "caps": {"E_T_max": ET_CAP, "E_N_min": EN_FLOOR,
                     "basis": "沿用 b01；v09 已自标 E_T=10 非常乐观、E_N=0.1 无先例"},
            "target_splits": {"R4": {"g_T": 2.0, "g_N": 0.5},
                              "R10": {"g_T": 5.0, "g_N": 0.5}},
            "target_split_basis": "沿用 v09 D 梯子（固定 E_N=0.5、E_T 递增）；"
                                  "R=10 的另一拆分 (g_T=2, g_N=0.2) 未另设臂，"
                                  "因 E_N 下限 0.1 会让它在前药 E_N 已很低时退化为同一臂，"
                                  "改以无上限诊断臂 C2 检验规则敏感性",
            "prodrug_chem": {"enzyme": ENZYME, "A": A_DOSE,
                             "basis": "逐字沿用 b04；h>=5 无先例、泄漏为假设值"},
        },
        "note": "pH50/leak/cap/h、靶向 (g_T, g_N)、联合规则与两道上限全部是假设，"
                "未见针对本假说分子的公开数据；不编造实验数据。",
    }
    total = 0
    bools_store = {}

    def do_arm(store_name, store, key, coeffs, n=N_PER_ARM):
        """跑一个臂（6 画像 x 2 给药），存 summary 与布尔数组。"""
        nonlocal total
        store[key] = {"coeffs": coeffs, "profiles": {}}
        for pk in PROFILES:
            base_P = v19.build_profile_random(pk, n=n)
            bp = v19.profile_bp(pk)
            store[key]["profiles"][pk] = {}
            for sched in (2, 3):
                s, b = run_arm(base_P, bp, coeffs, sched)
                store[key]["profiles"][pk][f"sched{sched}"] = s
                bools_store[f"{store_name}|{key}|{pk}|{sched}"] = b
                total += s["n"]
        tol3 = [store[key]["profiles"][pk]["sched3"]["tolerable_closure_90d"]
                for pk in PROFILES]
        print(f"[{key} sched3] mean_tol90={np.mean(tol3):.3f} " +
              " ".join(f"{pk}={t:.2f}" for pk, t in zip(PROFILES, tol3)))

    # ---------- 机制解析：单前药与联合的系数 ----------
    results["mechanism"] = {}
    for pH_T in (6.5, 6.8):
        pd = prodrug_coeffs(pH_T)
        results["mechanism"][f"prodrug_only_pH{pH_T}"] = {
            k: (round(v, 4) if isinstance(v, float) else v) for k, v in pd.items()}
        print(f"[mech prodrug pH={pH_T}] E_Tcore={pd['E_T_core']:.2f} "
              f"E_Trim={pd['E_T_rim']:.2f} E_N={pd['E_N']:.3f} R={pd['R_eff']:.2f}")
        for rk, (g_T, g_N) in TARGET.items():
            for caps in (True, False):
                c = combine_coeffs(pd, g_T, g_N, caps=caps)
                key = f"combined_{rk}_pH{pH_T}_{'capped' if caps else 'uncapped'}"
                results["mechanism"][key] = {
                    k: (round(v, 4) if isinstance(v, float) else v)
                    for k, v in c.items() if k != "prodrug"}
                print(f"[mech {key}] E_Tcore={c['E_T_core']:.2f} "
                      f"E_Trim={c['E_T_rim']:.2f} E_N={c['E_N']:.3f} R={c['R_eff']:.2f} "
                      f"(raw {c['raw_E_T_core']:.2f}/{c['raw_E_T_rim']:.2f}/{c['raw_E_N']:.3f}) "
                      f"cap_core={c['cap_hit_core']} cap_rim={c['cap_hit_rim']} "
                      f"floor_N={c['floor_hit_N']}")

    # ---------- G0 基线 ----------
    results["G0_baseline"] = {}
    do_arm("G0_baseline", results["G0_baseline"], "baseline",
           {"E_T_core": 1.0, "E_T_rim": 1.0, "E_N": 1.0, "R_eff": 1.0})

    # ---------- S1 单前药（酶切 h=5），pH 6.5 / 6.8 ----------
    results["S1_prodrug_only"] = {}
    for pH_T in (6.5, 6.8):
        do_arm("S1_prodrug_only", results["S1_prodrug_only"], f"pH{pH_T}", prodrug_coeffs(pH_T))

    # ---------- S2 单靶向，R=4 / R=10 ----------
    results["S2_targeted_only"] = {}
    for rk, (g_T, g_N) in TARGET.items():
        do_arm("S2_targeted_only", results["S2_targeted_only"], rk,
               {"E_T_core": g_T, "E_T_rim": g_T, "E_N": g_N,
                "R_eff": g_T / g_N, "g_T": g_T, "g_N": g_N})

    # ---------- C1 联合主规则 P（乘积 + 上限），R x pH ----------
    results["C1_combined_capped"] = {}
    for pH_T in (6.5, 6.8):
        pd = prodrug_coeffs(pH_T)
        for rk, (g_T, g_N) in TARGET.items():
            do_arm("C1_combined_capped", results["C1_combined_capped"], f"{rk}_pH{pH_T}",
                   combine_coeffs(pd, g_T, g_N, caps=True))

    # ---------- C2 联合无上限诊断，同网格 ----------
    results["C2_combined_uncapped"] = {}
    for pH_T in (6.5, 6.8):
        pd = prodrug_coeffs(pH_T)
        for rk, (g_T, g_N) in TARGET.items():
            do_arm("C2_combined_uncapped", results["C2_combined_uncapped"], f"{rk}_pH{pH_T}",
                   combine_coeffs(pd, g_T, g_N, caps=False))

    # ---------- V1 验证臂：单靶向强档 (10, 0.1) ----------
    results["V1_targeted_strong"] = {}
    do_arm("V1_targeted_strong", results["V1_targeted_strong"], "D6s_10_0.1",
           {"E_T_core": 10.0, "E_T_rim": 10.0, "E_N": 0.1, "R_eff": 100.0,
            "g_T": 10.0, "g_N": 0.1})

    # ---------- 配对 Δ：联合 vs 最优单亲本（同画像、同给药、同 pH） ----------
    # 单亲本：单前药（同 pH）与单靶向（同 R）；取两者中较高的可耐受闭环为对照。
    results["paired_delta"] = {}
    for pH_T in (6.5, 6.8):
        for rk in ("R4", "R10"):
            for sched in (2, 3):
                key = f"{rk}_pH{pH_T}_sched{sched}"
                results["paired_delta"][key] = {}
                for pk in PROFILES:
                    cb = bools_store[f"C1_combined_capped|{rk}_pH{pH_T}|{pk}|{sched}"]["tol_90"]
                    pb = bools_store[f"S1_prodrug_only|pH{pH_T}|{pk}|{sched}"]["tol_90"]
                    tb = bools_store[f"S2_targeted_only|{rk}|{pk}|{sched}"]["tol_90"]
                    # 最优单亲本：逐样本取 max（即任一单机制能闭环就算单机制能闭环）
                    best_single = pb | tb
                    d = cb.astype(float) - best_single.astype(float)
                    # 相对单前药、相对单靶向的配对 Δ
                    d_pd = cb.astype(float) - pb.astype(float)
                    d_tg = cb.astype(float) - tb.astype(float)
                    results["paired_delta"][key][pk] = {
                        "combined_tol90": float(cb.mean()),
                        "prodrug_only_tol90": float(pb.mean()),
                        "targeted_only_tol90": float(tb.mean()),
                        "best_single_tol90": float(best_single.mean()),
                        "delta_vs_best_single_pp": float(d.mean() * 100),
                        "delta_vs_best_single_se_pp": float(d.std(ddof=1) / np.sqrt(len(d)) * 100),
                        "delta_vs_prodrug_pp": float(d_pd.mean() * 100),
                        "delta_vs_prodrug_se_pp": float(d_pd.std(ddof=1) / np.sqrt(len(d_pd)) * 100),
                        "delta_vs_targeted_pp": float(d_tg.mean() * 100),
                        "delta_vs_targeted_se_pp": float(d_tg.std(ddof=1) / np.sqrt(len(d_tg)) * 100),
                    }
                row = results["paired_delta"][key]
                print(f"[paired {key}] vs_best_single: " +
                      " ".join(f"{pk}={row[pk]['delta_vs_best_single_pp']:+.1f}±"
                               f"{row[pk]['delta_vs_best_single_se_pp']:.1f}"
                               for pk in PROFILES))

    # ---------- 封顶 vs 无上限：配对 Δ（C1 vs C2，同 R、同 pH） ----------
    results["cap_effect"] = {}
    for pH_T in (6.5, 6.8):
        for rk in ("R4", "R10"):
            for sched in (2, 3):
                key = f"{rk}_pH{pH_T}_sched{sched}"
                results["cap_effect"][key] = {}
                for pk in PROFILES:
                    b1 = bools_store[f"C1_combined_capped|{rk}_pH{pH_T}|{pk}|{sched}"]["tol_90"]
                    b2 = bools_store[f"C2_combined_uncapped|{rk}_pH{pH_T}|{pk}|{sched}"]["tol_90"]
                    d = b2.astype(float) - b1.astype(float)
                    results["cap_effect"][key][pk] = {
                        "capped_tol90": float(b1.mean()),
                        "uncapped_tol90": float(b2.mean()),
                        "delta_uncapped_minus_capped_pp": float(d.mean() * 100),
                        "delta_se_pp": float(d.std(ddof=1) / np.sqrt(len(d)) * 100),
                    }

    # ---------- V1 验证：联合 R=10（pH 6.5，主规则）是否与单靶向强档逐位相同 ----------
    results["V1_degeneracy_check"] = {}
    identical = True
    for pk in PROFILES:
        for sched in (2, 3):
            b1 = bools_store[f"C1_combined_capped|R10_pH6.5|{pk}|{sched}"]["tol_90"]
            b2 = bools_store[f"V1_targeted_strong|D6s_10_0.1|{pk}|{sched}"]["tol_90"]
            same = bool(np.array_equal(b1, b2))
            identical = identical and same
            results["V1_degeneracy_check"][f"{pk}_sched{sched}"] = {
                "combined_R10_tol90": float(b1.mean()),
                "targeted_strong_tol90": float(b2.mean()),
                "identical_booleans": same}
    results["V1_degeneracy_check"]["all_identical"] = identical
    print(f"[V1 degeneracy] combined R10 pH6.5 == single targeted-strong (10,0.1): {identical}")

    results["total_simulations_b13"] = int(total)
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    np.savez_compressed(
        os.path.join(OUTDIR, "b13_booleans.npz"),
        **{k.replace("|", "__"): v["tol_90"] for k, v in bools_store.items()})
    print("WROTE results.json + b13_booleans.npz; TOTAL b13 =", total)
    return results


if __name__ == "__main__":
    main()
