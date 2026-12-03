"""
分支 b04：v19 的 pH 激活阈值与前药化学
================================================
定位：本文件是“假说 + 计算建模”研究的分支模拟，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

父版本：v19（pH 敏感前药）。v19 只做了 h=1、4（+滴定臂 h=2），
且三种前药化学未区分。本分支补上 h=2、3、5、6，并对比三种前药化学。

基础模型：逐字复用 v19 的 simulate_v19_batch（v4 三药 + v19 核心/边缘
空间结构 + 画像定义 + 终点定义 + 采样框）。本文件只新增“化学参数化”
一层：把 v19 的 (pH50=7.0, leak, A=5) 换成按化学区分的
(pH50_chem, leak_chem, cap_chem)，激活函数形式与 v19 完全相同：
    act(pH) = cap * 1 / (1 + 10^{h*(pH-pH50)})
    act_N_eff = act(7.4) + leak*(1-act(7.4))，截断到 1
    E_T_core = A*act(pH_core), E_T_rim = A*act(pH_rim), E_N = A*act_N_eff
    pH_core = pH_T-0.3, pH_rim = pH_T+0.3（沿用 v19）

三种化学的参数设定（全部是假设；文献只能给方向，不能给数值——见 §参数来源）：
  (a) hydrazone 腙键（酸敏感水解）：
      pH50=7.0（与 v19 相同，作为参照锚点），leak=0.10，cap=1.00。
      依据方向：腙键水解速率约每 pH 单位变化 ~10 倍（即天然 h≈1，
      v19 已述）；腙键连接子在血浆/中性 pH 下有可测的自发水解，
      文献中有腙键 ADC 连接子血浆不稳定性的定性报道（方向性参考，
      无本分子数值），故三种化学中泄漏设定最高。
  (b) acetal 缩醛（酸敏感）：
      pH50=6.7，leak=0.05，cap=1.00。
      依据方向：缩醛/缩酮类在中性 pH 下通常比腙键更稳定、需更酸
      的环境才快速水解（内体 pH 5-6 量级的定性描述），故 pH50 设得
      比腙键低 0.3、泄漏设为腙键的一半。注意：这意味着在肿瘤细胞外
      pH 6.5 时缩醛激活本身就偏慢——这是该化学的内在代价，不是优点。
  (c) enzyme 酶切连接子（肿瘤相关酶切，如组织蛋白酶）：
      pH50=6.9，leak=0.03，cap=0.90。
      依据方向：组织蛋白酶可切连接子（如 Val-Cit 二肽）在 ADC 中确有
      先例（定性先例，无本分子数据）；切割依赖酶而非质子本身，但组织
      蛋白酶是溶酶体酸性蛋白酶、酸性微环境中活性更高，故仍用 pH 作代理
      变量、pH50 取 6.9；正常组织/巨噬细胞亦有组织蛋白酶，故泄漏不为零，
      设为三者最低 0.03；肿瘤内酶表达不均一（并非每个肿瘤细胞都高表达），
      故激活上限 cap=0.90（假设）。h 在此化学中解释为“酶活性梯度的
      等效陡度”，同样是假设。
  共同诚实标注：三种化学的天然 h 都≈1（单键水解/单酶切无协同），
  h=2、3、5、6 各档对三种化学都是“假设能做出协同开关”的反事实；
  本分支扫 h 是为了回答“要多陡才够”，不是声称某化学已做到该 h。
  pH50/leak/cap 的具体数值均为假设，未见针对本假说分子的公开数据，
  不得引用为实测值。

扫描设计（B04-1）：
- G1 主网格：h {2,3,5,6} x 化学 {hydrazone, acetal, enzyme} x 6 画像
  x 给药 {持续(2), 5给2停(3)} x n=100，pH_T=6.5，A=5 固定剂量。
  计 4*3*6*2*100 = 14,400 次。
- G0 基线：无前药三药（E_T=E_N=1），6 画像 x 2 给药 x n=100 = 1,200 次。
  与 v19 G0 同种子、同采样框前缀（n=100 为 v19 n=150 的前 100 次抽样）。
- T1 剂量滴定臂：每种化学取其主网格最优 h（预先定好的选择规则：
  6 画像 5给2停可耐受闭环均值最高者），A 滴定使 E_T_avg=2（沿用 v19 S3），
  6 画像 x 2 给药 x n=100 = 3,600 次。
- L1 泄漏扫：每种化学取其最优 h，泄漏 {0,0.02,0.05,0.08,0.10,0.15,0.20,0.30}
  （反事实扫：假设该化学的泄漏是这个值），5给2停，6 画像 x n=80
  = 3*8*6*80 = 11,520 次。用于找“泄漏超过多少时前药反而不如不用”
  （与同画像 G0 基线 5给2停可耐受闭环比较）。
- P1 酸化程度扫：每种化学取其最优 h，pH_T {6.2,6.8}，5给2停，
  6 画像 x n=100 = 3,600 次。检验缩醛低 pH50 在偏弱酸化肿瘤中的代价。
- 合计 34,320 次。

终点：与 v19/v4 相同（90 天闭环、可耐受闭环、逃逸、毒性；180 天复核）。
抽样噪声：主网格每臂 n=100，50% 附近标准误约 5.0 个百分点；L1 每臂
n=80，标准误约 5.6 个百分点。刚过线的结论需按噪声解读。
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.expanduser("~/workspace/tumor-threshold-sim/versions/v19"))
import simulate as v19  # noqa: E402  (复用 v19 的 ODE、画像、终点；只改化学参数化)

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

PH_NORMAL = 7.4
CORE_RIM_DPH = 0.3
A_DOSE = 5.0

# 三种化学的参数设定（假设；依据方向见文件头，不得引用为实测值）
CHEM = {
    "hydrazone": dict(
        label="hydrazone_腙键_酸敏感水解", pH50=7.0, leak=0.10, cap=1.00,
        basis="腙键水解速率约每pH单位~10倍（天然h≈1）；血浆/中性pH下有可测自发水解，"
              "腙键ADC连接子血浆不稳定性有定性文献报道；泄漏三者最高。数值均为假设。"),
    "acetal": dict(
        label="acetal_缩醛_酸敏感", pH50=6.7, leak=0.05, cap=1.00,
        basis="缩醛/缩酮中性pH下比腙键更稳定、需更酸环境才快速水解（内体pH 5-6量级定性描述）；"
              "故pH50低0.3、泄漏为腙键一半。pH 6.5时激活偏慢是其内在代价。数值均为假设。"),
    "enzyme": dict(
        label="enzyme_酶切连接子_组织蛋白酶", pH50=6.9, leak=0.03, cap=0.90,
        basis="组织蛋白酶可切连接子（Val-Cit型）在ADC中有定性先例；切割依赖酶而非质子，"
              "但组织蛋白酶为溶酶体酸性蛋白酶、酸性微环境活性更高，故以pH为代理变量；"
              "正常组织/巨噬细胞亦有组织蛋白酶故泄漏非零；肿瘤内酶表达不均一故cap=0.90。数值均为假设。"),
}


def chem_coefficients(chem, pH_T, h, leak=None, A=A_DOSE, pH50=None, spatial=True):
    """与 v19 prodrug_coefficients 同构，只多一个 cap（肿瘤激活上限）。"""
    c = CHEM[chem]
    pH50 = c["pH50"] if pH50 is None else pH50
    leak = c["leak"] if leak is None else leak
    cap = c["cap"]
    if spatial:
        pH_core, pH_rim = pH_T - CORE_RIM_DPH, pH_T + CORE_RIM_DPH
    else:
        pH_core = pH_rim = pH_T
    a_core = cap * float(v19.act_ph(pH_core, h, pH50))
    a_rim = cap * float(v19.act_ph(pH_rim, h, pH50))
    a_T_avg = 0.5 * (a_core + a_rim)
    a_N_raw = cap * float(v19.act_ph(PH_NORMAL, h, pH50))
    a_N_eff = min(1.0, a_N_raw + leak * (1.0 - a_N_raw))
    E_Tc, E_Tr, E_N = A * a_core, A * a_rim, A * a_N_eff
    R_eff = (0.5 * (E_Tc + E_Tr)) / E_N if E_N > 0 else float("inf")
    return {"E_T_core": E_Tc, "E_T_rim": E_Tr, "E_N": E_N, "R_eff": R_eff,
            "act_core": a_core, "act_rim": a_rim, "act_T_avg": a_T_avg,
            "act_N_raw": a_N_raw, "act_N_eff": a_N_eff,
            "pH_core": pH_core, "pH_rim": pH_rim,
            "pH50": pH50, "leak": leak, "cap": cap, "A": A, "chem": chem}


def run_arm(base_P, bp, coeffs, sched):
    P = dict(base_P)
    m = len(base_P["K"])
    P["eff_auto"] = np.full(m, 0.6)
    P["eff_fao"] = np.full(m, 0.6)
    P["sched"] = np.full(m, sched, dtype=int)
    P["E_T_core"] = np.full(m, coeffs["E_T_core"])
    P["E_T_rim"] = np.full(m, coeffs["E_T_rim"])
    P["E_N"] = np.full(m, coeffs["E_N"])
    res = v19.simulate_v19_batch(P, bp)
    return v19.summarise_v19("arm", res, bp)


def main():
    results = {
        "branch": "b04",
        "parent": "v19",
        "idea": "v19 pH前药的激活阈值 h=2/3/5/6 与三种前药化学（腙键/缩醛/酶切）的对比",
        "chemistry_params": {k: {"pH50": v["pH50"], "leak_native": v["leak"],
                                 "cap": v["cap"], "basis": v["basis"]}
                             for k, v in CHEM.items()},
        "note": "pH50/leak/cap/h 均为假设，未见针对本假说分子的公开数据；"
                "三种化学的天然 h 均≈1，h>=2 各档均为反事实（假设能做出协同开关）。",
        "activation": "act(pH)=cap/(1+10^{h*(pH-pH50)}); "
                      "act_N_eff=act(7.4)+leak*(1-act(7.4)); A=5 固定剂量主分析",
    }
    total = 0
    profiles = ["A", "B", "C", "D", "E", "F"]
    hs = [2, 3, 5, 6]
    chems = ["hydrazone", "acetal", "enzyme"]

    # ---------- 机制解析表：每种化学 x 每档 h 的 E_T/E_N/R_eff ----------
    results["mechanism"] = {}
    for chem in chems:
        for h in hs:
            c = chem_coefficients(chem, 6.5, h)
            results["mechanism"][f"{chem}_h{h}"] = {
                k: (round(v, 4) if isinstance(v, float) else v)
                for k, v in c.items() if k in
                ("E_T_core", "E_T_rim", "E_N", "R_eff", "act_core", "act_rim",
                 "act_T_avg", "act_N_eff", "pH50", "leak", "cap", "A")}
            print(f"[mech {chem} h={h}] E_Tcore={c['E_T_core']:.2f} "
                  f"E_Trim={c['E_T_rim']:.2f} E_N={c['E_N']:.2f} R={c['R_eff']:.2f} "
                  f"act_Tavg={c['act_T_avg']:.3f}")

    # ---------- G0 基线：无前药三药 ----------
    results["G0_baseline_no_prodrug"] = {}
    base_coeffs = {"E_T_core": 1.0, "E_T_rim": 1.0, "E_N": 1.0, "R_eff": 1.0}
    for pk in profiles:
        base_P = v19.build_profile_random(pk, n=100)
        bp = v19.profile_bp(pk)
        results["G0_baseline_no_prodrug"][pk] = {}
        for sched in (2, 3):
            s = run_arm(base_P, bp, base_coeffs, sched)
            results["G0_baseline_no_prodrug"][pk][f"sched{sched}"] = s
            total += s["n"]
            print(f"[G0 {pk} sched{sched}] tol90={s['tolerable_closure_90d']:.3f} "
                  f"closure90={s['closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # ---------- G1 主网格 ----------
    results["G1_main"] = {}
    for chem in chems:
        for h in hs:
            coeffs = chem_coefficients(chem, 6.5, h)
            key = f"{chem}_h{h}"
            results["G1_main"][key] = {"coeffs": coeffs, "profiles": {}}
            for pk in profiles:
                base_P = v19.build_profile_random(pk, n=100)
                bp = v19.profile_bp(pk)
                results["G1_main"][key]["profiles"][pk] = {}
                for sched in (2, 3):
                    s = run_arm(base_P, bp, coeffs, sched)
                    results["G1_main"][key]["profiles"][pk][f"sched{sched}"] = s
                    total += s["n"]
            # 汇总打印（5给2停）
            tol3 = [results["G1_main"][key]["profiles"][pk]["sched3"]
                    ["tolerable_closure_90d"] for pk in profiles]
            n_over = sum(t >= 0.50 for t in tol3)
            print(f"[G1 {key} sched3] mean_tol={np.mean(tol3):.3f} "
                  f"over50={n_over}/6 " +
                  " ".join(f"{pk}={t:.2f}" for pk, t in zip(profiles, tol3)))

    # ---------- 最优 h 选择（预先定好的规则）：6 画像 5给2停可耐受闭环均值最高 ----------
    best_h = {}
    for chem in chems:
        scores = {}
        for h in hs:
            key = f"{chem}_h{h}"
            scores[h] = float(np.mean([
                results["G1_main"][key]["profiles"][pk]["sched3"]
                ["tolerable_closure_90d"] for pk in profiles]))
        best_h[chem] = max(scores, key=scores.get)
        print(f"[best_h {chem}] h={best_h[chem]} scores=" +
              ", ".join(f"h{h}={s:.3f}" for h, s in scores.items()))
    results["best_h_by_chem"] = best_h

    # ---------- T1 剂量滴定臂：A 滴定使 E_T_avg=2（沿用 v19 S3） ----------
    results["T1_titrated_dose"] = {}
    for chem in chems:
        h = best_h[chem]
        c0 = chem_coefficients(chem, 6.5, h, A=1.0)
        A_tit = 2.0 / c0["act_T_avg"]
        coeffs = chem_coefficients(chem, 6.5, h, A=A_tit)
        key = f"{chem}_h{h}_titrated"
        results["T1_titrated_dose"][key] = {"coeffs": coeffs, "A_titrated": A_tit,
                                            "profiles": {}}
        for pk in profiles:
            base_P = v19.build_profile_random(pk, n=100)
            bp = v19.profile_bp(pk)
            results["T1_titrated_dose"][key]["profiles"][pk] = {}
            for sched in (2, 3):
                s = run_arm(base_P, bp, coeffs, sched)
                results["T1_titrated_dose"][key]["profiles"][pk][f"sched{sched}"] = s
                total += s["n"]
        tol3 = [results["T1_titrated_dose"][key]["profiles"][pk]["sched3"]
                ["tolerable_closure_90d"] for pk in profiles]
        print(f"[T1 {key} A={A_tit:.2f} sched3] mean_tol={np.mean(tol3):.3f} " +
              " ".join(f"{pk}={t:.2f}" for pk, t in zip(profiles, tol3)))

    # ---------- L1 泄漏扫：最优 h，泄漏反事实扫，5给2停 ----------
    leak_grid = [0.0, 0.02, 0.05, 0.08, 0.10, 0.15, 0.20, 0.30]
    results["L1_leak_sweep"] = {}
    for chem in chems:
        h = best_h[chem]
        results["L1_leak_sweep"][chem] = {"h": h, "by_leak": {}}
        for lk in leak_grid:
            coeffs = chem_coefficients(chem, 6.5, h, leak=lk)
            lk_key = f"leak{lk:g}"
            results["L1_leak_sweep"][chem]["by_leak"][lk_key] = {
                "coeffs": {k: coeffs[k] for k in ("E_T_core", "E_T_rim", "E_N", "R_eff")},
                "profiles": {}}
            for pk in profiles:
                base_P = v19.build_profile_random(pk, n=80)
                bp = v19.profile_bp(pk)
                s = run_arm(base_P, bp, coeffs, 3)
                results["L1_leak_sweep"][chem]["by_leak"][lk_key]["profiles"][pk] = s
                total += s["n"]
            tol = [results["L1_leak_sweep"][chem]["by_leak"][lk_key]["profiles"][pk]
                   ["tolerable_closure_90d"] for pk in profiles]
            print(f"[L1 {chem} h={h} leak={lk:g} sched3] mean_tol={np.mean(tol):.3f} " +
                  " ".join(f"{pk}={t:.2f}" for pk, t in zip(profiles, tol)))

    # 泄漏反超阈值：每画像、每种化学，取可耐受闭环首次低于 G0 基线（5给2停）
    # 的泄漏档；并给出“仍≥基线”的最大泄漏档（区间形式，含抽样噪声 caveat）。
    results["leak_crossover"] = {}
    for chem in chems:
        h = best_h[chem]
        results["leak_crossover"][chem] = {"h": h, "per_profile": {}}
        for pk in profiles:
            base_tol = results["G0_baseline_no_prodrug"][pk]["sched3"]["tolerable_closure_90d"]
            below = None
            last_above = None
            for lk in leak_grid:
                t = results["L1_leak_sweep"][chem]["by_leak"][f"leak{lk:g}"]["profiles"][pk][
                    "tolerable_closure_90d"]
                if t < base_tol and below is None:
                    below = lk
                if t >= base_tol:
                    last_above = lk
            results["leak_crossover"][chem]["per_profile"][pk] = {
                "baseline_tol90_sched3": base_tol,
                "first_leak_below_baseline": below,
                "last_leak_at_or_above_baseline": last_above,
                "crossover_interval": f"({last_above}, {below}]" if below is not None
                                      else f"> {leak_grid[-1]} (未反超)",
            }
            print(f"[crossover {chem} {pk}] baseline={base_tol:.3f} "
                  f"first_below={below} last_above={last_above}")

    # ---------- P1 酸化程度扫：最优 h，pH_T 6.2/6.8，5给2停 ----------
    results["P1_pH_sweep"] = {}
    for chem in chems:
        h = best_h[chem]
        results["P1_pH_sweep"][chem] = {"h": h, "by_pH": {}}
        for pH_T in [6.2, 6.8]:
            coeffs = chem_coefficients(chem, pH_T, h)
            key = f"pH{pH_T}"
            results["P1_pH_sweep"][chem]["by_pH"][key] = {
                "coeffs": {k: coeffs[k] for k in ("E_T_core", "E_T_rim", "E_N", "R_eff")},
                "profiles": {}}
            for pk in profiles:
                base_P = v19.build_profile_random(pk, n=100)
                bp = v19.profile_bp(pk)
                s = run_arm(base_P, bp, coeffs, 3)
                results["P1_pH_sweep"][chem]["by_pH"][key]["profiles"][pk] = s
                total += s["n"]
            tol = [results["P1_pH_sweep"][chem]["by_pH"][key]["profiles"][pk]
                   ["tolerable_closure_90d"] for pk in profiles]
            print(f"[P1 {chem} h={h} pH={pH_T} sched3] mean_tol={np.mean(tol):.3f} " +
                  " ".join(f"{pk}={t:.2f}" for pk, t in zip(profiles, tol)))

    results["total_simulations_b04"] = int(total)
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL b04 =", total)
    return results


if __name__ == "__main__":
    main()
