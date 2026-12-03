"""
分支 b03：v16 的基因型组合 —— KRAS+IDH / TP53+KRAS 双突变，IDH 换 R 档
================================================================================
定位：本文件是“假说 + 计算建模”研究的分支 b03，从 v16 分出，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

想法一句话：v16 只算了单基因型（KRAS / IDH / TP53 各自）；真实肿瘤里
TP53+KRAS 双突变很常见，KRAS+IDH 双突变罕见但存在——双突变是把两个
单突变的代谢表型“叠加”后更好打还是更难打？核心冲突是 KRAS 的高 alt
（0.40–0.80）与 IDH 的低 alt（0.00–0.25）：以谁为主，本分支不靠拍脑袋，
靠三档 alt 规则实测（KRAS 主导 / IDH 主导 / 中间）看结局跟哪一档走。

基础模型：逐字复用 v16 的 simulate.py（即 v4 三药 ODE + v09 递送 + v13
基因型）：H/L/N；Hill 阈值抑制 + logistic 竞争 + H→L 突变；R_H=0.9/d、
R_L=0.45/d、R_N=0.40/d；三药 = 糖药 + 自噬抑制 eff_auto=0.6 + FAO 抑制
eff_fao=0.6；毒性与终点定义与 v4/v09/v13/v16 完全一致（闭环 = H<0.15 且
H<0.3×对照、L 未接管；毒性 = 前 30 天 N 谷值 < f1×N0 或 N30 < f2×对照 N30；
可耐受闭环 = 闭环且非毒性）。患者画像 A–F 逐字沿用 v4。Euler dt=0.2 天，
至 180 天。递送 R4 (E_T=2, E_N=0.5)、R25 (E_T=5, E_N=0.2) 逐字沿用 v16。

本分支唯一新增 = 双突变基因型组合规则 [B03-1] + IDH 新 R 档 [B03-2]：

[B03-1] 组合规则（全部是“假设”，数值未见公开数据；规则本身在 §2 写清）：
  对数尺度量（K、g_up、u_L、r_mult）取几何平均——两个单突变分布的
  几何中点，编码“两条通路都部分起作用，谁也不独占”：
    K:    logU( sqrt(lo1*lo2), sqrt(hi1*hi2) )
    g_up: U( sqrt(lo1*lo2), sqrt(hi1*hi2) )
    u_L:  U( sqrt(lo1*lo2), sqrt(hi1*hi2) )
    r_mult: sqrt(m1*m2)
  线性量 alt 取两区间的中点（算术平均）作为主规则：
    alt 主规则（mid）: U( (lo1+lo2)/2, (hi1+hi2)/2 )
  alt 冲突另设两档敏感性规则（只用于 KRAS+IDH，见 [B03-1b]）：
    alt=kras: U(0.40, 0.80)（v13 KRAS 原样——KRAS 主导）
    alt=idh:  U(0.00, 0.25)（v13 IDH 原样——IDH 主导）
  三档 alt 规则共用同一批 K/n/u_L/u_N/c_L/mu/g_up 抽样（alt 用独立 RNG
  单独抽），三档之间的差异只来自 alt，不受抽样噪声污染。
  TP53+KRAS 的 alt 无冲突（两边都高 0.20–0.85 / 0.40–0.80），只跑
  mid 规则 U(0.30, 0.83)。
  r_mult 只作用于肿瘤 rH/rL，不作用于 rN（v13 [V13-2b] 修正，沿用）。

[B03-2] IDH 单独换 R 档（与 v16 的 R1/R4/R10/R25 对照，分解 E_T 与 E_N）：
    R2  (E_T=2, E_N=1.0)   只加肿瘤富集、不降正常摄取——E_T 单独的账
    R8  (E_T=2, E_N=0.25)  与 R4 同 E_T、正常摄取再降一半——E_N 单独的账
    R50 (E_T=5, E_N=0.10)  前药上限之外再探一档——E_N=0.1 还买得到东西吗
  IDH 臂与 v16 主臂共用同一批 base_P（同种子、同偏移），与 v16 的
  R1/R4/R10/R25 逐格配对比较。

参数设定依据（逐项标注，查不到写明）：
- KRAS 定性方向有文献：KRAS 驱动糖酵解增强与 GLUT1 上调、谷氨酰胺
  依赖（Ying et al., Cell 2012；Son et al., Nature 2013）。
- IDH 定性方向有文献：IDH1/2 突变产 2-HG（Dang et al., Nature 2009）。
- TP53 定性方向有文献：p53 调控代谢（Vousden & Ryan, Nat Rev Cancer 2009）。
- KRAS+IDH 共现频率：肝内胆管癌队列里 IDH1 与 KRAS 呈互斥
  （Lowery et al., Clin Cancer Res 2018，n=195，IDH1:KRAS 互斥 p=0.046；
  另一肝内胆管癌队列亦报“KRAS 与 IDH1 互斥，无一例双突变”），
  但也有队列未见互斥——KRAS+IDH 双突变罕见，是假设性压力测试，
  不是常见亚组。本分支不把 (a) 当作常见临床人群。
- TP53+KRAS 共现频率：胰腺癌 / 结直肠癌里常见双突变（胰腺癌基因组
  聚类 Cluster 1 即 KRAS+TP53+SMAD4；KRAS G12C 队列里 TP53 共现
  OR 1.3（结直肠）/ 3.7（胰腺））——(b) 是真实存在的常见亚组。
- 双突变组合数值（几何平均 / 中点规则）：未见公开数据，按假设处理。
  没有任何文献以本模型的单位报告过双突变基因型的 K/alt 值。
- 递送系数 E_T/E_N：未见针对本假说分子的公开数据，按假设处理；
  只有 R=4 档落在 FDG 摄取比（2–5 倍）的文献量级内。

扫描设计（合计 94,800 次）：
- G1 (a) KRAS+IDH 主规则 alt=mid：6 画像 × R4/R25 × 2 给药 × n=500
  = 12,000 次。
- G2 (a) alt 敏感性 alt=kras / alt=idh：2 规则 × 6 画像 × R4/R25 ×
  2 给药 × n=500 = 24,000 次（与 G1 配对，只差 alt）。
- G6 (a) K 规则敏感性 K=kras / K=idh：2 规则 × 6 画像 × R4/R25 ×
  2 给药 × n=500 = 24,000 次（与 G1 配对，只差 K；检验“解锁”结论
  是不是几何平均规则的人为产物——若 KRAS 主导 K，结局应回到 KRAS
  单突变；若 IDH 主导 K，结局应回到 IDH 单突变）。
- G3 (b) TP53+KRAS：6 画像 × R4/R25 × 2 给药 × n=500 = 12,000 次。
- G4 (c) IDH 新 R 档 R2/R8/R50：6 画像 × 3 档 × 2 给药 × n=500
  = 18,000 次（与 v16 的 IDH R1/R4/R10/R25 配对）。
- G5 配对扰动（最坏角落）：A/B/C 画像 × (a)-mid/(b) × R4/R25 ×
  持续给药 × {基线，最坏角落} × n=200 = 4,800 次。最坏角落 =
  K×1.5、alt+0.15、药效×0.8、g_up×0.8、E_T×0.8、E_N×1.5（v16 G2 原样）。
- v16 单基因型对照不重跑：直接读 versions/v16/results.json（R4/R25 档），
  与本分支逐格比较；双突变臂与 v16 单突变臂抽样不配对，<5pp 的差异
  只报数字、不解读。

终点：90 天与 180 天两套；可耐受闭环 / 闭环 / 逃逸 / 毒性；180 天保留率。

诚实性声明：
- 双突变组合规则与基因型数值映射全部是假设，无实测数据；本分支的
  结论是“在几何平均/中点组合假设下”，不是测量。
- 不挑参数角落：主结论用全画像抽样；alt 三档并列报告，不只报最好的一档。
- 模型未计递送载体自身毒性、肿瘤核心灌注受限（v15 的两道关）、免疫、
  血糖波动、真实药代变异；N 房室粗糙，画像内相对比较比绝对值更可信。

作者：分支研究员 b03；日期：2026-12-03
"""

import json
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_SIMROOT = os.path.abspath(os.path.join(_HERE, "..", ".."))
sys.path.insert(0, os.path.join(_SIMROOT, "versions", "v16"))
import simulate as v16  # noqa: E402  (v16 的 ODE / 画像 / 终点，逐字复用)

OUTDIR = _HERE
os.makedirs(OUTDIR, exist_ok=True)

PROFILES = ["A", "B", "C", "D", "E", "F"]
SCHED_CODES = (2, 3)
SCHED_NAMES = {2: "continuous", 3: "5on2off"}
PROF_OFF = v16.PROF_OFF

# ---------------- 双突变基因型规格 [B03-1] ----------------
# 单突变源数据（v13，逐字）：KRAS K logU(0.05,0.30) alt U(0.40,0.80)
#   uL U(0.30,0.70) g_up U(1.30,1.70) r_mult 1.40；
#   IDH K logU(0.20,0.90) alt U(0.00,0.25) uL U(0.05,0.35)
#   g_up U(0.60,0.90) r_mult 0.70；
#   TP53 K logU(0.10,0.60) alt U(0.20,0.85) uL U(0.15,0.55)
#   g_up U(0.90,1.20) r_mult 1.00。
# 组合：K 取几何平均区间（对数尺度中点）；g_up / u_L 同理；
# r_mult = 几何平均；alt 主规则 = 两区间算术中点。
DOUBLE = {
    "KRAS_IDH": dict(
        label="KRAS+IDH 双突变（罕见，假设性压力测试）",
        K_lo=float(np.sqrt(0.05 * 0.20)), K_hi=float(np.sqrt(0.30 * 0.90)),
        uL_lo=float(np.sqrt(0.30 * 0.05)), uL_hi=float(np.sqrt(0.70 * 0.35)),
        g_up_lo=float(np.sqrt(1.30 * 0.60)), g_up_hi=float(np.sqrt(1.70 * 0.90)),
        r_mult=float(np.sqrt(1.40 * 0.70)),
        alt_rules={
            "mid": (0.20, 0.525),   # (0.40+0.00)/2, (0.80+0.25)/2 ——主规则
            "kras": (0.40, 0.80),   # KRAS 主导（v13 KRAS 原样）
            "idh": (0.00, 0.25),    # IDH 主导（v13 IDH 原样）
        }),
    "TP53_KRAS": dict(
        label="TP53+KRAS 双突变（胰腺癌/结直肠癌常见）",
        K_lo=float(np.sqrt(0.05 * 0.10)), K_hi=float(np.sqrt(0.30 * 0.60)),
        uL_lo=float(np.sqrt(0.30 * 0.15)), uL_hi=float(np.sqrt(0.70 * 0.55)),
        g_up_lo=float(np.sqrt(1.30 * 0.90)), g_up_hi=float(np.sqrt(1.70 * 1.20)),
        r_mult=float(np.sqrt(1.40 * 1.00)),
        alt_rules={
            "mid": (0.30, 0.825),   # (0.40+0.20)/2, (0.80+0.85)/2 ——无冲突，唯一规则
        }),
}
DOUBLE_OFF = {"KRAS_IDH": 404, "TP53_KRAS": 505}
ALT_OFF = {"mid": 0, "kras": 1000, "idh": 2000}

# 递送档：R4 / R25 沿用 v16；R2 / R8 / R50 为本分支新增 [B03-2]
DELIVERY_B03 = {
    "R4": dict(E_T=2.0, E_N=0.5, R=4.0, mech="v09 (a) 转运体选择性上限（沿用 v16）"),
    "R25": dict(E_T=5.0, E_N=0.2, R=25.0, mech="v09 (b) 前药上限（沿用 v16）"),
    "R2": dict(E_T=2.0, E_N=1.0, R=2.0, mech="新增：只加肿瘤富集，不降正常摄取"),
    "R8": dict(E_T=2.0, E_N=0.25, R=8.0, mech="新增：与 R4 同 E_T，正常摄取再降一半"),
    "R50": dict(E_T=5.0, E_N=0.10, R=50.0, mech="新增：前药上限之外再探一档"),
}


def build_double(profile_key, combo_key, n, alt_rule="mid", seed=20261216):
    """双突变抽样：三档 alt 规则共用同一批其余参数（alt 用独立 RNG 单抽）。"""
    spec = DOUBLE[combo_key]
    r = np.random.default_rng(seed + DOUBLE_OFF[combo_key] + PROF_OFF[profile_key])
    K = np.exp(r.uniform(np.log(spec["K_lo"]), np.log(spec["K_hi"]), n))
    nn = r.uniform(2.0, 8.0, n)
    uL = r.uniform(spec["uL_lo"], spec["uL_hi"], n)
    uN = r.uniform(0.05, 0.60, n)
    cL = r.uniform(0.5, 1.5, n)
    mu = np.exp(r.uniform(np.log(1e-5), np.log(1e-2), n))
    g_up = r.uniform(spec["g_up_lo"], spec["g_up_hi"], n)
    ra = np.random.default_rng(seed + 9000 + ALT_OFF[alt_rule]
                               + DOUBLE_OFF[combo_key] + PROF_OFF[profile_key])
    lo, hi = spec["alt_rules"][alt_rule]
    alt = ra.uniform(lo, hi, n)
    return {"K": K, "n": nn, "u_L": uL, "u_N": uN, "alt": alt,
            "c_L": cL, "mu": mu, "g_up": g_up}


def profile_bp_double(profile_key, combo_key):
    prof = v16.PROFILES[profile_key]
    return {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
            "k_elim": v16.K_ELIM_STD * prof["k_elim_factor"],
            "S0": prof["S0"], "r_scale": prof["r_scale"],
            "r_mult": DOUBLE[combo_key]["r_mult"],
            "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"]}


def run_arm(base_P, bp, E_T, E_N, sched):
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), 0.6)
    P["eff_fao"] = np.full(len(base_P["K"]), 0.6)
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    P["E_T"] = np.full(len(base_P["K"]), E_T)
    P["E_N"] = np.full(len(base_P["K"]), E_N)
    res = v16.simulate_batch(P, bp)
    return v16.summarise(f"E_T{E_T}_E_N{E_N}_sched{sched}", res, bp)


def main():
    results = {
        "branch": "b03",
        "parent": "v16",
        "delivery": {k: {"E_T": vv["E_T"], "E_N": vv["E_N"], "R": vv["R"],
                         "mech": vv["mech"]} for k, vv in DELIVERY_B03.items()},
        "double_genotypes": {
            k: {"K_lo": vv["K_lo"], "K_hi": vv["K_hi"],
                "K_med_geo": float(np.sqrt(vv["K_lo"] * vv["K_hi"])),
                "uL_lo": vv["uL_lo"], "uL_hi": vv["uL_hi"],
                "g_up_lo": vv["g_up_lo"], "g_up_hi": vv["g_up_hi"],
                "r_mult": vv["r_mult"],
                "alt_rules": {a: list(b) for a, b in vv["alt_rules"].items()}}
            for k, vv in DOUBLE.items()},
    }
    total = 0

    # ---------- G1+G2 (a) KRAS+IDH：三档 alt 规则 × 6 画像 × R4/R25 × 2 给药 ----------
    results["kras_idh"] = {}
    for pk in PROFILES:
        results["kras_idh"][pk] = {}
        # 三档 alt 共用同一批其余参数：先抽一次 mid 规则的 base，再换 alt
        base_mid = build_double(pk, "KRAS_IDH", n=500, alt_rule="mid")
        bases = {"mid": base_mid}
        for ar in ("kras", "idh"):
            b = build_double(pk, "KRAS_IDH", n=500, alt_rule=ar)
            assert np.allclose(b["K"], base_mid["K"]) and np.allclose(b["g_up"], base_mid["g_up"])
            bases[ar] = b
        bp = profile_bp_double(pk, "KRAS_IDH")
        for ar in ("mid", "kras", "idh"):
            results["kras_idh"][pk][ar] = {}
            for dk in ("R4", "R25"):
                d = DELIVERY_B03[dk]
                results["kras_idh"][pk][ar][dk] = {}
                for sched in SCHED_CODES:
                    s = run_arm(bases[ar], bp, d["E_T"], d["E_N"], sched)
                    results["kras_idh"][pk][ar][dk][SCHED_NAMES[sched]] = s
                    total += s["n"]
                    print(f"[kras_idh {pk} alt={ar} {dk} {SCHED_NAMES[sched]}] "
                          f"tol90={s['tolerable_closure_90d']:.3f} "
                          f"tol180={s['tolerable_closure_180d']:.3f} "
                          f"closure90={s['closure_90d']:.3f} escape180={s['escape_180d']:.3f} "
                          f"toxic={s['N_toxic_frac']:.3f}", flush=True)

    # ---------- G3 (b) TP53+KRAS：6 画像 × R4/R25 × 2 给药 ----------
    results["tp53_kras"] = {}
    for pk in PROFILES:
        base_P = build_double(pk, "TP53_KRAS", n=500, alt_rule="mid")
        bp = profile_bp_double(pk, "TP53_KRAS")
        results["tp53_kras"][pk] = {}
        for dk in ("R4", "R25"):
            d = DELIVERY_B03[dk]
            results["tp53_kras"][pk][dk] = {}
            for sched in SCHED_CODES:
                s = run_arm(base_P, bp, d["E_T"], d["E_N"], sched)
                results["tp53_kras"][pk][dk][SCHED_NAMES[sched]] = s
                total += s["n"]
                print(f"[tp53_kras {pk} {dk} {SCHED_NAMES[sched]}] "
                      f"tol90={s['tolerable_closure_90d']:.3f} "
                      f"tol180={s['tolerable_closure_180d']:.3f} "
                      f"closure90={s['closure_90d']:.3f} escape180={s['escape_180d']:.3f} "
                      f"toxic={s['N_toxic_frac']:.3f}", flush=True)

    # ---------- G4 (c) IDH 新 R 档 R2/R8/R50：与 v16 IDH 臂配对 ----------
    results["idh_new_R"] = {}
    for pk in PROFILES:
        base_P = v16.build_random(pk, "IDH", n=500)  # 与 v16 主臂同一种子，配对
        bp = v16.profile_bp(pk, "IDH")
        results["idh_new_R"][pk] = {}
        for dk in ("R2", "R8", "R50"):
            d = DELIVERY_B03[dk]
            results["idh_new_R"][pk][dk] = {}
            for sched in SCHED_CODES:
                s = run_arm(base_P, bp, d["E_T"], d["E_N"], sched)
                results["idh_new_R"][pk][dk][SCHED_NAMES[sched]] = s
                total += s["n"]
                print(f"[idh_new_R {pk} {dk} {SCHED_NAMES[sched]}] "
                      f"tol90={s['tolerable_closure_90d']:.3f} "
                      f"tol180={s['tolerable_closure_180d']:.3f} "
                      f"closure90={s['closure_90d']:.3f} escape180={s['escape_180d']:.3f} "
                      f"toxic={s['N_toxic_frac']:.3f}", flush=True)

    # ---------- G6 (a) K 规则敏感性：只换 K 分布，其余与 G1 mid 配对 ----------
    results["kras_idh_ksens"] = {}
    for pk in PROFILES:
        base_mid = build_double(pk, "KRAS_IDH", n=500, alt_rule="mid")
        bp = profile_bp_double(pk, "KRAS_IDH")
        results["kras_idh_ksens"][pk] = {}
        for krule, (klo, khi) in {"kras": (0.05, 0.30), "idh": (0.20, 0.90)}.items():
            rk = np.random.default_rng(
                20261216 + 7000 + (0 if krule == "kras" else 1)
                + DOUBLE_OFF["KRAS_IDH"] + PROF_OFF[pk])
            knew = np.exp(rk.uniform(np.log(klo), np.log(khi), 500))
            Pk = dict(base_mid, K=knew)
            results["kras_idh_ksens"][pk][krule] = {}
            for dk in ("R4", "R25"):
                d = DELIVERY_B03[dk]
                results["kras_idh_ksens"][pk][krule][dk] = {}
                for sched in SCHED_CODES:
                    s = run_arm(Pk, bp, d["E_T"], d["E_N"], sched)
                    results["kras_idh_ksens"][pk][krule][dk][SCHED_NAMES[sched]] = s
                    total += s["n"]
                    print(f"[kras_idh_ksens {pk} K={krule} {dk} {SCHED_NAMES[sched]}] "
                          f"tol90={s['tolerable_closure_90d']:.3f} "
                          f"tol180={s['tolerable_closure_180d']:.3f} "
                          f"closure90={s['closure_90d']:.3f} escape180={s['escape_180d']:.3f} "
                          f"toxic={s['N_toxic_frac']:.3f}", flush=True)

    # ---------- G5 配对扰动：最坏角落（v16 G2 原样） ----------
    results["perturbation"] = {}
    for pk in ["A", "B", "C"]:
        results["perturbation"][pk] = {}
        for combo in ("KRAS_IDH", "TP53_KRAS"):
            ar = "mid"
            base_P = build_double(pk, combo, n=200, alt_rule=ar, seed=20269916)
            bp = profile_bp_double(pk, combo)
            results["perturbation"][pk][combo] = {}
            for dk in ("R4", "R25"):
                d = DELIVERY_B03[dk]
                results["perturbation"][pk][combo][dk] = {}
                arms = {
                    "baseline": (dict(base_P), dict(bp), d["E_T"], d["E_N"]),
                    "worst_corner": (
                        dict(base_P, K=base_P["K"] * 1.5,
                             alt=np.minimum(base_P["alt"] + 0.15, 0.95),
                             g_up=base_P["g_up"] * 0.8),
                        dict(bp, eff_scale=0.8),
                        d["E_T"] * 0.8, d["E_N"] * 1.5),
                }
                for aname, (Pmod, bpmod, et, en) in arms.items():
                    P = dict(Pmod)
                    P["eff_auto"] = np.full(len(Pmod["K"]), 0.6)
                    P["eff_fao"] = np.full(len(Pmod["K"]), 0.6)
                    P["sched"] = np.full(len(Pmod["K"]), 2, dtype=int)
                    P["E_T"] = np.full(len(Pmod["K"]), et)
                    P["E_N"] = np.full(len(Pmod["K"]), en)
                    res = v16.simulate_batch(P, bpmod)
                    s = v16.summarise(f"perturb_{aname}", res, bpmod)
                    results["perturbation"][pk][combo][dk][aname] = s
                    total += s["n"]
                print(f"[perturb {pk} {combo} {dk}] base tol90="
                      f"{results['perturbation'][pk][combo][dk]['baseline']['tolerable_closure_90d']:.3f} "
                      f"tol180={results['perturbation'][pk][combo][dk]['baseline']['tolerable_closure_180d']:.3f} "
                      f"worst tol90={results['perturbation'][pk][combo][dk]['worst_corner']['tolerable_closure_90d']:.3f} "
                      f"tol180={results['perturbation'][pk][combo][dk]['worst_corner']['tolerable_closure_180d']:.3f}",
                      flush=True)

    # ---------- 派生：与 v16 单基因型对照比较 ----------
    with open(os.path.join(_SIMROOT, "versions", "v16", "results.json"),
              encoding="utf-8") as f:
        v16res = json.load(f)

    def v16_tol(pk, gk, dk, sched, day):
        return v16res["main"][pk][gk][dk][sched][f"tolerable_closure_{day}d"]

    results["vs_v16_single"] = {}
    # (a) KRAS+IDH mid vs KRAS 单 / IDH 单；(b) TP53+KRAS vs KRAS 单 / TP53 单
    for pk in PROFILES:
        for sched in ("continuous", "5on2off"):
            for dk in ("R4", "R25"):
                for day in (90, 180):
                    key = f"{pk}_{dk}_{sched}_{day}d"
                    results["vs_v16_single"][key] = {
                        "kras_idh_mid": results["kras_idh"][pk]["mid"][dk][sched][f"tolerable_closure_{day}d"],
                        "kras_idh_alt_kras": results["kras_idh"][pk]["kras"][dk][sched][f"tolerable_closure_{day}d"],
                        "kras_idh_alt_idh": results["kras_idh"][pk]["idh"][dk][sched][f"tolerable_closure_{day}d"],
                        "kras_single": v16_tol(pk, "KRAS", dk, sched, day),
                        "idh_single": v16_tol(pk, "IDH", dk, sched, day),
                        "tp53_kras": results["tp53_kras"][pk][dk][sched][f"tolerable_closure_{day}d"],
                        "tp53_single": v16_tol(pk, "TP53", dk, sched, day),
                    }
    # (c) IDH 新 R 档 vs v16 的 R1/R4/R10/R25（配对，同 base_P）
    results["idh_R_ladder"] = {}
    for pk in PROFILES:
        for sched in ("continuous", "5on2off"):
            row = {}
            for dk in ("R1", "R4", "R10", "R25"):
                row[dk] = {
                    "tol90": v16_tol(pk, "IDH", dk, sched, 90),
                    "tol180": v16_tol(pk, "IDH", dk, sched, 180),
                    "closure90": v16res["main"][pk]["IDH"][dk][sched]["closure_90d"],
                    "closure180": v16res["main"][pk]["IDH"][dk][sched]["closure_180d"],
                    "escape180": v16res["main"][pk]["IDH"][dk][sched]["escape_180d"],
                    "toxic": v16res["main"][pk]["IDH"][dk][sched]["N_toxic_frac"],
                }
            for dk in ("R2", "R8", "R50"):
                s = results["idh_new_R"][pk][dk][sched]
                row[dk] = {
                    "tol90": s["tolerable_closure_90d"],
                    "tol180": s["tolerable_closure_180d"],
                    "closure90": s["closure_90d"],
                    "closure180": s["closure_180d"],
                    "escape180": s["escape_180d"],
                    "toxic": s["N_toxic_frac"],
                }
            results["idh_R_ladder"][f"{pk}_{sched}"] = row
    # (a) alt 三档的极差（同一画像-R-给药内，配对比较，n=500）
    results["alt_rule_spread"] = {}
    for pk in PROFILES:
        for dk in ("R4", "R25"):
            for sched in ("continuous", "5on2off"):
                for day in (90, 180):
                    vals = {ar: results["kras_idh"][pk][ar][dk][sched][f"tolerable_closure_{day}d"]
                            for ar in ("mid", "kras", "idh")}
                    results["alt_rule_spread"][f"{pk}_{dk}_{sched}_{day}d"] = {
                        **vals,
                        "spread_pp": float((max(vals.values()) - min(vals.values())) * 100),
                        "kras_minus_idh_pp": float((vals["kras"] - vals["idh"]) * 100),
                    }
    # (a) K 规则极差（同一画像-R-给药内，配对比较，n=500）
    results["k_rule_spread"] = {}
    for pk in PROFILES:
        for dk in ("R4", "R25"):
            for sched in ("continuous", "5on2off"):
                for day in (90, 180):
                    vals = {
                        "mid": results["kras_idh"][pk]["mid"][dk][sched][f"tolerable_closure_{day}d"],
                        "K_kras": results["kras_idh_ksens"][pk]["kras"][dk][sched][f"tolerable_closure_{day}d"],
                        "K_idh": results["kras_idh_ksens"][pk]["idh"][dk][sched][f"tolerable_closure_{day}d"],
                    }
                    results["k_rule_spread"][f"{pk}_{dk}_{sched}_{day}d"] = {
                        **vals,
                        "spread_pp": float((max(vals.values()) - min(vals.values())) * 100),
                    }
    # 各组合最佳可耐受闭环（分画像、分 R 档）
    results["best"] = {}
    for combo_key, store in (("kras_idh_mid", results["kras_idh"]),
                             ("tp53_kras", results["tp53_kras"])):
        for dk in ("R4", "R25"):
            for sched in ("continuous", "5on2off"):
                for day in (90, 180):
                    if combo_key == "kras_idh_mid":
                        vals = {pk: store[pk]["mid"][dk][sched][f"tolerable_closure_{day}d"]
                                for pk in PROFILES}
                    else:
                        vals = {pk: store[pk][dk][sched][f"tolerable_closure_{day}d"]
                                for pk in PROFILES}
                    bp = max(vals, key=vals.get)
                    results["best"][f"{combo_key}_{dk}_{sched}_{day}d"] = {
                        "profile": bp, "tolerable_closure": vals[bp],
                        "all_profiles": vals}
    for dk in ("R2", "R8", "R50"):
        for sched in ("continuous", "5on2off"):
            for day in (90, 180):
                vals = {pk: results["idh_new_R"][pk][dk][sched][f"tolerable_closure_{day}d"]
                        for pk in PROFILES}
                bp = max(vals, key=vals.get)
                results["best"][f"idh_{dk}_{sched}_{day}d"] = {
                    "profile": bp, "tolerable_closure": vals[bp],
                    "all_profiles": vals}

    results["total_simulations_b03"] = int(total)
    results["model_changes"] = [
        "B03-1 double genotypes: K/u_L/g_up geometric-mean ranges, "
        "r_mult geometric mean (KRAS+IDH 0.99, TP53+KRAS 1.18), "
        "alt mid = arithmetic mean of ranges; alt=kras / alt=idh "
        "sensitivity rules for KRAS+IDH only, paired (same other draws)",
        "B03-2 IDH new R rungs R2 (E_T=2,E_N=1.0), R8 (E_T=2,E_N=0.25), "
        "R50 (E_T=5,E_N=0.10), paired with v16 IDH arms (same base_P)",
        "G1+G2 KRAS+IDH 3 alt rules x 6 profiles x R4/R25 x 2 schedules n=500 (36,000)",
        "G6 KRAS+IDH 2 K rules x 6 profiles x R4/R25 x 2 schedules n=500 (24,000), "
        "paired with G1 (same other draws, K replaced)",
        "G3 TP53+KRAS 6 x R4/R25 x 2 x n=500 (12,000)",
        "G4 IDH new R 6 x 3 x 2 x n=500 (18,000)",
        "G5 paired worst corner A/B/C x 2 combos x R4/R25 x continuous "
        "x {base, worst} n=200 (4,800); worst corner also degrades delivery",
    ]
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL b03 =", total)
    return results


if __name__ == "__main__":
    main()
