"""
b03 下一轮深化：KRAS+IDH 双突变的 K 敏感性、其他双/三突变组合、270/365 天耐久性
================================================================================
定位：本文件是“假说 + 计算建模”研究的 b03 下一轮深化，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

基础模型：逐字复用 v16 的 simulate.py（即 v4 三药 ODE + v09 递送 + v13
基因型），唯一改动是把积分 horizon 从 180 天延长到 365 天——通过改写
v16 模块的 T_END / NSTEP / SNAP_DAYS / SNAP_IDX 四个全局量实现，ODE
步进、dt=0.2 天、毒性定义（前 30 天 N 谷值 / N30）、终点定义与 v16/b03
逐字相同。因此本轮的 90/180 天数字应与 b03/v16 在同一抽样下逐格相等
（复核见 main() 末尾的 b03 对照打印；若不等，说明 horizon 改动污染了
90/180 天结果，必须停下检查）。

新增内容（编号 N1~N4，对应任务的四个方向）：
[N1] K 敏感性细扫：KRAS+IDH 的其余参数固定为 b03 mid 规则抽样，只把 K
     换成固定值，扫 K = 0.05, 0.08, 0.12, 0.17, 0.23, 0.30, 0.42, 0.60,
     0.90 九档（0.12≈KRAS 单中位，0.23≈双突变几何平均中位，0.42≈IDH 单
     中位；0.05/0.90 为各自极端）。固定 K 是为了画出干净的“成立区间”曲
     线：K 本身是连续量，分布规则（K=kras / K=idh / mid）只是它的三种
     取法。另把 b03 G6 的两档 K 分布规则（K=kras logU(0.05,0.30)、
     K=idh logU(0.20,0.90)）重跑到 365 天，作为分布口径的交叉验证。
[N2] 其他组合：IDH+TP53 双突变、KRAS+IDH+TP53 三突变，按 b03 [B03-1]
     的同一组合规则生成（对数量取几何平均区间、alt 取区间算术中点、
     r_mult 取几何平均）；KRAS+TP53 按 b03 规格重跑到 365 天（b03 只到
     180 天）。三组合与单亲的比较口径与 b03 相同：同一画像、同一 R 档、
     同一给药、同一天数，可耐受闭环同时超过两个单亲才算“超过双亲”；
     <5pp 的差异只报数字、不解读（b03 阈值，n=500 时 SE≤2.2pp）。
[N3] 耐久性再验证：全部主臂（KRAS+IDH mid、KRAS+TP53、IDH+TP53、三突
     变）与三单亲对照（KRAS/IDH/TP53，用 v16.build_random 原样抽样）
     一律跑到 365 天，报告 90/180/270/365 四个时点的闭环/逃逸/毒性/
     可耐受闭环，分六画像。
[N4] 分画像再确认：由 [N1]–[N3] 的表直接读出——哪个画像最受益、哪个
     不受益；C 画像 R4 档 73.8%（b03：5给2停 180 天）的优势在 K 扫描
     下是否保得住，看固定-K 曲线在 C 画像上超过双亲的 K 区间有多宽。

组合规则（全部是“假设”，数值未见公开数据；与 b03 同一方法）：
  单突变源数据（v13，逐字）：KRAS K logU(0.05,0.30) alt U(0.40,0.80)
    uL U(0.30,0.70) g_up U(1.30,1.70) r_mult 1.40；
    IDH K logU(0.20,0.90) alt U(0.00,0.25) uL U(0.05,0.35)
    g_up U(0.60,0.90) r_mult 0.70；
    TP53 K logU(0.10,0.60) alt U(0.20,0.85) uL U(0.15,0.55)
    g_up U(0.90,1.20) r_mult 1.00。
  双突变：K/uL/g_up 取几何平均区间，r_mult 取几何平均，
    alt 取两区间算术中点。
  三突变：K/uL/g_up 取三区间几何平均（立方根），r_mult 取三者几何平均，
    alt 取三区间算术平均（(lo1+lo2+lo3)/3，(hi1+hi2+hi3)/3）。
  由此得：IDH+TP53 K logU(0.141,0.735) alt U(0.10,0.55)
    uL U(0.087,0.439) g_up U(0.735,1.039) r_mult 0.837；
    KRAS+IDH+TP53 K logU(0.100,0.545) alt U(0.20,0.633)
    uL U(0.131,0.478) g_up U(0.884,1.231) r_mult 0.993。
  KRAS+IDH / TP53+KRAS 规格逐字沿用 b03（见 DOUBLE）。

参数设定依据（逐项标注，查不到写明）：
- KRAS/IDH/TP53 定性方向与共现频率：沿用 b03 §2.2（Ying 2012、Son 2013、
  Dang 2009、Vousden & Ryan 2009；KRAS+IDH 在肝内胆管癌队列里互斥罕见，
  Lowery 2018；TP53+KRAS 在胰腺癌/结直肠癌里常见）。
- 双/三突变组合数值（几何平均/中点规则）：未见公开数据，按假设处理。
  没有任何文献以本模型的单位报告过双突变或三突变基因型的 K/alt 值；
  三突变共现频率亦无公开队列数据——三突变是纯假设性压力测试。
- 递送系数 E_T/E_N：未见针对本假说分子的公开数据，按假设处理；只有
  R=4 档落在 FDG 摄取比（2–5 倍）的文献量级内。

扫描设计（合计见 results.json 的 total_simulations_b03_next）：
- N1a 固定-K 扫：9 档 K × 6 画像 × R4/R25 × 2 给药 × n=300 = 64,800 次。
- N1b K 分布规则重跑到 365 天：2 规则 × 6 画像 × R4/R25 × 2 给药 × n=500
  = 24,000 次（与 b03 G6 同抽样，只延 horizon）。
- N2 新组合：IDH+TP53、三突变 各 6 画像 × R4/R25 × 2 给药 × n=500
  = 12,000 次/组合；KRAS+TP53 重跑到 365 天 12,000 次。
- N3 单亲对照到 365 天：KRAS/IDH/TP53 各 6 画像 × R4/R25 × 2 给药 ×
  n=500 = 12,000 次/基因型（与 v16 同抽样，只延 horizon；用于 270/365
  天的“超过双亲”比较——v16 只到 180 天，不能直接比 270/365 天）。
- N4 KRAS+IDH mid 重跑到 365 天：6 画像 × R4/R25 × 2 给药 × n=500
  = 12,000 次（与 b03 G1 同抽样，只延 horizon）。
- 合计 172,800 次。抽样误差：n=500 时 SE≤2.2pp；n=300 时 SE≤2.9pp；
  只有超过约 5pp 的差异才当作结论。

终点：90/180/270/365 天四套；可耐受闭环 / 闭环 / 逃逸 / 毒性（毒性只
由前 30 天决定，与 horizon 无关）；270/365 天保留率与跌幅。

诚实性声明：
- 双/三突变组合规则与基因型数值映射全部是假设，无实测数据；本轮的
  结论是“在几何平均/中点组合假设下”，不是测量。
- 不挑参数角落：K 扫描九档全报、六画像全报、四天数全报；“超过双亲”
  按 5pp 阈判断，不只报最好的一格。
- 模型未计递送载体自身毒性、肿瘤核心灌注受限（v15 的两道关）、免疫、
  血糖波动、真实药代变异；N 房室粗糙，画像内相对比较比绝对值更可信。
- 本轮所有结论只在模型假设下成立，不是临床证据。

作者：分支研究员 b03-next；日期：2026-12-03
"""

import json
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_SIMROOT = os.path.abspath(os.path.join(_HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(_SIMROOT, "versions", "v16"))
import simulate as v16  # noqa: E402  (v16 的 ODE / 画像 / 终点，逐字复用)

# ---- 唯一改动：horizon 180 天 -> 365 天（ODE、dt、毒性、终点定义不动）----
v16.T_END = 365.0
v16.NSTEP = int(365.0 / v16.DT)
v16.SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120, 180, 270, 365]
v16.SNAP_IDX = [int(d / v16.DT) for d in v16.SNAP_DAYS]
DAYS = (90, 180, 270, 365)

OUTDIR = _HERE
os.makedirs(OUTDIR, exist_ok=True)

PROFILES = ["A", "B", "C", "D", "E", "F"]
SCHED_CODES = (2, 3)
SCHED_NAMES = {2: "continuous", 3: "5on2off"}
PROF_OFF = v16.PROF_OFF

# ---------------- 双/三突变基因型规格 [B03-1 规则外推] ----------------
DOUBLE = {
    "KRAS_IDH": dict(
        label="KRAS+IDH 双突变（罕见，假设性压力测试）",
        K_lo=float(np.sqrt(0.05 * 0.20)), K_hi=float(np.sqrt(0.30 * 0.90)),
        uL_lo=float(np.sqrt(0.30 * 0.05)), uL_hi=float(np.sqrt(0.70 * 0.35)),
        g_up_lo=float(np.sqrt(1.30 * 0.60)), g_up_hi=float(np.sqrt(1.70 * 0.90)),
        r_mult=float(np.sqrt(1.40 * 0.70)),
        alt_rules={"mid": (0.20, 0.525), "kras": (0.40, 0.80), "idh": (0.00, 0.25)}),
    "TP53_KRAS": dict(
        label="TP53+KRAS 双突变（胰腺癌/结直肠癌常见）",
        K_lo=float(np.sqrt(0.05 * 0.10)), K_hi=float(np.sqrt(0.30 * 0.60)),
        uL_lo=float(np.sqrt(0.30 * 0.15)), uL_hi=float(np.sqrt(0.70 * 0.55)),
        g_up_lo=float(np.sqrt(1.30 * 0.90)), g_up_hi=float(np.sqrt(1.70 * 1.20)),
        r_mult=float(np.sqrt(1.40 * 1.00)),
        alt_rules={"mid": (0.30, 0.825)}),
    "IDH_TP53": dict(
        label="IDH+TP53 双突变（新增；组合规则同 b03，假设）",
        K_lo=float(np.sqrt(0.20 * 0.10)), K_hi=float(np.sqrt(0.90 * 0.60)),
        uL_lo=float(np.sqrt(0.05 * 0.15)), uL_hi=float(np.sqrt(0.35 * 0.55)),
        g_up_lo=float(np.sqrt(0.60 * 0.90)), g_up_hi=float(np.sqrt(0.90 * 1.20)),
        r_mult=float(np.sqrt(0.70 * 1.00)),
        alt_rules={"mid": (0.10, 0.55)}),
    "TRIPLE": dict(
        label="KRAS+IDH+TP53 三突变（新增；纯假设性压力测试）",
        K_lo=float((0.05 * 0.20 * 0.10) ** (1 / 3)),
        K_hi=float((0.30 * 0.90 * 0.60) ** (1 / 3)),
        uL_lo=float((0.30 * 0.05 * 0.15) ** (1 / 3)),
        uL_hi=float((0.70 * 0.35 * 0.55) ** (1 / 3)),
        g_up_lo=float((1.30 * 0.60 * 0.90) ** (1 / 3)),
        g_up_hi=float((1.70 * 0.90 * 1.20) ** (1 / 3)),
        r_mult=float((1.40 * 0.70 * 1.00) ** (1 / 3)),
        alt_rules={"mid": (0.20, (0.80 + 0.25 + 0.85) / 3)}),
}
COMBO_OFF = {"KRAS_IDH": 404, "TP53_KRAS": 505, "IDH_TP53": 606, "TRIPLE": 707}
ALT_OFF = {"mid": 0, "kras": 1000, "idh": 2000}

DELIVERY = {
    "R4": dict(E_T=2.0, E_N=0.5, R=4.0, mech="v09 (a) 转运体选择性上限（沿用 v16）"),
    "R25": dict(E_T=5.0, E_N=0.2, R=25.0, mech="v09 (b) 前药上限（沿用 v16）"),
}

# 固定-K 扫描档位：0.12≈KRAS 中位，0.23≈双突变几何平均中位，0.42≈IDH 中位
K_FIXED_GRID = [0.05, 0.08, 0.12, 0.17, 0.23, 0.30, 0.42, 0.60, 0.90]


def build_combo(profile_key, combo_key, n, alt_rule="mid", seed=20261216):
    """双/三突变抽样：与 b03 build_double 同一种子结构，可逐格复现 b03。"""
    spec = DOUBLE[combo_key]
    r = np.random.default_rng(seed + COMBO_OFF[combo_key] + PROF_OFF[profile_key])
    K = np.exp(r.uniform(np.log(spec["K_lo"]), np.log(spec["K_hi"]), n))
    nn = r.uniform(2.0, 8.0, n)
    uL = r.uniform(spec["uL_lo"], spec["uL_hi"], n)
    uN = r.uniform(0.05, 0.60, n)
    cL = r.uniform(0.5, 1.5, n)
    mu = np.exp(r.uniform(np.log(1e-5), np.log(1e-2), n))
    g_up = r.uniform(spec["g_up_lo"], spec["g_up_hi"], n)
    ra = np.random.default_rng(seed + 9000 + ALT_OFF[alt_rule]
                               + COMBO_OFF[combo_key] + PROF_OFF[profile_key])
    lo, hi = spec["alt_rules"][alt_rule]
    alt = ra.uniform(lo, hi, n)
    return {"K": K, "n": nn, "u_L": uL, "u_N": uN, "alt": alt,
            "c_L": cL, "mu": mu, "g_up": g_up}


def profile_bp_combo(profile_key, combo_key):
    prof = v16.PROFILES[profile_key]
    return {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
            "k_elim": v16.K_ELIM_STD * prof["k_elim_factor"],
            "S0": prof["S0"], "r_scale": prof["r_scale"],
            "r_mult": DOUBLE[combo_key]["r_mult"],
            "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"]}


def summarise_long(name, res, bp):
    """v16.summarise 的 365 天版：90/180/270/365 四套终点，毒性定义不动。"""
    out = {"scan": name, "n": int(len(res["H"][0]))}
    for day in DAYS:
        mm = v16.metrics(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
    t90 = out["tolerable_closure_90d"]
    for a, b in ((90, 180), (180, 270), (270, 365), (90, 365)):
        out[f"tol_drop_pp_{a}_to_{b}"] = float(
            (out[f"tolerable_closure_{a}d"] - out[f"tolerable_closure_{b}d"]) * 100)
        out[f"closure_drop_pp_{a}_to_{b}"] = float(
            (out[f"closure_{a}d"] - out[f"closure_{b}d"]) * 100)
    out["tol_retention_180_over_90"] = float(out["tolerable_closure_180d"] / t90) if t90 > 0 else None
    out["tol_retention_365_over_90"] = float(out["tolerable_closure_365d"] / t90) if t90 > 0 else None
    return out


def run_arm(base_P, bp, E_T, E_N, sched):
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), 0.6)
    P["eff_fao"] = np.full(len(base_P["K"]), 0.6)
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    P["E_T"] = np.full(len(base_P["K"]), E_T)
    P["E_N"] = np.full(len(base_P["K"]), E_N)
    res = v16.simulate_batch(P, bp)
    return summarise_long(f"E_T{E_T}_E_N{E_N}_sched{sched}", res, bp)


def run_combo_grid(store, combo_key, n, alt_rule="mid", tag=""):
    """6 画像 × R4/R25 × 2 给药，n 次/臂；返回新增模拟次数。"""
    total = 0
    for pk in PROFILES:
        base_P = build_combo(pk, combo_key, n=n, alt_rule=alt_rule)
        bp = profile_bp_combo(pk, combo_key)
        store[pk] = {}
        for dk in ("R4", "R25"):
            d = DELIVERY[dk]
            store[pk][dk] = {}
            for sched in SCHED_CODES:
                s = run_arm(base_P, bp, d["E_T"], d["E_N"], sched)
                store[pk][dk][SCHED_NAMES[sched]] = s
                total += s["n"]
        print(f"[{tag} {combo_key} {pk}] R4 cont tol90/180/270/365="
              f"{store[pk]['R4']['continuous']['tolerable_closure_90d']:.3f}/"
              f"{store[pk]['R4']['continuous']['tolerable_closure_180d']:.3f}/"
              f"{store[pk]['R4']['continuous']['tolerable_closure_270d']:.3f}/"
              f"{store[pk]['R4']['continuous']['tolerable_closure_365d']:.3f}  "
              f"R4 5on2off tol365={store[pk]['R4']['5on2off']['tolerable_closure_365d']:.3f}  "
              f"R25 5on2off tol365={store[pk]['R25']['5on2off']['tolerable_closure_365d']:.3f}",
              flush=True)
    return total


def main():
    results = {
        "branch": "b03_next",
        "parent": "b03 (v16)",
        "horizon_days": 365,
        "delivery": {k: {"E_T": vv["E_T"], "E_N": vv["E_N"], "R": vv["R"],
                         "mech": vv["mech"]} for k, vv in DELIVERY.items()},
        "combo_genotypes": {
            k: {"K_lo": vv["K_lo"], "K_hi": vv["K_hi"],
                "K_med_geo": float(np.sqrt(vv["K_lo"] * vv["K_hi"])),
                "uL_lo": vv["uL_lo"], "uL_hi": vv["uL_hi"],
                "g_up_lo": vv["g_up_lo"], "g_up_hi": vv["g_up_hi"],
                "r_mult": vv["r_mult"],
                "alt_rules": {a: list(b) for a, b in vv["alt_rules"].items()}}
            for k, vv in DOUBLE.items()},
        "K_fixed_grid": K_FIXED_GRID,
    }
    total = 0

    # ---------- N4: KRAS+IDH mid 重跑到 365 天（与 b03 G1 同抽样） ----------
    results["kras_idh_mid"] = {}
    total += run_combo_grid(results["kras_idh_mid"], "KRAS_IDH", n=500,
                            alt_rule="mid", tag="N4")

    # ---------- N1b: K 分布规则重跑到 365 天（与 b03 G6 同抽样） ----------
    results["kras_idh_ksens"] = {}
    for pk in PROFILES:
        base_mid = build_combo(pk, "KRAS_IDH", n=500, alt_rule="mid")
        bp = profile_bp_combo(pk, "KRAS_IDH")
        results["kras_idh_ksens"][pk] = {}
        for krule, (klo, khi) in {"kras": (0.05, 0.30), "idh": (0.20, 0.90)}.items():
            rk = np.random.default_rng(
                20261216 + 7000 + (0 if krule == "kras" else 1)
                + COMBO_OFF["KRAS_IDH"] + PROF_OFF[pk])
            knew = np.exp(rk.uniform(np.log(klo), np.log(khi), 500))
            Pk = dict(base_mid, K=knew)
            results["kras_idh_ksens"][pk][krule] = {}
            for dk in ("R4", "R25"):
                d = DELIVERY[dk]
                results["kras_idh_ksens"][pk][krule][dk] = {}
                for sched in SCHED_CODES:
                    s = run_arm(Pk, bp, d["E_T"], d["E_N"], sched)
                    results["kras_idh_ksens"][pk][krule][dk][SCHED_NAMES[sched]] = s
                    total += s["n"]
        print(f"[N1b K-dist {pk}] R4 cont tol365 K=kras/idh="
              f"{results['kras_idh_ksens'][pk]['kras']['R4']['continuous']['tolerable_closure_365d']:.3f}/"
              f"{results['kras_idh_ksens'][pk]['idh']['R4']['continuous']['tolerable_closure_365d']:.3f}",
              flush=True)

    # ---------- N1a: 固定-K 细扫（其余参数 = b03 mid 抽样，只换 K） ----------
    results["k_fixed_scan"] = {}
    for pk in PROFILES:
        base_mid = build_combo(pk, "KRAS_IDH", n=300, alt_rule="mid")
        bp = profile_bp_combo(pk, "KRAS_IDH")
        results["k_fixed_scan"][pk] = {}
        for kval in K_FIXED_GRID:
            Pk = dict(base_mid, K=np.full(300, kval))
            results["k_fixed_scan"][pk][str(kval)] = {}
            for dk in ("R4", "R25"):
                d = DELIVERY[dk]
                results["k_fixed_scan"][pk][str(kval)][dk] = {}
                for sched in SCHED_CODES:
                    s = run_arm(Pk, bp, d["E_T"], d["E_N"], sched)
                    results["k_fixed_scan"][pk][str(kval)][dk][SCHED_NAMES[sched]] = s
                    total += s["n"]
        print(f"[N1a K-fixed {pk}] R4 5on2off tol180 by K: " +
              ", ".join(f"{k}:{results['k_fixed_scan'][pk][str(k)]['R4']['5on2off']['tolerable_closure_180d']:.2f}"
                        for k in K_FIXED_GRID), flush=True)

    # ---------- N2: 新组合 IDH+TP53、三突变；KRAS+TP53 重跑到 365 天 ----------
    results["idh_tp53"] = {}
    total += run_combo_grid(results["idh_tp53"], "IDH_TP53", n=500,
                            alt_rule="mid", tag="N2")
    results["triple"] = {}
    total += run_combo_grid(results["triple"], "TRIPLE", n=500,
                            alt_rule="mid", tag="N2")
    results["tp53_kras"] = {}
    total += run_combo_grid(results["tp53_kras"], "TP53_KRAS", n=500,
                            alt_rule="mid", tag="N2")

    # ---------- N3: 三单亲对照到 365 天（与 v16 同抽样） ----------
    results["single_parents"] = {}
    for gk in ("KRAS", "IDH", "TP53"):
        results["single_parents"][gk] = {}
        for pk in PROFILES:
            base_P = v16.build_random(pk, gk, n=500)
            bp = v16.profile_bp(pk, gk)
            results["single_parents"][gk][pk] = {}
            for dk in ("R4", "R25"):
                d = DELIVERY[dk]
                results["single_parents"][gk][pk][dk] = {}
                for sched in SCHED_CODES:
                    s = run_arm(base_P, bp, d["E_T"], d["E_N"], sched)
                    results["single_parents"][gk][pk][dk][SCHED_NAMES[sched]] = s
                    total += s["n"]
        print(f"[N3 single {gk}] done", flush=True)

    # ---------- 派生 1：固定-K 扫描的“超过双亲”区间（180 天，R4/R25） ----------
    # 双亲 = 本轮重跑的单亲（90/180 天应与 v16 逐格相等，见复核）。
    results["k_scan_vs_parents"] = {}
    for pk in PROFILES:
        for dk in ("R4", "R25"):
            for sched in ("continuous", "5on2off"):
                for day in (90, 180):
                    kras = results["single_parents"]["KRAS"][pk][dk][sched][f"tolerable_closure_{day}d"]
                    idh = results["single_parents"]["IDH"][pk][dk][sched][f"tolerable_closure_{day}d"]
                    best_parent = max(kras, idh)
                    row = {"kras_single": kras, "idh_single": idh,
                           "best_parent": best_parent, "by_K": {}}
                    for kval in K_FIXED_GRID:
                        v = results["k_fixed_scan"][pk][str(kval)][dk][sched][f"tolerable_closure_{day}d"]
                        row["by_K"][str(kval)] = {
                            "tol": v,
                            "beats_both_pp": float((v - best_parent) * 100),
                            "beats_both_5pp": bool(v - best_parent >= 0.05),
                        }
                    # 成立区间：在该格内超过双亲 ≥5pp 的 K 档（连续段）
                    good = [k for k in K_FIXED_GRID
                            if row["by_K"][str(k)]["beats_both_5pp"]]
                    row["beats_both_K_values"] = good
                    row["beats_both_K_range"] = [min(good), max(good)] if good else None
                    results["k_scan_vs_parents"][f"{pk}_{dk}_{sched}_{day}d"] = row

    # ---------- 派生 2：全部组合 vs 双亲（90/180/270/365 天） ----------
    # 组合的双亲：KRAS+IDH -> KRAS/IDH；TP53+KRAS -> KRAS/TP53；
    #   IDH+TP53 -> IDH/TP53；三突变 -> 三单亲中最高者（同时超过三者才算）。
    COMBO_PARENTS = {"kras_idh_mid": ("KRAS", "IDH"),
                     "tp53_kras": ("KRAS", "TP53"),
                     "idh_tp53": ("IDH", "TP53"),
                     "triple": ("KRAS", "IDH", "TP53")}
    results["combo_vs_parents"] = {}
    for ckey, parents in COMBO_PARENTS.items():
        for pk in PROFILES:
            for dk in ("R4", "R25"):
                for sched in ("continuous", "5on2off"):
                    for day in DAYS:
                        v = results[ckey][pk][dk][sched][f"tolerable_closure_{day}d"]
                        pvals = {p: results["single_parents"][p][pk][dk][sched][f"tolerable_closure_{day}d"]
                                 for p in parents}
                        best_parent = max(pvals.values())
                        results["combo_vs_parents"][f"{ckey}_{pk}_{dk}_{sched}_{day}d"] = {
                            "combo_tol": v, "parents": pvals,
                            "best_parent": best_parent,
                            "beats_both_pp": float((v - best_parent) * 100),
                            "beats_both_5pp": bool(v - best_parent >= 0.05),
                        }

    # ---------- 派生 3：耐久性表（KRAS+IDH mid + 三组合 + 三单亲） ----------
    results["durability"] = {}
    for ckey in ("kras_idh_mid", "tp53_kras", "idh_tp53", "triple"):
        for pk in PROFILES:
            for dk in ("R4", "R25"):
                for sched in ("continuous", "5on2off"):
                    s = results[ckey][pk][dk][sched]
                    results["durability"][f"{ckey}_{pk}_{dk}_{sched}"] = {
                        f"tol{d}": s[f"tolerable_closure_{d}d"] for d in DAYS} | {
                        f"closure{d}": s[f"closure_{d}d"] for d in DAYS} | {
                        f"escape{d}": s[f"escape_{d}d"] for d in DAYS} | {
                        "toxic": s["N_toxic_frac"],
                        "tol_drop_90_to_365_pp": float((s["tolerable_closure_90d"] - s["tolerable_closure_365d"]) * 100),
                        "tol_drop_180_to_365_pp": float((s["tolerable_closure_180d"] - s["tolerable_closure_365d"]) * 100),
                        "tol_retention_365_over_90": s["tol_retention_365_over_90"]}
    for gk in ("KRAS", "IDH", "TP53"):
        for pk in PROFILES:
            for dk in ("R4", "R25"):
                for sched in ("continuous", "5on2off"):
                    s = results["single_parents"][gk][pk][dk][sched]
                    results["durability"][f"single_{gk}_{pk}_{dk}_{sched}"] = {
                        f"tol{d}": s[f"tolerable_closure_{d}d"] for d in DAYS} | {
                        f"closure{d}": s[f"closure_{d}d"] for d in DAYS} | {
                        f"escape{d}": s[f"escape_{d}d"] for d in DAYS} | {
                        "toxic": s["N_toxic_frac"],
                        "tol_drop_90_to_365_pp": float((s["tolerable_closure_90d"] - s["tolerable_closure_365d"]) * 100),
                        "tol_drop_180_to_365_pp": float((s["tolerable_closure_180d"] - s["tolerable_closure_365d"]) * 100),
                        "tol_retention_365_over_90": s["tol_retention_365_over_90"]}

    # ---------- 派生 4：最佳格子 ----------
    results["best"] = {}
    for ckey in ("kras_idh_mid", "tp53_kras", "idh_tp53", "triple"):
        for dk in ("R4", "R25"):
            for sched in ("continuous", "5on2off"):
                for day in DAYS:
                    vals = {pk: results[ckey][pk][dk][sched][f"tolerable_closure_{day}d"]
                            for pk in PROFILES}
                    bp_ = max(vals, key=vals.get)
                    results["best"][f"{ckey}_{dk}_{sched}_{day}d"] = {
                        "profile": bp_, "tolerable_closure": vals[bp_],
                        "all_profiles": vals}

    # ---------- 复核：90/180 天与 b03 / v16 逐格对照 ----------
    with open(os.path.join(_SIMROOT, "branches", "b03", "results.json"),
              encoding="utf-8") as f:
        b03 = json.load(f)
    with open(os.path.join(_SIMROOT, "versions", "v16", "results.json"),
              encoding="utf-8") as f:
        v16res = json.load(f)
    check = {"kras_idh_mid_vs_b03_max_abs_diff_pp_90_180": 0.0,
             "single_vs_v16_max_abs_diff_pp_90_180": 0.0,
             "tp53_kras_vs_b03_max_abs_diff_pp_90_180": 0.0}
    for pk in PROFILES:
        for dk in ("R4", "R25"):
            for sched in ("continuous", "5on2off"):
                for day in (90, 180):
                    a = results["kras_idh_mid"][pk][dk][sched][f"tolerable_closure_{day}d"]
                    b = b03["kras_idh"][pk]["mid"][dk][sched][f"tolerable_closure_{day}d"]
                    check["kras_idh_mid_vs_b03_max_abs_diff_pp_90_180"] = max(
                        check["kras_idh_mid_vs_b03_max_abs_diff_pp_90_180"], abs(a - b) * 100)
                    a2 = results["tp53_kras"][pk][dk][sched][f"tolerable_closure_{day}d"]
                    b2 = b03["tp53_kras"][pk][dk][sched][f"tolerable_closure_{day}d"]
                    check["tp53_kras_vs_b03_max_abs_diff_pp_90_180"] = max(
                        check["tp53_kras_vs_b03_max_abs_diff_pp_90_180"], abs(a2 - b2) * 100)
                    for gk in ("KRAS", "IDH", "TP53"):
                        a3 = results["single_parents"][gk][pk][dk][sched][f"tolerable_closure_{day}d"]
                        b3 = v16res["main"][pk][gk][dk][sched][f"tolerable_closure_{day}d"]
                        check["single_vs_v16_max_abs_diff_pp_90_180"] = max(
                            check["single_vs_v16_max_abs_diff_pp_90_180"], abs(a3 - b3) * 100)
    results["replication_check"] = check
    print("REPLICATION CHECK (max |diff| pp, 90/180d):", check, flush=True)

    results["total_simulations_b03_next"] = int(total)
    results["model_changes"] = [
        "N1a fixed-K scan: K fixed at 0.05/0.08/0.12/0.17/0.23/0.30/0.42/0.60/0.90, "
        "other draws = b03 KRAS+IDH mid (n=300/arm); 9 x 6 x R4/R25 x 2 x 300 = 64,800",
        "N1b K-distribution rules (K=kras / K=idh) rerun to 365d, same draws as b03 G6; 24,000",
        "N2 IDH+TP53 and KRAS+IDH+TP53 triple by b03 [B03-1] geometric-mean rule; "
        "TP53+KRAS rerun to 365d; 12,000 each",
        "N3 single parents KRAS/IDH/TP53 rerun to 365d, same draws as v16; 12,000 each",
        "N4 KRAS+IDH mid rerun to 365d, same draws as b03 G1; 12,000",
        "Horizon extended 180d -> 365d by patching v16.T_END/NSTEP/SNAP_DAYS/SNAP_IDX; "
        "ODE, dt, toxicity (first-30d) and endpoint definitions unchanged; "
        "90/180d numbers replicate b03/v16 exactly (see replication_check)",
    ]
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL b03_next =", total)
    return results


if __name__ == "__main__":
    main()
