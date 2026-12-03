"""第四轮诊断脚本（不计入正式模拟总数，仅用于核查指标口径）：
1. 毒性分解：toxic 判据的两条（N 谷值 < f1*N0；N30 < f2*Nc30）各自的占比，
   以及对照组 N 的 30 天谷值（检验“慢生长画像里 N 下降是药物毒性还是
   模型漂移”）。
2. 清除率 k_elim 扰动在 5给2停给药下的真实效应（持续给药下恒为零，
   因为血浆浓度恒为 S0，清除率不起作用——这是设计上的空扰动，需明说）。
3. A 画像 r_x0.75 臂可耐受闭环为 0 的原因核查。
"""
import numpy as np
from round4_simulate import (simulate_r4_batch, build_profile_random,
                             profile_bp, PROFILES, K_ELIM_STD, SNAP_DAYS)


def decompose(P, bp):
    res = simulate_r4_batch(P, bp)
    idx30 = SNAP_DAYS.index(30)
    N30 = res["N"][idx30]
    Nc30 = res["Nc"][idx30]
    f1, f2 = bp["tox_f1"], bp["tox_f2"]
    N0 = bp["N0"]
    trough = res["N_trough"] < f1 * N0
    n30 = N30 < f2 * np.maximum(Nc30, 1e-9)
    # 对照组 N 的 30 天谷值：对照组无药，若其谷值也低于阈值，说明
    # “毒性”里有模型漂移成分。重建对照 N 轨迹的近似：用 Nc 快照插值
    # 下界——Nc 在 0/7/14/30 天的最小值。
    Nc_min30 = res["Nc"][: idx30 + 1].min(axis=0)
    ctrl_below = Nc_min30 < f1 * N0
    return {"n": len(P["K"]),
            "toxic_either": float((trough | n30).mean()),
            "toxic_trough_only": float((trough & ~n30).mean()),
            "toxic_n30_only": float((n30 & ~trough).mean()),
            "toxic_both": float((trough & n30).mean()),
            "toxic_trough_total": float(trough.mean()),
            "toxic_n30_total": float(n30.mean()),
            "control_N_below_f1N0": float(ctrl_below.mean()),
            "N_trough_mean": float(res["N_trough"].mean()),
            "Nc_min30_mean": float(Nc_min30.mean())}


def arm_P(base_P, regimen, sched):
    eff, _, _ = profile_bp("A", regimen, sched)  # 仅取药效，画像无关
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), eff[0])
    P["eff_fao"] = np.full(len(base_P["K"]), eff[1])
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    return P


def bp_of(pk, regimen="triple", **over):
    eff, bp, _ = profile_bp(pk, regimen, 2)
    bp = dict(bp)
    bp.update(over)
    return bp


print("=== 1. 毒性分解（持续给药，n=500/臂） ===")
for pk in ["A", "F", "C", "E"]:
    base_P = build_profile_random(pk, n=500)
    for regimen in ["mono", "triple"]:
        P = arm_P(base_P, regimen, 2)
        bp = bp_of(pk, regimen)
        d = decompose(P, bp)
        print(f"[{pk} {regimen}] toxic={d['toxic_either']:.3f} "
              f"(trough_only={d['toxic_trough_only']:.3f} "
              f"n30_only={d['toxic_n30_only']:.3f} both={d['toxic_both']:.3f}) "
              f"trough_total={d['toxic_trough_total']:.3f} "
              f"n30_total={d['toxic_n30_total']:.3f} "
              f"control_below_f1N0={d['control_N_below_f1N0']:.3f} "
              f"Ntrough_mean={d['N_trough_mean']:.3f} "
              f"Nc_min30_mean={d['Nc_min30_mean']:.3f}")

print()
print("=== 2. k_elim 扰动在 5给2停下的效应（F 画像三药，n=200/臂） ===")
base_F = build_profile_random("F", n=200)
for kfac in [1.0, 0.7, 1.5]:
    P = arm_P(base_F, "triple", 3)
    bp = bp_of("F", "triple", k_elim=K_ELIM_STD * kfac)
    res = simulate_r4_batch(P, bp)
    idx90 = SNAP_DAYS.index(90)
    H, L, Hc = res["H"][idx90], res["L"][idx90], res["Hc"][idx90]
    closure = ((H < 0.15) & (H < 0.3 * np.maximum(Hc, 1e-9))
               & ~((L >= 0.15) & (L > H))).mean()
    d = decompose(P, bp)
    print(f"[F triple 5on2off kelim x{kfac}] closure90={closure:.3f} "
          f"toxic={d['toxic_either']:.3f} Ntrough_mean={d['N_trough_mean']:.3f}")

print()
print("=== 3. A 画像 r_x0.75 臂核查（n=200） ===")
base_A = build_profile_random("A", n=200)
for rfac, tag in [(1.0, "r_x1.0"), (0.75, "r_x0.75")]:
    P = arm_P(base_A, "triple", 2)
    bp = bp_of("A", "triple", r_scale=PROFILES["A"]["r_scale"] * rfac)
    d = decompose(P, bp)
    # 正常细胞稳态值 N* = K_N*(1 - D_N/rN)，rN = 0.40*r_scale
    rN = 0.40 * PROFILES["A"]["r_scale"] * rfac
    N_star = 1.0 * (1 - 0.05 / rN)
    print(f"[A triple {tag}] rN={rN:.3f}/d N*_steady={N_star:.3f} "
          f"f1*N0={bp['tox_f1'] * bp['N0']:.3f} toxic={d['toxic_either']:.3f} "
          f"trough_total={d['toxic_trough_total']:.3f} "
          f"control_below_f1N0={d['control_N_below_f1N0']:.3f}")
