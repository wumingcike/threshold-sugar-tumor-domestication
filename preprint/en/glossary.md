# Glossary — Chinese to English Terminology for paper_full_v2

Source: `~/workspace/tumor-threshold-sim/round5/paper_full_v2.md` (Chinese, 575 lines).
English version: `preprint/en/paper_full_v2_en.md`.
Rule: use these translations consistently throughout. Do not introduce synonyms for the same Chinese term.

## Title

- 阈值依赖性修饰糖代谢驯化疗法：从单药到三药的计算建模与患者分层研究
- Threshold-Dependent Modified-Sugar Metabolic Domestication Therapy: From Single-Drug to Triple-Drug Treatment — Computational Modeling and Patient Stratification

## Core terms

| Chinese | English |
|---|---|
| 阈值依赖性修饰糖代谢驯化疗法 | threshold-dependent modified-sugar metabolic domestication therapy |
| 阈值依赖性修饰糖 | threshold-dependent modified sugar |
| 修饰葡萄糖类似物 | modified glucose analogue |
| 驯化 | domestication |
| 闭环 | closed-loop (closure) |
| 可耐受闭环 | tolerable closed-loop |
| 闭环率 | closed-loop rate |
| 可耐受闭环率 | tolerable closed-loop rate |
| 逃逸（克隆） | escape (clone) |
| 低代谢逃逸克隆 (L) | low-metabolism escape clone (L) |
| 高代谢肿瘤克隆 (H) | high-metabolism tumour clone — USE: high-metabolism tumor clone (H) |
| 正常增殖细胞 (N) | normal proliferating cells (N) |
| 正常细胞摄取 | normal-cell uptake |
| 肿瘤摄取 | tumor uptake |
| 患者画像 | patient profile |
| 前药 | prodrug |
| 递送 | delivery |
| 载体毒性 | carrier toxicity |
| 替代燃料 | alternative fuel |
| 替代燃料代偿 | alternative-fuel compensation |
| 给药 | dosing; administration (use "dosing" for 给药方案/给药方式) |
| 持续给药 | continuous dosing |
| 固定给药 | fixed dosing |
| 5 给 2 停 | 5-days-on/2-days-off |
| 6 给 1 停 | 6-days-on/1-day-off |
| 7 给 7 停 | 7-days-on/7-days-off |
| 滴定 | titration |
| 剂量滴定 | dose titration |
| 阈值 K | threshold K |
| Hill 陡度 | Hill coefficient (n) |
| 谷氨酰胺酶抑制 | glutaminase inhibition |
| 脂肪酸氧化抑制 | fatty-acid oxidation (FAO) inhibition |
| 自噬抑制 | autophagy inhibition |
| 氧化磷酸化抑制 | oxidative phosphorylation (OXPHOS) inhibition |
| 适应性给药 | adaptive dosing |
| 演化导向 | evolutionary steering |
| 演化博弈 | evolutionary game theory |
| 减瘤 | debulking |
| 鲁棒性 | robustness |
| 敏感性 | sensitivity |
| 灌注 | perfusion |
| 血脑屏障 | blood-brain barrier |
| 瓦博格效应 | Warburg effect |
| 证伪 | falsification |
| 可证伪 | falsifiable |
| 体外 | in vitro |
| 体内 | in vivo |
| 基因型 | genotype |
| 双突变 | double mutation |
| 毒性 | toxicity |
| 逃逸率 | escape rate |
| 反弹 | rebound |
| 窗口 | window |
| 关卡 | gate |
| 现实关卡 | realistic gate |
| 悬崖 | cliff |
| 陡坡 | steep slope |
| 断崖 | cliff (abrupt collapse) — use "cliff" only where the Chinese says 断崖/悬崖 with abrupt drop; use "steep slope" for 陡坡 |
| 常微分方程 | ordinary differential equation (ODE) |
| 空间异质性 | spatial heterogeneity |
| 随机模型 | stochastic model |
| tau-leaping | tau-leaping |
| PK/PD | PK/PD |
| 增殖刹车 | proliferation brake |
| 杀伤力 | killing power |
| 维持治疗 | maintenance therapy |
| 先放后糖 | radiotherapy-first followed by sugar therapy |
| 按画像分流给药 | profile-stratified dosing |
| 统一形态 | uniform regimen |
| 大白话 | plain language (only if it appears; keep out of the formal text) |

## Symbols and parameters — keep unchanged

H, L, N, K, alt, u_N, u_L, u_H, E_N, E_T, R, c, d, h, n, eff2, S0, S(t), C_H, C_L, C_N, r_H, r_L, r_N, k_elim, k_c, c_L, μ, beta_N, tau2, g, p_bbb, Km, GLUT, FDG, SUV, IC50, CB-839, 2-DG, KRAS, IDH, TP53, OXPHOS, FAO, GLS, ASCT2, FASN, MCT1, CSC, Tpot.

## Numbers and units

- Keep every number identical to the Chinese text. Do not round, convert, or "improve" any figure.
- 个百分点 → percentage points (pp on second use).
- 约 → approximately; ≈ → approximately / ~ (keep ≈ where it appears in tables).
- Ranges use en dashes: 12%–32%, [0.17, 0.42].
- Dates: December 3, 2026.
- Use American spelling throughout: tumor (not tumour), modeling (not modelling), behavior, center, etc.

## Figures and tables

- 图 N → Figure N; 表 → Table.
- Figure captions: translate the Chinese caption; keep the figure number.
- Figure file paths: rewrite to `../figs/<basename>.png` (figures live in `preprint/figs/`).
- Keep code filenames, file paths in Appendix D, and all reference entries verbatim. Do not translate reference entries (including the Chinese reference [4]); translate only the note after the reference list.

## Section headings (use exactly)

- Abstract; Keywords
- 1 Introduction
- 2 Methods
  - 2.1 Nature of the Study
  - 2.2 The Base ODE Model (v1, Shared by All Rounds)
  - 2.3 Dual-Drug Extension (v2)
  - 2.4 Triple-Drug Extension (v4) and Comparison of Second-Drug Mechanisms (v3)
  - 2.5 Spatial Heterogeneity Model (v3-S1)
  - 2.6 Stochastic Model (v3-S2)
  - 2.7 PK/PD Model (v3-S3)
  - 2.8 Six Patient Profiles (v4, Core Method)
  - 2.9 Endpoint Definitions (Consistent Across the Four Rounds)
  - 2.10 Simulation Scale Summary
  - 2.11 Parameter Table and Sources (Literature Calibration)
- 3 Results (Model Predictions)
  - 3.1 v1 Single Drug: Closure Holds Only in a Narrow Corner, and a Structural Dilemma Emerges
  - 3.2 v2 Dual Drug: A Real but Limited Improvement
  - 3.3 v3 Changing Algorithms: None of the Three Algorithms Overturned the First Two Rounds; They Strengthened the Conclusions
  - 3.4 v3 Changing Drugs: Autophagy Inhibition Performed Best; OXPHOS Inhibition Was Worst and Counterproductive
  - 3.5 v3 Changing Theories: Both Negative
  - 3.6 v4 Triple-Drug Grid: Triple Drug Outperformed Dual Drug, but the Gain Came from "Moving the Window", Not from "Making the Toxic Corner Safe"
  - 3.7 v4 by Patient Profile: Triple Drug Beat Single Drug Across the Board, but Tolerable Closed-Loop Rates Were Only 12%–32%
  - 3.8 v4 Maintenance After Debulking: Only About 1 Percentage Point Added to Closure (Negative Result)
  - 3.9 v4 Robustness and Sensitivity
  - 3.10 v5–v24: Twenty Versions, Seven Worth Continuing, Thirteen Falsified (630,606 Simulations)
  - 3.11 Fifteen Branches: b03 and b10 Most Worth Continuing; b02 Showed E_N Is the First Variable (875,614 Simulations)
  - 3.12 Three Deepened Branches: b03_next, b10_next, b02_next (342,600 Simulations)
  - 3.13 Round 5: 365-Day Stress Testing of the Final Regimen and Validation of the b03 K Window (390,200 Simulations)
- 4 Toxicity: The Central Limitation of This Study
  - 4.1 Toxicity Originates Mainly in the Sugar Drug Itself, Not in the Second or Third Drugs
  - 4.2 The K–Toxicity Coupling Was Not Broken
  - 4.3 "Tolerable Closed-Loop" Is the Metric That Matters for Patients
  - 4.4 Dose Reduction Cannot Rescue Low-Toxicity-Tolerance Profiles: No Dose Window Exists
  - 4.5 Worst Corners: Tolerable Closed-Loop Rates Are Far More Fragile Than Closed-Loop Rates
  - 4.6 The Only Route to Lower Toxicity: Reducing Normal-Cell Uptake (u_N)
  - 4.7 New Toxicity Evidence from Round 5: The Cliff in c, the Return of d, and the Cost of Titration
- 5 Discussion
  - 5.1 What Holds: The Parts of the Hypothesis That Stand
  - 5.2 What Does Not Hold: Twelve Review Comments on the Original Paper (v1 Revision, Corrected)
  - 5.3 Comparison with Chemotherapy and Targeted Drugs: Lower Killing Power, by Design and as a Problem
  - 5.4 Limitations of This Study
  - 5.5 Falsifiable Predictions and Next Steps (in Priority Order)
  - 5.6 Revised Falsification Order After Round 5 (Updated; Basis for In Vitro Plan v2)
- 6 A Patient-Centred Draft Protocol (Derived Computationally)
  - 6.1 What This Protocol Is and Is Not
  - 6.2 Eligible Populations and Exclusion Criteria (from Round 4)
  - 6.3 Dosing Regimen (Model-Derived)
  - 6.4 Monitoring, Stopping/Switching Rules, and Failure Plans
- 7 Conclusions
- Acknowledgments (new section in the English version, placed after Section 7 and before References; contains the AI Contribution Statement)
- References
- Appendix A: Simulation Counts for the First Four Rounds
- Appendix B: Parameter Sources
- Appendix C: Relation to the First Revised Draft (v1)
- Appendix D: Reproducibility Notes and Figure List

## Style rules (formal academic register)

- No contractions (do not write don't, can't, isn't, it's).
- No colloquial expressions, no first-person anecdotes, no rhetorical questions.
- Do NOT use AI-cliché filler: "delve", "delve into", "it is important to note that", "it should be noted that", "in today's world", "game-changer", "groundbreaking", "cutting-edge", "shed light on", "a testament to", "plays a crucial role in" (use "is required for", "determines", or a precise verb instead), "moreover/furthermore" more than once per section.
- Prefer precise verbs and short sentences. State results directly: "X was 3.0%." not "It is worth noting that X was found to be 3.0%."
- The positioning statement must keep its full force: this is a hypothesis + computational modeling study; it is not proof of efficacy, not a clinical guideline, and not medical advice.
- Keep all negative results, all caveats, and all "not yet measured / no public data" statements. Do not soften them.
- Do not add new claims, interpretations, or recommendations that are not in the Chinese text.
