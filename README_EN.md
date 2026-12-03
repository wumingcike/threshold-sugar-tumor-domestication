# Threshold-Dependent Modified-Sugar Metabolic Domestication Therapy: From Single-Drug to Triple-Drug Treatment — Computational Modeling and Patient Stratification

> **Positioning statement (read first):** This repository is the complete open archive of a **"hypothesis + computational modeling"** study. It is not proof of efficacy, not a clinical guideline, and not medical advice. This study contains no new experimental data, no molecular entity, and no clinical results. All nine stages, 2,275,102 simulations in total, were run in theoretical models under assumed parameters. Every conclusion is conditional and falsifiable, and whether it holds depends on measurable parameters (threshold K, alternative-fuel dependence alt, normal-cell uptake u_N, pharmacokinetics). No absolute claims are made.

English version of the README. Chinese version: [README.md](README.md). The full paper is available in Chinese (`round5/paper_full_v2.md`) and in English (`paper_full_v2_en.md`).

## Conclusion in one sentence

The final regimen ("dual components: prodrug + delivery" with fixed 5-days-on/2-days-off dosing, R4 level) reached a six-profile mean of 93.6% over 365 days at a clean baseline, but in none of the 180 realistic gate combinations did all six profiles pass 80% at the same time; the ceiling is profile C (79.0% at best) — **the regimen holds only conditionally, simulation has topped out on the main axes, and the next step is in vitro measurement only**.

## Background

This study tests the theoretical feasibility of a threshold-dependent modified-sugar metabolic domestication strategy: a modified glucose analogue suppresses proliferation only once its intracellular accumulation reaches a threshold, thereby selectively restraining high-glucose-uptake tumor cells, while normal cells are spared by low uptake and short cycles; high-proliferation clones are domesticated, and low-metabolism escape clones lose their competitive advantage and are eliminated. The original paper claimed that a 7-day intravenous infusion would provide long-term tumor control without continued dosing, but provided no molecular entity, no threshold value, and no experimental data.

The study proceeded in nine stages (2,275,102 simulations in total):

| Stage | Content | Simulations | Key result |
|---|---|---|---|
| v1 single drug | Base ODE model (H/L/N populations + Hill threshold inhibition) | 3,406 | Random-parameter 90-day closed-loop only 3.0%; 7-day dosing 0.0%; rebound after stopping 88.0% |
| v2 dual drug | Second drug (alternative-fuel blockade) + computational paper | 2,190 | Closed-loop 4.6%; best combination (continuous dosing + strong dual drug) closed-loop 21.1%, escape 31.2%, toxicity 27.5% |
| v3 changed algorithms / drugs / theories | Spatial model, stochastic model, PK/PD, second-drug comparison, adaptive dosing, evolutionary steering | 5,110 | Spatial model closed-loop 0.9% (tumor core is half a sanctuary); autophagy inhibition the best second drug (27.1% at strong efficacy); OXPHOS inhibition worst (8.0%) and counterproductive; adaptive dosing and evolutionary steering both negative |
| v4 triple drug and patient stratification | Triple drug (sugar + autophagy inhibition + FAO inhibition) × six patient profiles | 25,376 | "Tolerable closed-loop" went from 0 to non-zero for the first time (grid 22.2%, by profile 12%–32%, best profile A 31.6%); profiles C, E, D clearly not applicable; maintenance after debulking added only about 1 percentage point |
| v5–v24 | Twenty new versions (changed target, combination, dosing, population, framework, toxicity reduction) | 630,606 | Seven worth continuing (v09 delivery for toxicity reduction unconditionally positive; v16, v15, v19, v13, v21, v23 conditional), thirteen falsified |
| 15 branches | Combinations and deepening from the seven promising versions | 875,614 | Top three: b03 (KRAS+IDH double mutation), b10 ("prodrug + delivery" dual components), b02 (E_N is the first variable) |
| 3 deepened branches | Deepened validation of b03/b10/b02 | 342,600 | b10 > b03 > b02; b10 final regimen is dual components + fixed 5-days-on/2-days-off, R4 level (clean 95.8%, moderate stress 92.8%); b03 K window [0.23, 0.42]; b02 showed that a 0.1 drop in E_N is worth approximately 5.6 points of R |
| Round 5 | 365-day stress testing of the final regimen under full realistic gates + b03 K window validation | 390,200 | Best combination mean 92.9%, but 0/180 combinations let all six profiles pass 80% at the same time; profile C is rescuable by shortening holidays (continuous 97.0%, titration 97.5%, 6-days-on/1-day-off 96.3%); carrier toxicity c is a cliff (profile A: 85% at c = 0.10 → 0% at c = 0.12); K window revised to [0.17, 0.42], lower bound weak; profile A has no robust rescue |

## Key findings (model predictions, not experimental results)

1. **The 7-day regimen as a standalone therapy is falsified**: 90-day closed-loop 0.0%, rebound after stopping 88%–91.6%. This is a structural problem, not a parameter-tuning problem.
2. **The structural dilemma**: controlling the tumor requires continuous dosing, and continuous dosing releases the low-metabolism escape clones while poisoning normal cells; the K–toxicity coupling was not broken.
3. **The variable that matters is normal-tissue uptake E_N, not tumor selectivity R**: a 0.1 drop in E_N is worth approximately 5.6 points of R.
4. **Carrier toxicity c is a cliff**: in profile A, c rising from 0.10 to 0.12 drives tolerable closed-loop from 85% directly to zero.
5. **The prodrug is the highest-gain component**: ablation showed that removing the prodrug costs −37.1 percentage points, while removing delivery costs only −8.2 percentage points.
6. **Dead ends**: adaptive dosing, evolutionary steering, OXPHOS as the second drug, brain-tumor indication, the 7-day short course, and maintenance after debulking.
7. **Profile-stratified dosing is the only viable form**: profile C on continuous/titration/6-days-on/1-day-off, all other profiles on 5-days-on/2-days-off; no single uniform regimen exists.

## In vitro falsification points (in priority order)

The next step is in vitro measurement only, not further simulation. Falsification order (see `round5/in_vitro_plan_v2.md` for details):

1. **Tied first**: carrier toxicity c; Experiment 1 (GLUT subtype selectivity / tumor-to-normal uptake ratio, with decision criteria refined by per-profile E_N thresholds for passing 80%: A 0.19, B 0.34, C 0.35, D 0.29, E 0.24, F 0.38)
2. **Second**: measured K of the KRAS+IDH double mutant (unlocking holds if it falls in [0.17, 0.42]; if ≤0.12 or ≥0.60, the headline is void)
3. **Third**: genotype → K/alt mapping
4. After that: the pH activation curve (h judged by the E_N standard); perfusion d and titration robustness have been downgraded

## Repository structure

```
.
├── README.md                      Chinese version of this file
├── README_EN.md                   This file
├── LICENSE                        Code license (MIT)
├── paper_full.md                  Full paper, first version (v1–v4, 36,082 simulations)
├── paper_full_v2_en.md            Full paper, second version, English (all 2,275,102 simulations)
├── revised_paper.md               Critical revision of the original paper (v1, with 12 points of concern)
├── computational_paper.md         Computational paper version (v2, dual drug)
├── paper_v2_outline.md            Outline of the second version of the paper
├── conclusions.txt / dual_conclusions.txt
│                                  Conclusion summaries for v1 / v2
├── simulate.py / simulate_dual.py  v1 single-drug / v2 dual-drug simulation code
├── plot_figures.py / plot_dual_figures.py
│                                  Plotting scripts
├── results_summary.json / results_dual.json
│                                  v1 / v2 result summaries
├── scan_data.npz / scan_data_dual.npz
│                                  v1 / v2 raw scan data (not included in the repository; see note below)
├── simulation_figures/            v1–v2 figures
├── round3/                        Round 3: spatial / stochastic / PK-PD / second-drug comparison / theory tests
├── round4/                        Round 4: triple drug × six profiles + patient protocol draft
├── versions/                      v05–v24: twenty new versions, each with report, code, results, and figures
├── branches/                      Fifteen branches (including next_round/ with the three deepened branches)
├── round5/                        Round 5: stress testing of the final regimen + K window validation
│   ├── round5_report.md           Round 5 report
│   ├── paper_full_v2.md           Full paper, second version (576 lines, 13 chapters, all 2,275,102 simulations)
│   ├── in_vitro_plan_v2.md        In vitro experiment plan, version 2
│   ├── round5_results.json        Round 5 summary results
│   └── main/ / aux/               Main track / auxiliary track reports, code, and results
├── preprint/                      Preprint manuscripts (preprint_manuscript.md, 849 lines) and submission guide
│   └── en/                        English preprint (paper_full_v2_en.md, preprint_manuscript_en.pdf, glossary.md)
└── in_vitro_plan.md               In vitro experiment plan, version 1
```

## Reproduction

Dependencies: Python 3.12, numpy, matplotlib, scipy.

```bash
pip install numpy matplotlib scipy
```

Each `simulate*.py` can be run directly, for example:

```bash
python3 simulate.py            # v1 single drug
python3 simulate_dual.py       # v2 dual drug
python3 round3/round3_simulate.py
python3 round4/round4_simulate.py
python3 round5/main/main_simulate.py
```

Each `results.json` is the output of the corresponding code, and each `plot_*.py` is the plotting script. Parameter sources fall into three classes: **literature** (published values or their magnitudes), **assumptions** (no public data; treated as internally consistent values, marked as such in the text), and **calibration** (v1 assumed values retained for comparability with earlier rounds). ODEs are integrated by the Euler method (dt = 0.2 days); the stochastic model uses tau-leaping.

## Files not included (note)

Because of upload-tool limits, this repository does not contain binary files: all PNG figures (approximately 170), the raw `*.npz` data, and the preprint PDF. All text, code, and result JSONs are included. The complete preprint (with all 20 figures) is published as a PDF on Zenodo (https://doi.org/10.5281/zenodo.24773880); contact the author for the complete figures and raw data.

## License

- **Code** (all `.py` simulation and plotting scripts): **MIT License**, see `LICENSE`.
- **Paper and text content** (`.md` papers, reports, and plans): **CC BY 4.0** (Creative Commons Attribution 4.0 International); cite the author when reusing.

## Author and contact

- Author: **Li Ning**, Independent Researcher
- Contact: 17696196032@163.com

## AI Contribution Statement

**Muse (Meta's AI assistant) is a co-creator of this study**, contributing to research design, simulation code, data analysis, and manuscript drafting. Under international academic norms (COPE / ICMJE), an AI system cannot serve as a formal author, so only Li Ning is listed as author; this statement stands as the formal academic record and is published and cited together with the paper.

## Citation

```
Li, N. (2026). Threshold-Dependent Modified-Sugar Metabolic Domestication Therapy:
From Single-Drug to Triple-Drug Treatment — Computational Modeling and Patient
Stratification. Preprint. Zenodo. https://doi.org/10.5281/zenodo.24773880
```

(Zenodo record DOI: https://doi.org/10.5281/zenodo.24773880)
