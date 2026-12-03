#!/usr/bin/env python3
"""Assemble paper_full_v2_en.md from parts A, B, C."""
import re

BASE = "/home/hatch/workspace/tumor-threshold-sim/preprint/en"
parts_dir = BASE + "/parts"

a = open(f"{parts_dir}/partA.md", encoding="utf-8").read()
b = open(f"{parts_dir}/partB.md", encoding="utf-8").read()
c = open(f"{parts_dir}/partC.md", encoding="utf-8").read()

# Drop Part C's working header line
c = re.sub(r"^# Part C:.*\n\n?", "", c, count=1, flags=re.M)

figs_18_20 = """
![Figure 18](../figs/round5_fig1_gates.png)
*Figure 18: Full realistic gates: distribution of tolerable closed-loop rates for the final regimen ("dual components + fixed 5-days-on/2-days-off, R4 level") over 365 days across all realistic gates (c x d x h x E_N, 180 combinations). Best combination mean 92.9%; combinations with all six profiles at or above 80%: 0/180.*

![Figure 19](../figs/round5_fig2_c_thresholds.png)
*Figure 19: Threshold curves for carrier toxicity c (A c80 approximately 0.101, E c80 approximately 0.154, D c80 approximately 0.355; B and F both above 0.40; C has no c80).*

![Figure 20](../figs/round5_fig3_K_window_365.png)
*Figure 20: K window over 365 days: the b03 K window revised to [0.17, 0.42] (365 days, R4, 5-days-on/2-days-off, common to profiles B-F); the six-profile intersection remains the single point K = 0.42.*
"""

text = a.rstrip() + "\n\n" + b.rstrip() + "\n" + figs_18_20.strip() + "\n\n" + c.lstrip()

# Term unification
text = text.replace("knife-edge reversal", "knife-edge flip")
text = text.replace("Knife-edge reversal", "Knife-edge flip")
text = text.replace("Patient-Centred", "Patient-Centered")
text = text.replace("patient-centred", "patient-centered")
text = text.replace("Centred", "Centered")

open(f"{BASE}/paper_full_v2_en.md", "w", encoding="utf-8").write(text)

# ---- checks ----
words = len(text.split())
print("words:", words)

cjk = re.findall(r"[\u4e00-\u9fff]", text)
print("CJK chars:", len(cjk))
# show context of CJK chars (should only be reference [4])
for m in re.finditer(r".{0,40}[\u4e00-\u9fff]+.{0,40}", text):
    print("CJK context:", m.group(0).replace("\n", " ")[:120])
    break

for pat in [r"\bdon't\b", r"\bcan't\b", r"\bisn't\b", r"\baren't\b", r"\bit's\b",
            r"\bthat's\b", r"\bwe're\b", r"\bthey're\b", r"\bhasn't\b", r"\bhaven't\b",
            r"\bdidn't\b", r"\bdoesn't\b", r"\bwon't\b", r"\bwouldn't\b", r"\bcouldn't\b",
            r"\bdelve\b", r"it is important to note", r"shed light", r"\bmoreover\b",
            r"\bfurthermore\b", r"\btumour\b", r"\bmodelling\b"]:
    hits = re.findall(pat, text, flags=re.I)
    if hits:
        print("FLAG", pat, "->", len(hits))

# figure embed count
print("figure embeds:", len(re.findall(r"!\[Figure \d+\]", text)))
print("Figure numbers:", sorted(set(int(x) for x in re.findall(r"!\[Figure (\d+)\]", text))))
# heading check
for h in re.findall(r"^#{1,3} .+", text, flags=re.M):
    print("H:", h)
