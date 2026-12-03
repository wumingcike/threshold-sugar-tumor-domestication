#!/usr/bin/env python3
"""Build preprint_manuscript_en.pdf from paper_full_v2_en.md via WeasyPrint."""
import markdown
from weasyprint import HTML

BASE = "/home/hatch/workspace/tumor-threshold-sim/preprint/en"
md = open(f"{BASE}/paper_full_v2_en.md", encoding="utf-8").read()
body = markdown.markdown(md, extensions=["tables", "fenced_code"])

CSS = """
@page { size: A4; margin: 2cm 1.8cm; }
body { font-family: "DejaVu Serif", "Liberation Serif", "Noto Serif", serif; font-size: 11pt; line-height: 1.6; color: #111; }
h1 { font-size: 20pt; text-align: center; line-height: 1.4; margin-top: 2em; page-break-after: avoid; }
h2 { font-size: 15pt; margin-top: 1.6em; border-bottom: 1px solid #999; padding-bottom: 4px; page-break-after: avoid; }
h3 { font-size: 13pt; margin-top: 1.2em; page-break-after: avoid; }
p { text-align: justify; margin: 0.5em 0; }
img { max-width: 100%; display: block; margin: 0.8em auto; page-break-inside: avoid; }
table { border-collapse: collapse; margin: 0.8em auto; font-size: 9pt; width: 100%; }
th, td { border: 1px solid #999; padding: 4px 6px; text-align: left; vertical-align: top; }
th { background: #f0ede6; }
blockquote { border-left: 3px solid #C9A86A; background: #faf7f0; padding: 0.6em 1em; margin: 1em 0; }
blockquote p { margin: 0; }
hr { border: none; border-top: 1px solid #bbb; margin: 1.5em 0; }
code { font-family: monospace; font-size: 9pt; }
ul, ol { margin: 0.4em 0; padding-left: 1.5em; }
li { margin: 0.2em 0; }
"""

html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Threshold-Dependent Modified-Sugar Metabolic Domestication Therapy: From Single-Drug to Triple-Drug Treatment</title>
<style>{CSS}</style>
</head>
<body>
{body}
</body>
</html>"""

open(f"{BASE}/preprint_manuscript_en.html", "w", encoding="utf-8").write(html)
HTML(string=html, base_url=BASE + "/").write_pdf(f"{BASE}/preprint_manuscript_en.pdf")
print("PDF written")

from pypdf import PdfReader
r = PdfReader(f"{BASE}/preprint_manuscript_en.pdf")
print("pages:", len(r.pages))
import os
print("size MB:", round(os.path.getsize(f"{BASE}/preprint_manuscript_en.pdf") / 1e6, 2))
# count embedded images
imgs = 0
for p in r.pages:
    try:
        imgs += len(p.images)
    except Exception:
        pass
print("embedded images:", imgs)
# spot-check text on a few pages
for i in [0, 1, len(r.pages) // 2, len(r.pages) - 1]:
    t = r.pages[i].extract_text() or ""
    print(f"--- page {i+1} first 150 chars:", t[:150].replace("\n", " "))
