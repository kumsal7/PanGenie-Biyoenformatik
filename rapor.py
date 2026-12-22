#!/usr/bin/env python3
"""Sonuclari tek tabloya toplar, grafikleri cizer, sunumu uretir: rapor.py <calisma klasoru>"""
import sys, gzip, json, csv, os, glob
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pptx import Presentation
from pptx.util import Inches, Pt

W = sys.argv[1]; R = f"{W}/results"
COVS = ["0.5", "1", "2", "5", "10"]; TOP = "10"
ARMS = {"g": ("real reads", "#777777"), "nd": ("simulated, no damage", "#2a78d6"), "d": ("simulated, damaged", "#b8493d")}
TYPES = ["SNP", "indel", "SV"]

def roc(path):
    head, last = None, None
    for line in gzip.open(path, "rt"):
        if line.startswith("#score"): head = line[1:].split()
        elif not line.startswith("#"): last = line.split()
    d = dict(zip(head, last))
    return dict(tp=float(d["true_positives_baseline"]), fp=float(d["false_positives"]), fn=float(d["false_negatives"]),
                precision=float(d["precision"]), recall=float(d["sensitivity"]), f=float(d["f_measure"]))

rows = []
for a in ARMS:
    for c in COVS:
        e = f"{W}/eval/{a}{c}x"
        for typ, fn in (("SNP", "snp_roc"), ("indel", "non_snp_roc")):
            r = roc(f"{e}/correct/{fn}.tsv.gz")
            r["f_found"] = roc(f"{e}/found/{fn}.tsv.gz")["f"]; r["f_correct"] = r["f"]
            rows.append(dict(arm=a, cov=c, type=typ, **r))
        s = json.load(open(f"{e}/sv/summary.json"))
        f, gc = s.get("f1") or 0, s.get("gt_concordance") or 0
        rows.append(dict(arm=a, cov=c, type="SV", tp=s["TP-base"], fp=s["FP"], fn=s["FN"], precision=s.get("precision") or 0,
                         recall=s.get("recall") or 0, f=f, f_found=f, f_correct=f * gc))  # f_correct yaklasik: F x GT uyumu
with open(f"{R}/sonuc.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
V = {(r["arm"], r["cov"], r["type"]): r for r in rows}
x = range(len(COVS)); xl = [c + "x" for c in COVS]

def finish(fig, name):
    h, l = fig.axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=len(l), frameon=False)
    fig.tight_layout(rect=(0, 0, 1, .92)); fig.savefig(f"{R}/{name}.png", dpi=180); plt.close(fig)
    return f"{R}/{name}.png"

def bars(types, arms, name):
    fig, ax = plt.subplots(3, len(types), figsize=(4.2 * len(types), 6), squeeze=False, sharey="row")
    for j, t in enumerate(types):
        for i, m in enumerate(["f", "precision", "recall"]):
            for k, a in enumerate(arms):
                n = .8 / len(arms)
                ax[i][j].bar([v - .4 + n * (k + .5) for v in x], [V[a, c, t][m] for c in COVS], n, label=ARMS[a][0], color=ARMS[a][1])
            ax[i][j].set_xticks(list(x), xl); ax[i][j].set_ylim(0, 1)
        ax[0][j].set_title(t)
    for i, m in enumerate(["F-score", "precision", "recall"]): ax[i][0].set_ylabel(m)
    return finish(fig, name)

def found_correct(a):
    fig, ax = plt.subplots(1, 3, figsize=(12, 4.2), sharey=True)
    for j, t in enumerate(TYPES):
        ax[j].plot(xl, [V[a, c, t]["f_found"] for c in COVS], "o-", label="found", color=ARMS[a][1])
        ax[j].plot(xl, [V[a, c, t]["f_correct"] for c in COVS], "o--", mfc="white", label="genotype also correct", color=ARMS[a][1])
        ax[j].set_title(t); ax[j].set_ylim(0, 1); ax[j].set_xlabel("coverage")
    ax[0].set_ylabel("F-score")
    return finish(fig, f"found_correct_{a}")

def kmers():
    fig, ax = plt.subplots(1, len(COVS), figsize=(13, 3.3))
    for j, c in enumerate(COVS):
        for a in ARMS:
            for p in glob.glob(f"{W}/pg/{a}{c}x*histogram*")[:1]:
                d = [l.split() for l in open(p) if l[0].isdigit()]
                d = [(float(k), float(n)) for k, n, *_ in d if 1 <= float(k) <= 30]
                ax[j].plot([k for k, _ in d], [n for _, n in d], label=ARMS[a][0], color=ARMS[a][1])
        ax[j].set_title(c + "x"); ax[j].set_xlabel("k-mer count in reads")
    return finish(fig, "kmers") if ax[0].lines else None

prs = Presentation(); prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
def slide(title):
    s = prs.slides.add_slide(prs.slide_layouts[5]); t = s.shapes.title
    t.left, t.top, t.width, t.height = Inches(.6), Inches(.3), Inches(12.1), Inches(.9)
    t.text = title; t.text_frame.paragraphs[0].font.size = Pt(30); return s
def text(s, lines, y=1.5, h=5.5, size=18):
    tf = s.shapes.add_textbox(Inches(.7), Inches(y), Inches(12), Inches(h)).text_frame; tf.word_wrap = True
    for i, l in enumerate(lines):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph(); p.text = l; p.font.size = Pt(size); p.space_after = Pt(10)
def pic(s, path, y=1.35, maxh=5.9):
    im = s.shapes.add_picture(path, 0, Inches(y))
    k = min(Inches(12.3) / im.width, Inches(maxh) / im.height)
    im.width, im.height = int(im.width * k), int(im.height * k); im.left = int((prs.slide_width - im.width) / 2)
def table(s, data, y=1.5):
    t = s.shapes.add_table(len(data), len(data[0]), Inches(.7), Inches(y), Inches(12), Inches(.38 * len(data))).table
    for i, row in enumerate(data):
        for j, v in enumerate(row):
            t.cell(i, j).text = str(v); t.cell(i, j).text_frame.paragraphs[0].font.size = Pt(14)

text(slide("PanGenie on ancient-like reads: SNPs, indels, SVs"), [
    "HG002, autosomes, CHM13 reference. Panel: HPRC1 (44 individuals, 88 haplotypes); HG002 is not in it.",
    "PanGenie counts 31-mers in the reads (no alignment) and infers which panel haplotypes the sample follows.",
    "One PanGenie run genotypes all three variant types; they are separated at evaluation."], size=20)
s = slide("Reads")
reads = [open(f"{R}/reads_{a}{c}x.tsv").read().split() for a in ARMS for c in COVS]
table(s, [["set", "reads", "mean length (bp)", "coverage"]] + reads, y=1.25)
s = slide("Benchmark")
text(s, ["Truth: GIAB HG002 v5.0q (smvar for SNPs and indels, stvar for SVs), inside the benchmark BED files.",
         "SNPs / indels (< 50 bp): rtg vcfeval; --squash-ploidy gives the 'found' score.",
         "SVs (>= 50 bp): truvari bench --pick multi -r 1000 -C 1000 -s 50 -S 15 --sizemax 100000 -p 0.0 -P 0.3 -O 0.0 --passonly",
         "Real arm: Element AVITI reads trimmed to ancient fragment lengths.",
         "Simulated arms: gargammel HS25 at 10x, subsampled to lower depths; damage 0.024,0.36,0.0097,0.55."])
pic(slide("Real vs simulated reads (no damage)"), bars(TYPES, ["g", "nd"], "g_nd"))
pic(slide("Effect of damage"), bars(TYPES, ["nd", "d"], "nd_d"))
pic(slide("Genotype accuracy, damaged reads"), found_correct("d"))
k = kmers()
if k: pic(slide("k-mer distributions"), k, y=2)
table(slide(f"Benchmark numbers at {TOP}x"), [["type", "reads", "TP", "FP", "FN", "precision", "recall", "F"]] +
      [[t, ARMS[a][0], f"{V[a,TOP,t]['tp']:,.0f}", f"{V[a,TOP,t]['fp']:,.0f}", f"{V[a,TOP,t]['fn']:,.0f}"] +
       [f"{V[a,TOP,t][m]:.3f}" for m in ("precision", "recall", "f")] for t in TYPES for a in ARMS])
s = slide("Damage cost: F(no damage) - F(damaged)")
table(s, [["coverage"] + TYPES] + [[c + "x"] + [f"{V['nd',c,t]['f'] - V['d',c,t]['f']:+.3f}" for t in TYPES] for c in COVS])
text(slide("Limits and next steps"), [
    "One individual, one panel, one seed per condition: run-to-run noise is not measured.",
    "Real and simulated arms differ in sequencing technology (AVITI vs Illumina error model).",
    "Recall is capped by the alleles present in the panel.",
    "Next: repeat with other seeds; larger panel (HPRC2, only if HG002 is absent); real ancient genomes."])
prs.save(f"{R}/HG002_pangenie_wg.pptx"); print("Hazir:", R)
