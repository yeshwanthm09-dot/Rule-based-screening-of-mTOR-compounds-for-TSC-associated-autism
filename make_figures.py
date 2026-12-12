import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE = "#257de0"
ORANGE = "#f47230"
AQUA = "#00b894"
GREY = "#c9c9c9"
TEXT = "#191919"
SOFT = "#666666"

def by_cutoff(row):
return float(row["ic50_cutoff_nm"])

plt.rcParams.update({
"font.size": 8,
"axes.edgecolor": "#b5b5b5",
"axes.labelcolor": TEXT,
 "text.color": TEXT,
 "xtick.color": SOFT,
 "ytick.color": SOFT,
 "axes.spines.top": False,
 "axes.spines.right": False,
 "figure.dpi": 200,
})


def read_rows(path):
with open(path) as handle:
return list(csv.DictReader(handle))


def number(value):
try:
return float(value)
except (TypeError, ValueError):
return None


def figure_funnel(rows, out_path):
 total = len(rows)
have_evidence = [r for r in rows if r["decision"] != "INSUFFICIENT_EVIDENCE"]
 potent = [r for r in have_evidence
 if number(r["median_ic50_nm"]) is not None and number(r["median_ic50_nm"]) <= 1000]
    lipinski = [r for r in potent if int(r["lipinski_violations"]) <= 1]
    cns = [r for r in lipinski if r["decision"] in ("PRIORITISED_TIER_B", "PRIORITISED_TIER_C")]
    lead = [r for r in cns if r["decision"] == "PRIORITISED_TIER_C"]
    selective = 0
    if os.path.exists("results/final_prioritised_set.csv"):
        selective = len(read_rows("results/final_prioritised_set.csv"))

    labels = ["All\ncompounds",
    "R1\nadmissible\nevidence",
    "R3\nIC50\n≤ 1000 nM",
  "R4\nLipinski\n(Tier A)",
  "R5\nCNS-like\n(Tier B)",
  "R10\nIC50 ≤ 100 nM\n(Tier C)",
 "R11\n≥ 10-fold PI3K\nselective"]
 values = [total, len(have_evidence), len(potent), len(lipinski), len(cns),
 len(lead), selective]

  figure, axes = plt.subplots(figsize=(5.6, 3.2))
  positions = range(len(values))
  axes.bar(positions, values, color=BLUE, width=0.62)
  for position, value in zip(positions, values):
  axes.text(position, value + total * 0.022, str(value), ha="center",
  fontsize=8, color=TEXT)
   axes.set_xticks(list(positions))
   axes.set_xticklabels(labels, fontsize=6.2)
   axes.set_ylabel("Compounds remaining")
   axes.set_ylim(0, total * 1.12)
   axes.set_title("Compounds surviving each rule in the mTOR screen", fontsize=9, loc="left")
    axes.grid(axis="y", color="#ededed", linewidth=0.7)
    axes.set_axisbelow(True)
    figure.tight_layout()
    figure.savefig(out_path, bbox_inches="tight")
    plt.close(figure)
    return values


def figure_property_space(rows, out_path):
 groups = {
  "Tier C lead candidate": ([], [], AQUA, 10),
  "Tier A only": ([], [], GREY, 3),
   "Excluded": ([], [], ORANGE, 3),}
    for row in rows:
    mw = number(row["mw"])
   logp = number(row["logp"])
   if mw is None or logp is None:
    continue
    if row["decision"] == "PRIORITISED_TIER_C":
    key = "Tier C lead candidate"
    elif row["decision"] == "PRIORITISED_TIER_A":
    key = "Tier A only"
    elif row["decision"] == "EXCLUDED":
   key = "Excluded"
   else:
   continue
   groups[key][0].append(mw)
   groups[key][1].append(logp)

  figure, axes = plt.subplots(figsize=(4.3, 3.4))
  for name in ["Excluded", "Tier A only", "Tier C lead candidate"]:
  xs, ys, colour, size = groups[name]
  axes.scatter(xs, ys, s=size, c=colour, alpha=0.55, linewidths=0, label=name)
    axes.axvline(500, color=SOFT, linewidth=0.9, linestyle="--")
    axes.axhline(5, color=SOFT, linewidth=0.9, linestyle="--")
    axes.text(505, 9.3, "Lipinski MW 500", fontsize=6, color=SOFT)
    axes.text(60, 5.15, "Lipinski logP 5", fontsize=6, color=SOFT)
    axes.set_xlabel("Molecular weight (Da)")
    axes.set_ylabel("Calculated logP")
    axes.set_xlim(100, 1100)
    axes.set_ylim(-4, 10)
    axes.set_title("Where the shortlist sits in property space", fontsize=9, loc="left")
    axes.legend(frameon=False, fontsize=6.5, loc="lower right", markerscale=2)
    axes.grid(color="#ededed", linewidth=0.7)
    axes.set_axisbelow(True)
    figure.tight_layout()
    figure.savefig(out_path, bbox_inches="tight")
    plt.close(figure)


def figure_sensitivity(path, out_path):
    rows = read_rows(path)
    wanted = [r for r in rows
   if r["min_confidence"] == "8" and r["apply_cns_rule"] == "True"
    and r["cns_max_tpsa"] == "90.0" and r["require_exact_relation"] == "True"]
    points = [r for r in wanted if r["max_lipinski_violations"] == "1"]
    points.sort(key=by_cutoff)
    xs = [float(r["ic50_cutoff_nm"]) for r in points]
    recall = [int(r["known_recovered"]) /
    float(int(r["known_recovered"]) + int(r["known_missed"])) for r in points]
    precision = [int(r["known_recovered"]) /
    float(int(r["known_recovered"]) + int(r["negatives_kept"])) for r in points]

    figure, axes = plt.subplots(figsize=(4.4, 3.1))
    axes.plot(xs, recall, color=BLUE, linewidth=2, marker="o", markersize=4)
    axes.plot(xs, precision, color=ORANGE, linewidth=2, marker="o", markersize=4)
    axes.text(11, recall[0] - 0.07, "recall", fontsize=7, color=BLUE)
    axes.text(2200, precision[-1] - 0.08, "precision", fontsize=7, color=ORANGE)
    axes.axvline(100, color=SOFT, linewidth=0.9, linestyle="--")
 axes.text(115, 0.12, "chosen cutoff\n100 nM", fontsize=6, color=SOFT)
 axes.set_xscale("log")
 axes.set_ylim(0, 1.05)
 axes.set_xlabel("Screening IC50 cutoff (nM)")
 axes.set_ylabel("Fraction of the control set")
    axes.set_title("Recovery of known inhibitors against false positives", fontsize=9, loc="left")
    axes.grid(color="#ededed", linewidth=0.7)
    axes.set_axisbelow(True)
    figure.tight_layout()
    figure.savefig(out_path, bbox_inches="tight")
    plt.close(figure)


def figure_stability(path, out_path):
    rows = read_rows(path)
    baseline = max(int(r["tier_c_size"]) for r in rows)
    losses = sorted(((baseline - int(r["tier_c_size"]), r["held_out_document"]) for r in rows),
                    reverse=True)[:10]
 labels = []
 values = []
 for item in losses:
 labels.append(item[1])
 values.append(item[0])
 labels.reverse()
 values.reverse()

  figure, axes = plt.subplots(figsize=(4.4, 3.0))
  axes.barh(range(len(values)), values, color=BLUE, height=0.62)
  for position, value in enumerate(values):
  axes.text(value + 1.2, position, str(value), va="center", fontsize=7, color=TEXT)
  axes.set_yticks(range(len(labels)))
  axes.set_yticklabels(labels, fontsize=6.3)
  axes.set_xlabel("Tier C compounds lost when the paper is withheld")
  axes.set_xlim(0, baseline * 0.33)
  axes.set_title("Ten source papers the shortlist depends on most", fontsize=9, loc="left")
  axes.grid(axis="x", color="#ededed", linewidth=0.7)
  axes.set_axisbelow(True)
  figure.tight_layout()
  figure.savefig(out_path, bbox_inches="tight")
   plt.close(figure)


def figure_selectivity(path, out_path):
 rows = read_rows(path)
 tier_c_x, tier_c_y = [], []
 other_x, other_y = [], []
 for row in rows:
   mtor = number(row["mtor_ic50_nm"])
   pi3k = number(row["best_pi3k_ic50_nm"])
   if mtor is None or pi3k is None or mtor <= 0 or pi3k <= 0:
   continue
   if row["decision"] == "PRIORITISED_TIER_C":
   tier_c_x.append(mtor)
   tier_c_y.append(pi3k)
   else:
   other_x.append(mtor)
  other_y.append(pi3k)

   figure, axes = plt.subplots(figsize=(4.3, 3.5))
   axes.scatter(other_x, other_y, s=3, c=GREY, alpha=0.5, linewidths=0,
   label="Tier A / Tier B")
    axes.scatter(tier_c_x, tier_c_y, s=11, c=AQUA, alpha=0.8, linewidths=0,
    label="Tier C lead candidate")
    line = [1e-2, 1e6]
    axes.plot(line, line, color=SOFT, linewidth=0.9, linestyle="--")
    axes.plot(line, [v * 10 for v in line], color=ORANGE, linewidth=1.1, linestyle="--")
    axes.text(2e-2, 1.1, "equipotent", fontsize=6, color=SOFT, rotation=34)
    axes.text(2e-2, 11, "10-fold mTOR selective", fontsize=6, color=ORANGE, rotation=34)
    axes.set_xscale("log")
    axes.set_yscale("log")
    axes.set_xlim(1e-2, 1e5)
    axes.set_ylim(1e-1, 1e6)
    axes.set_xlabel("mTOR IC50 (nM)")
    axes.set_ylabel("Most potent PI3K isoform IC50 (nM)")
    axes.set_title("mTOR selectivity over the PI3K isoforms", fontsize=9, loc="left")
    axes.legend(frameon=False, fontsize=6.5, loc="lower right", markerscale=2)
    axes.grid(color="#ededed", linewidth=0.7)
    axes.set_axisbelow(True)
    figure.tight_layout()
    figure.savefig(out_path, bbox_inches="tight")
    plt.close(figure)


def figure_complex(path, out_path):
 rows = read_rows(path)
 xs, ys = [], []
 for row in rows:
  one = number(row["mtorc1_ic50_nm"])
 two = number(row["mtorc2_ic50_nm"])
  if one is None or two is None or one <= 0 or two <= 0:
  continue
  xs.append(one)
  ys.append(two)
    figure, axes = plt.subplots(figsize=(4.3, 3.4))
    axes.scatter(xs, ys, s=16, c=BLUE, alpha=0.65, linewidths=0)
    line = [1e-3, 1e6]
    axes.plot(line, line, color=SOFT, linewidth=0.9, linestyle="--")
    axes.plot(line, [v * 10 for v in line], color=ORANGE, linewidth=1.1, linestyle="--")
    axes.text(0.14, 0.17, "equipotent on both complexes", fontsize=6, color=SOFT, rotation=40)
    axes.text(0.14, 1.7, "10-fold mTORC1 selective", fontsize=6, color=ORANGE, rotation=40)
    axes.set_xscale("log")
    axes.set_yscale("log")
  axes.set_xlim(0.1, 1e5)
  axes.set_ylim(0.1, 1e5)
  axes.set_xlabel("mTORC1 IC50 (nM)")
  axes.set_ylabel("mTORC2 IC50 (nM)")
  axes.set_title("Complex selectivity, where ChEMBL measures both (n = %d)" % len(xs),
  fontsize=9, loc="left")
    axes.grid(color="#ededed", linewidth=0.7)
    axes.set_axisbelow(True)
    figure.tight_layout()
    figure.savefig(out_path, bbox_inches="tight")
    plt.close(figure)


def main():
  if not os.path.isdir("figures"):
  os.makedirs("figures")
  rows = read_rows("results/all_compounds.csv")
  figure_funnel(rows, "figures/figure1_funnel.png")
  print("wrote figures/figure1_funnel.png")
  figure_property_space(rows, "figures/figure2_property_space.png")
  print("wrote figures/figure2_property_space.png")
  if os.path.exists("results/sensitivity_grid.csv"):
  figure_sensitivity("results/sensitivity_grid.csv", "figures/figure3_sensitivity.png")
  print("wrote figures/figure3_sensitivity.png")
  if os.path.exists("results/lodo_runs.csv"):
  figure_stability("results/lodo_runs.csv", "figures/figure4_stability.png")
   print("wrote figures/figure4_stability.png")
    if os.path.exists("results/selectivity.csv"):
    figure_selectivity("results/selectivity.csv", "figures/figure5_selectivity.png")
   print("wrote figures/figure5_selectivity.png")
    if os.path.exists("results/complex_selectivity.csv"):
   figure_complex("results/complex_selectivity.csv", "figures/figure6_complex.png")
   print("wrote figures/figure6_complex.png")

main()
