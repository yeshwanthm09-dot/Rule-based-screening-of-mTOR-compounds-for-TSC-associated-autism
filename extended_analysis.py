import csv
import json
import os
import statistics
import collections

from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")

os.makedirs("results", exist_ok=True)
os.makedirs("figures", exist_ok=True)
def family_size(item):
 return len(item[1])
def by_selectivity(row):
  return row["selectivity_ratio"]

def by_recall(point):
  return point["recall"]

def by_f1_then_size(point):  return (-point["f1"], point["shortlist_total"])

def number(value):
  try:
  return float(value)
   except (TypeError, ValueError):
   return None

def admissible_offtarget_ic50(records):
 best = {}
 for record in records:
  if record["target_organism"] != "Homo sapiens":
   continue
    if record["bao_label"] != "single protein format":
     continue
     if record["standard_units"] != "nM" or record["standard_value"] is None:
     continue
     if record["standard_relation"] != "=":
    continue
     if record["data_validity_comment"] is not None:
     continue
     compound = record["molecule_chembl_id"]
     value = float(record["standard_value"])
    if compound not in best:
     best[compound] = []
   best[compound].append(value)
   medians = {}
    for compound in best:
   medians[compound] = statistics.median(best[compound])
    return medians


def selectivity_analysis(rows, offtarget_file, out_folder):
 with open(offtarget_file) as handle:
 off = json.load(handle)
 per_gene = {}
 for gene in off:
  per_gene[gene] = admissible_offtarget_ic50(off[gene])

  out_rows = []
  for row in rows:
  if not row["decision"].startswith("PRIORITISED"):
  continue
  mtor = number(row["median_ic50_nm"])
  if mtor is None or mtor <= 0:
  continue
  values = {}
   for gene in per_gene:
   if row["chembl_id"] in per_gene[gene]:
   values[gene] = per_gene[gene][row["chembl_id"]]
   if len(values) == 0:
   verdict = "no PI3K data"
   ratio = None
    weakest = None
   else:
     weakest = min(values.values())
     ratio = weakest / mtor
     if ratio >= 10.0:
 verdict = "mTOR-selective (>=10x)"
 elif ratio >= 3.0:
 verdict = "modestly selective (3-10x)"
       else:
      verdict = "dual PI3K/mTOR (<3x)"
     out_rows.append({
     "chembl_id": row["chembl_id"],
        "name": row["name"],
       "decision": row["decision"],
       "mtor_ic50_nm": mtor,
         "best_pi3k_ic50_nm": weakest,
        "isoforms_measured": len(values),
       "selectivity_ratio": round(ratio, 2) if ratio is not None else "",
      "selectivity_call": verdict,
       })

    with open(os.path.join(out_folder, "selectivity.csv"), "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(out_rows[0].keys()))
    writer.writeheader()
    for row in out_rows:
    writer.writerow(row)
    return out_rows


def scaffold_analysis(rows, out_folder):
 scaffolds = {}
 failed = 0
 for row in rows:
  if row["decision"] != "PRIORITISED_TIER_C":
  continue
   smiles = row["smiles"]
  if not smiles:
   failed = failed + 1
  continue
  molecule = Chem.MolFromSmiles(smiles)
   if molecule is None:
   failed = failed + 1
   continue
   core = MurckoScaffold.GetScaffoldForMol(molecule)
    key = Chem.MolToSmiles(core)
   if key not in scaffolds:
    scaffolds[key] = []
    scaffolds[key].append(row)
    ranked = []
    for key in scaffolds:
     ranked.append((key, scaffolds[key]))
    ranked.sort(key=family_size, reverse=True)
    with open(os.path.join(out_folder, "scaffolds.csv"), "w", newline="") as handle:
      writer = csv.writer(handle)
      writer.writerow(["scaffold_smiles", "compounds", "example_chembl_id",
     "best_ic50_nm", "source_documents"])
     for key, members in ranked:
     best = min(number(m["median_ic50_nm"]) for m in members)
    documents = sum(int(m["n_documents"]) for m in members)
    writer.writerow([key, len(members), members[0]["chembl_id"], best, documents])
    return ranked, failed


def precision_recall(grid_path):
points = []
 with open(grid_path) as handle:
  for row in csv.DictReader(handle):
   recovered = int(row["known_recovered"])
   missed = int(row["known_missed"])
   kept = int(row["negatives_kept"])
   rejected = int(row["negatives_rejected"])
    if recovered + kept == 0:
   continue
   precision = recovered / float(recovered + kept)
   recall = recovered / float(recovered + missed)
   specificity = rejected / float(rejected + kept)
   points.append({
  "ic50_cutoff_nm": float(row["ic50_cutoff_nm"]),
  "max_lipinski_violations": int(row["max_lipinski_violations"]),
   "min_confidence": int(row["min_confidence"]),
   "require_exact_relation": row["require_exact_relation"],
   "apply_cns_rule": row["apply_cns_rule"],
   "cns_max_tpsa": float(row["cns_max_tpsa"]),
   "precision": round(precision, 4),
    "recall": round(recall, 4),
    "specificity": round(specificity, 4),
    "f1": round(2 * precision * recall / (precision + recall), 4),
    "shortlist_total": int(row["shortlist_total"]),
     })
    return points
    
def main():
 out_folder = "results"
 with open(os.path.join(out_folder, "all_compounds.csv")) as handle:
 rows = list(csv.DictReader(handle))
 print("PI3K SELECTIVITY")
 selectivity = selectivity_analysis(rows, "data/offtarget_activities.json", out_folder)
 calls = collections.Counter(r["selectivity_call"] for r in selectivity)
 for call in calls.most_common():
 print("   ", call[1], call[0])
 tier_c = [r for r in selectivity if r["decision"] == "PRIORITISED_TIER_C"]
 tier_c_calls = collections.Counter(r["selectivity_call"] for r in tier_c)
 print("   within Tier C (n =", len(tier_c), "):")
 for call in tier_c_calls.most_common():
  print("      ", call[1], call[0])
  selective = [r for r in tier_c if r["selectivity_call"] == "mTOR-selective (>=10x)"]
  selective.sort(key=by_selectivity, reverse=True)
 print("   most selective Tier C compounds:")
 for row in selective[:10]:
  print("      %-16s %8.1f nM mTOR  %10.1f nM PI3K  %7.0fx" %
  (row["chembl_id"], row["mtor_ic50_nm"], row["best_pi3k_ic50_nm"],
  row["selectivity_ratio"]))
   print()
    print("SCAFFOLD DIVERSITY OF TIER C")
    ranked, failed = scaffold_analysis(rows, out_folder)
    print("   distinct Murcko scaffolds:", len(ranked))
    print("   compounds that could not be parsed:", failed)
    total = sum(len(m) for _, m in ranked)
    print("   compounds analysed:", total)
    biggest = sum(len(m) for _, m in ranked[:5])
    print("   share of Tier C in the five largest scaffold families: %.1f%%" %
     (100.0 * biggest / total))
    print("   singleton scaffolds:", sum(1 for _, m in ranked if len(m) == 1))
    for key, members in ranked[:8]:
    print("      %3d compounds  %s" % (len(members), key[:70]))

    print()
    print("PRECISION AND RECALL ACROSS THE PARAMETER GRID")
    points = precision_recall(os.path.join(out_folder, "sensitivity_grid.csv"))
    with open(os.path.join(out_folder, "precision_recall.csv"), "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(points[0].keys()))
    writer.writeheader()
    for point in points:
    writer.writerow(point)
    scored = sorted(points, key=by_f1_then_size)
    best = scored[0]
    print("   grid points scored:", len(points))
    print("   best F1 setting:", best)
    perfect = [p for p in points if p["precision"] == 1.0]
    perfect.sort(key=by_recall, reverse=True)
    print("   highest recall at perfect precision:", perfect[0] if perfect else "none")


main()
