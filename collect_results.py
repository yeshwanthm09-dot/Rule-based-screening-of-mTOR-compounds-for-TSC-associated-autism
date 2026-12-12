import csv
import json
import os
import sys


def grid_order(answer):
return (answer["ic50_cutoff_nm"], answer["max_lipinski_violations"],
answer["min_confidence"])


def load_blocks(folder):
answers = []
for name in sorted(os.listdir(folder)):
if name.startswith("block_") and name.endswith(".json"):
with open(os.path.join(folder, name)) as handle:
answers.extend(json.load(handle))
return answers


def main():
folder = "sensitivity"
if len(sys.argv) > 1:
folder = sys.argv[1]
out_folder = "results"
if len(sys.argv) > 2:
out_folder = sys.argv[2]
if not os.path.isdir(out_folder):
os.makedirs(out_folder)

answers = load_blocks(folder)
grid = [a for a in answers if a["kind"] == "grid"]
leave_out = [a for a in answers if a["kind"] == "leave_one_document_out"]
print("collected", len(answers), "job results")
print("   grid points:", len(grid))
print("   leave-one-document-out runs:", len(leave_out))

columns = ["ic50_cutoff_nm", "max_lipinski_violations", "min_confidence",
"require_exact_relation", "apply_cns_rule", "cns_max_tpsa",
"excluded", "insufficient", "tier_a", "tier_b", "tier_c",
"shortlist_total", "known_recovered", "known_missed",
 "negatives_kept", "negatives_rejected"]
    with open(os.path.join(out_folder, "sensitivity_grid.csv"), "w", newline="") as handle:
 writer = csv.DictWriter(handle, fieldnames=columns)
writer.writeheader()
 for answer in sorted(grid, key=grid_order):
 counts = answer["counts"]
 tier_a = counts.get("PRIORITISED_TIER_A", 0)
 tier_b = counts.get("PRIORITISED_TIER_B", 0)
 tier_c = counts.get("PRIORITISED_TIER_C", 0)
 writer.writerow({
 "ic50_cutoff_nm": answer["ic50_cutoff_nm"],
 "max_lipinski_violations": answer["max_lipinski_violations"],
 "min_confidence": answer["min_confidence"],
  "require_exact_relation": answer["require_exact_relation"],
  "apply_cns_rule": answer["apply_cns_rule"],
 "cns_max_tpsa": answer["cns_max_tpsa"],
 "excluded": counts.get("EXCLUDED", 0),
 "insufficient": counts.get("INSUFFICIENT_EVIDENCE", 0),
  "tier_a": tier_a,
 "tier_b": tier_b,
  "tier_c": tier_c,
  "shortlist_total": tier_a + tier_b + tier_c,
 "known_recovered": answer["known_recovered"],
 "known_missed": answer["known_missed"],
  "negatives_kept": answer["negatives_kept"],
 "negatives_rejected": answer["negatives_rejected"],
            })

  baseline = set()
  with open(os.path.join(out_folder, "all_compounds.csv")) as handle:
  for row in csv.DictReader(handle):
  if row["decision"] == "PRIORITISED_TIER_C":
  baseline.add(row["chembl_id"])

   stability = {}
   for answer in leave_out:
   members = set(answer["tier_c_ids"])
   for compound_id in baseline:
   if compound_id not in stability:
   stability[compound_id] = 0
   if compound_id in members:
   stability[compound_id] = stability[compound_id] + 1

   with open(os.path.join(out_folder, "lodo_stability.csv"), "w", newline="") as handle:
   writer = csv.writer(handle)
   writer.writerow(["chembl_id", "times_retained", "runs", "retention_fraction"])
   ranked = []
   for compound_id in stability:
  ranked.append((-stability[compound_id], compound_id))
    ranked.sort()
    for _, compound_id in ranked:
    kept = stability[compound_id]
    writer.writerow([compound_id, kept, len(leave_out),
    round(kept / float(len(leave_out)), 4)])

    sizes = [a["counts"].get("PRIORITISED_TIER_C", 0) for a in leave_out]
    always = sum(1 for c in stability if stability[c] == len(leave_out))
    print()
    print("Tier C size in the full run:", len(baseline))
    print("Tier C size across leave-one-document-out runs: min", min(sizes),
    "median", sorted(sizes)[len(sizes) // 2], "max", max(sizes))
    print("compounds retained in every leave-one-document-out run:", always,
    "of", len(baseline))

    summary = {
    "grid_points": len(grid),
    "lodo_runs": len(leave_out),
    "baseline_tier_c": len(baseline),
     "tier_c_always_retained": always,
    "lodo_tier_c_min": min(sizes),
    "lodo_tier_c_max": max(sizes),
    }
    with open(os.path.join(out_folder, "hpc_summary.json"), "w") as handle:
    json.dump(summary, handle, indent=2)

main()
