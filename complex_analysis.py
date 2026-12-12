import csv
import json
import os
import re
import statistics

C1_PATTERN = re.compile(r"4E-?BP|p70S6K|S6K1|S6 ribosomal|ribosomal protein S6|Thr389|T389", re.I)
C2_PATTERN = re.compile(r"(AKT|PKB).{0,40}(Ser.?473|S473)|(Ser.?473|S473).{0,40}(AKT|PKB)", re.I)

os.makedirs("results", exist_ok=True)


def usable_ic50(record):
if record["standard_type"] != "IC50":
return None
if record["standard_units"] != "nM" or record["standard_value"] is None:
return None
if record["standard_relation"] != "=":
return None
if record["data_validity_comment"] is not None:
return None
return float(record["standard_value"])


def median_by_compound(records):
collected = {}
for record in records:
value = usable_ic50(record)
if value is None:
 continue
 compound = record["molecule_chembl_id"]
 if compound not in collected:
 collected[compound] = []
 collected[compound].append(value)
 medians = {}
 for compound in collected:
 medians[compound] = statistics.median(collected[compound])
 return medians


def main():
 with open("data/complex_activities.json") as handle:
complexes = json.load(handle)
with open("data/activities.json") as handle:
 mtor_records = json.load(handle)

 rows = {}
 with open("results/all_compounds.csv") as handle:
 for row in csv.DictReader(handle):
  rows[row["chembl_id"]] = row
  with open("results/final_prioritised_set.csv") as handle:
  final = set(row["chembl_id"] for row in csv.DictReader(handle))
  tier_c = set()
  for key in rows:
  if rows[key]["decision"] == "PRIORITISED_TIER_C":
  tier_c.add(key)

   c1 = median_by_compound(complexes["mTORC1"])
   c2 = median_by_compound(complexes["mTORC2"])
   both = sorted(set(c1) & set(c2))

    print("COMPLEX-LEVEL COVERAGE IN ChEMBL")
    print("  compounds with an mTORC1 IC50:", len(c1))
    print("  compounds with an mTORC2 IC50:", len(c2))
    print("  compounds with both:", len(both))
    print("  of those, present in our mTOR set:", len(set(both) & set(rows)))
    print("  of those, in Tier C:", len(set(both) & tier_c))
    print("  of those, in the final 48:", len(set(both) & final))

    cell_c1 = set()
    cell_c2 = set()
    for record in mtor_records:
     description = record["assay_description"] or ""
     if record["bao_label"] not in ("cell-based format", "organism-based format"):
     continue
     if C1_PATTERN.search(description):
     cell_c1.add(record["molecule_chembl_id"])
     if C2_PATTERN.search(description):
     cell_c2.add(record["molecule_chembl_id"])

    print()
    print("CELLULAR COMPLEX-RESOLVING READOUTS INSIDE THE mTOR DATASET")
    print("  mTORC1-proximal (p-S6K / p-4E-BP1 in cells):", len(cell_c1))
    print("  mTORC2-proximal (p-AKT Ser473 in cells):", len(cell_c2))
    print("  compounds with both readouts:", len(cell_c1 & cell_c2))
    print("  of Tier C with both:", len(cell_c1 & cell_c2 & tier_c))
    print("  of the final 48 with both:", len(cell_c1 & cell_c2 & final))

    out = []
    for compound in both:
     if c1[compound] > 0:
    ratio = c2[compound] / c1[compound]
    ratio_text = round(ratio, 2)
     else:
     ratio_text = ""

    if compound in rows:
    in_dataset = "yes"
    if "screen_decision" in rows[compound]:
    decision = rows[compound]["screen_decision"]
    else:
    decision = rows[compound]["decision"]
    else:
    in_dataset = "no"
    decision = ""

    out.append({
    "chembl_id": compound,
    "mtorc1_ic50_nm": round(c1[compound], 3),
    "mtorc2_ic50_nm": round(c2[compound], 3),
    "c2_over_c1_ratio": ratio_text,
    "in_mtor_dataset": in_dataset,
    "screen_decision": decision,
        })
    with open("results/complex_selectivity.csv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(out[0].keys()))
    writer.writeheader()
    for row in out:
    writer.writerow(row)

    ratios = [c2[c] / c1[c] for c in both if c1[c] > 0]
    ratios.sort()
    print()
    print("mTORC1 VERSUS mTORC2 IN THE", len(ratios), "COMPOUNDS THAT HAVE BOTH")
    print("  median mTORC1 IC50: %.1f nM" % statistics.median([c1[c] for c in both]))
    print("  median mTORC2 IC50: %.1f nM" % statistics.median([c2[c] for c in both]))
    print("  median mTORC2/mTORC1 ratio: %.2f" % statistics.median(ratios))
    print("  compounds >= 10-fold mTORC1-selective:", sum(1 for r in ratios if r >= 10))
    print("  compounds >= 3-fold mTORC1-selective:", sum(1 for r in ratios if r >= 3))
    print("  compounds within 3-fold (balanced):",
    sum(1 for r in ratios if 1.0 / 3 <= r < 3))
    print("  compounds >= 3-fold mTORC2-selective:", sum(1 for r in ratios if r < 1.0 / 3))

    ranked = []
    for compound in both:
    if c1[compound] > 0:
    ranked.append((c2[compound] / c1[compound], compound))
    ranked.sort(reverse=True)
    best = ranked[:8]
    print("  most mTORC1-selective compounds:")
    for ratio, compound in best:
    tag = ""
    if compound in rows:
    tag = "  [in our mTOR set: " + rows[compound]["decision"] + "]"
    print("     %-16s mTORC1 %8.1f nM  mTORC2 %9.1f nM  %6.1f-fold%s" %
    (compound, c1[compound], c2[compound], ratio, tag))
main()
