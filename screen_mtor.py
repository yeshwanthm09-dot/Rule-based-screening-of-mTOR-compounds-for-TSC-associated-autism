import json
import os
import sys

import disease_knowledge
import rule_engine
import screen_core

from screen_core import (load_raw_data, build_compound_table, run_screen, write_results,
                         write_explanations, validate, summarise)


    def main():
    data_folder = "data"
    if len(sys.argv) > 1:
        data_folder = sys.argv[1]
    out_folder = "results"
    if len(sys.argv) > 2:
        out_folder = sys.argv[2]

    print("loading ChEMBL files from", data_folder)
    activities, assays, molecules = load_raw_data(data_folder)
    print("activity records:", len(activities))
    print("assays:", len(assays))
    print("molecules:", len(molecules))

    on_pathway, reached = disease_knowledge.pathway_links_target_to_disease(
        "MTOR", "tuberous_sclerosis_complex")
    print("pathway chain from TSC genes:", " -> ".join(reached))
    print("MTOR reachable from the TSC genes:", on_pathway)

    table = build_compound_table(activities, assays, molecules)
    print("distinct compounds:", len(table))

    settings = rule_engine.make_settings()
    results = run_screen(table, settings, on_pathway)

    counts = summarise(results)
    print()
    print("DECISION COUNTS")
    for key in sorted(counts):
        print("  ", key, counts[key])

    shortlist = write_results(results, out_folder)
    write_explanations(results, out_folder)
    print()
    print("shortlist size:", len(shortlist))

    report = validate(results)
    print()
    print("VALIDATION AGAINST KNOWN mTOR INHIBITORS")
    print("  recovered:", len(report["recovered"]), "of",
          len(report["recovered"]) + len(report["missed"]))
    for item in report["recovered"]:
        print("     +", item[0], item[1], round(item[2], 1), "nM")
    for item in report["missed"]:
        print("     -", item[0], item[1], "|", item[2])
    print()
    print("NEGATIVE CONTROLS (compounds not developed against mTOR)")
    print("  rejected:", len(report["negatives_rejected"]), "of",
          len(report["negatives_rejected"]) + len(report["negatives_kept"]))
    for item in report["negatives_kept"]:
        print("     kept:", item[0], item[1], round(item[2], 1), "nM")

    with open(os.path.join(out_folder, "validation.json"), "w") as handle:
        json.dump(report, handle, indent=2)
    with open(os.path.join(out_folder, "decision_counts.json"), "w") as handle:
        json.dump(counts, handle, indent=2)

    tier_c = [r for r in results if r["decision"] == "PRIORITISED_TIER_C"]
    corroborated = [r for r in tier_c if r["corroborated"] == "yes"]
    print()
    print("Tier C lead candidates:", len(tier_c))
    print("   of which reported in two or more source documents:", len(corroborated))
    for row in sorted(corroborated, key=screen_core.by_potency):
        if row["name"]:
            label = row["name"]
        else:
            label = row["chembl_id"]
        print("     ", label, row["chembl_id"], round(row["median_ic50_nm"], 1), "nM",
              "across", row["n_documents"], "documents")


   main()
