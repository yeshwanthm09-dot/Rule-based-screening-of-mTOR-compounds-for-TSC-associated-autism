import csv
import json
import os

      import disease_knowledge
     import rule_engine

    TIER_ORDER = {"PRIORITISED_TIER_C": 0, "PRIORITISED_TIER_B": 1, "PRIORITISED_TIER_A": 2}


    def by_potency(row):
    return row["median_ic50_nm"]

     def tier_then_potency(row):
    return (TIER_ORDER[row["decision"]], row["median_ic50_nm"])


    def load_raw_data(data_folder):
    with open(os.path.join(data_folder, "activities.json")) as handle:
        activities = json.load(handle)
    with open(os.path.join(data_folder, "assays.json")) as handle:
        assays = json.load(handle)
    with open(os.path.join(data_folder, "molecules.json")) as handle:
        molecules = json.load(handle)
    return activities, assays, molecules


    def build_compound_table(activities, assays, molecules):
    confidence_by_assay = {}
    for assay in assays:
        confidence_by_assay[assay["assay_chembl_id"]] = assay["confidence_score"]

    molecule_by_id = {}
    for molecule in molecules:
        molecule_by_id[molecule["molecule_chembl_id"]] = molecule

    table = {}
    for activity in activities:
        compound_id = activity["molecule_chembl_id"]
        if compound_id is None:
        continue
        if compound_id not in table:
        molecule = molecule_by_id.get(compound_id, {})
        properties = molecule.get("molecule_properties") or {}
        table[compound_id] = {
        "chembl_id": compound_id,
       "name": molecule.get("pref_name"),
         "max_phase": molecule.get("max_phase"),
         "smiles": (molecule.get("molecule_structures") or {}).get("canonical_smiles"),
         "properties": properties,
         "records": [],
            }
        value = activity["standard_value"]
        table[compound_id]["records"].append({
            "target_organism": activity["target_organism"],
            "bao_label": activity["bao_label"],
            "assay_chembl_id": activity["assay_chembl_id"],
            "confidence_score": confidence_by_assay.get(activity["assay_chembl_id"]),
            "standard_units": activity["standard_units"],
            "standard_value": float(value) if value is not None else None,
            "standard_relation": activity["standard_relation"],
            "data_validity_comment": activity["data_validity_comment"],
            "document_chembl_id": activity["document_chembl_id"],
            "document_year": activity["document_year"],
        })
    return table


    def starting_facts_for(compound, on_pathway):
    facts = [rule_engine.Fact("compound", compound["chembl_id"])]
    if compound["name"]:
        facts.append(rule_engine.Fact("compound_name", compound["chembl_id"], compound["name"]))
    for record in compound["records"]:
        facts.append(rule_engine.Fact("activity_record", compound["chembl_id"], record))
    properties = compound["properties"]
    needed = ["full_mwt", "alogp", "hbd", "hba"]
    have_all = all(properties.get(key) is not None for key in needed)
    if have_all:
        facts.append(rule_engine.Fact("physchem", compound["chembl_id"], {
            "mw": float(properties["full_mwt"]),
            "logp": float(properties["alogp"]),
            "hbd": int(properties["hbd"]),
            "hba": int(properties["hba"]),
            "tpsa": float(properties["psa"]) if properties.get("psa") is not None else None,
        }))
    if on_pathway:
        facts.append(rule_engine.Fact("target_on_tsc_pathway", compound["chembl_id"], "MTOR"))
    return facts


    def run_screen(table, settings, on_pathway):
    results = []
    for compound_id in sorted(table):
        compound = table[compound_id]
        facts = starting_facts_for(compound, on_pathway)
        derived, trace = rule_engine.forward_chain(facts, settings)
        decision, reason = rule_engine.classify(derived, settings)
        ic50 = None
        n_records = 0
        for fact in derived:
            if fact.name == "representative_ic50_nm":
                ic50 = fact.value
                n_records = fact.detail
        violations = None
        n_documents = 0
        for fact in derived:
     if fact.name == "lipinski_violations":
        violations = fact.value
      if fact.name in ("corroborated_by_documents", "single_report_only"):
      n_documents = fact.value
        results.append({
            "chembl_id": compound_id,
            "name": compound["name"] or "",
            "max_phase": compound["max_phase"],
            "decision": decision,
            "reason": reason,
            "median_ic50_nm": ic50,
            "admissible_records": n_records,
            "total_records": len(compound["records"]),
            "lipinski_violations": violations,
            "n_documents": n_documents,
            "corroborated": "yes" if n_documents >= 2 else "no",
            "mw": compound["properties"].get("full_mwt"),
            "logp": compound["properties"].get("alogp"),
            "tpsa": compound["properties"].get("psa"),
            "hbd": compound["properties"].get("hbd"),
            "hba": compound["properties"].get("hba"),
            "smiles": compound["smiles"],
            "trace": trace,
        })
    return results


     def write_results(results, out_folder):
    if not os.path.isdir(out_folder):
        os.makedirs(out_folder)
    columns = ["chembl_id", "name", "decision", "reason", "median_ic50_nm",    "admissible_records",
               "total_records", "lipinski_violations", "n_documents", "corroborated",
               "mw", "logp", "tpsa", "hbd", "hba", "max_phase", "smiles"]
    with open(os.path.join(out_folder, "all_compounds.csv"), "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        for row in results:
            writer.writerow(row)

    shortlist = [r for r in results if r["decision"].startswith("PRIORITISED")]
    shortlist.sort(key=tier_then_potency)
    with open(os.path.join(out_folder, "shortlist.csv"), "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        for row in shortlist:
            writer.writerow(row)
    return shortlist


    def write_explanations(results, out_folder, how_many=15):
    shortlist = [r for r in results if r["decision"] == "PRIORITISED_TIER_C"]
    shortlist.sort(key=by_potency)
    lines = []
    for row in shortlist[:how_many]:
        lines.append("=" * 72)
        if row["name"]:
            label = row["name"]
        else:
            label = row["chembl_id"]
        lines.append(label + "  (" + row["chembl_id"] + ")")
        lines.append("decision: " + row["decision"])
        lines.append("because: " + row["reason"])
        lines.append("rules that fired:")
        for rule_name, fact in row["trace"]:
            if fact.name == "admissible_ic50":
                lines.append("   " + rule_name + " -> IC50 " + str(fact.value) +
                             " nM from assay " + str(fact.detail) +
                             " reported in " + str(fact.document))
            else:
                lines.append("   " + rule_name + " -> " + str(fact.name) + " " +
                             str(rule_engine.payload(fact)))
        lines.append("")
    with open(os.path.join(out_folder, "explanations.txt"), "w") as handle:
        handle.write("\n".join(lines))


    def validate(results):
    by_name = {}
    for row in results:
        if row["name"]:
            by_name[row["name"]] = row
        report = {"recovered": [], "missed": [], "negatives_kept": [], "negatives_rejected": []}
         for name in disease_knowledge.KNOWN_MTOR_INHIBITORS:
        row = by_name.get(name)
        if row is None:
            continue
        if row["decision"].startswith("PRIORITISED"):
            report["recovered"].append((name, row["decision"], row["median_ic50_nm"]))
        else:
            report["missed"].append((name, row["decision"], row["reason"]))
        for name in disease_knowledge.NOT_MTOR_DIRECTED:
        row = by_name.get(name)
        if row is None:
            continue
        if row["decision"].startswith("PRIORITISED"):
            report["negatives_kept"].append((name, row["decision"], row["median_ic50_nm"]))
        else:
            report["negatives_rejected"].append((name, row["decision"], row["reason"]))
    return report


    def summarise(results):
    counts = {}
    for row in results:
        counts[row["decision"]] = counts.get(row["decision"], 0) + 1
    return counts
