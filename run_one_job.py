import json
import os
import sys

import disease_knowledge
import rule_engine
import screen_core


def read_job_block(job_file, first_index, how_many):
jobs = []
with open(job_file) as handle:
 for line_number, line in enumerate(handle):
 if first_index <= line_number < first_index + how_many:
 job = json.loads(line)
 job["job_index"] = line_number
 jobs.append(job)
 return jobs


def run_grid_job(table, job, on_pathway):
    settings = rule_engine.make_settings(
    ic50_cutoff_nm=job["ic50_cutoff_nm"],
     max_lipinski_violations=job["max_lipinski_violations"],
     min_confidence=job["min_confidence"],
    require_exact_relation=job["require_exact_relation"],
     apply_cns_rule=job["apply_cns_rule"],
    cns_max_tpsa=job["cns_max_tpsa"],
    )
    results = screen_core.run_screen(table, settings, on_pathway)
    counts = {}
    for row in results:
    counts[row["decision"]] = counts.get(row["decision"], 0) + 1
    validation = screen_core.validate(results)
    answer = dict(job)
    answer["counts"] = counts
    answer["known_recovered"] = len(validation["recovered"])
    answer["known_missed"] = len(validation["missed"])
    answer["negatives_kept"] = len(validation["negatives_kept"])
    answer["negatives_rejected"] = len(validation["negatives_rejected"])
    answer["tier_c_ids"] = sorted(r["chembl_id"] for r in results
                                  if r["decision"] == "PRIORITISED_TIER_C")
    return answer


def run_leave_out_job(full_table, job, on_pathway):
    held_out = job["held_out_document"]
    table = {}
    for compound_id in full_table:
 compound = full_table[compound_id]
  kept = [r for r in compound["records"] if r["document_chembl_id"] != held_out]
 if len(kept) == 0:
   continue
        copy = dict(compound)
        copy["records"] = kept
        table[compound_id] = copy
    settings = rule_engine.make_settings()
    results = screen_core.run_screen(table, settings, on_pathway)
    counts = {}
    for row in results:
        counts[row["decision"]] = counts.get(row["decision"], 0) + 1
    answer = dict(job)
    answer["counts"] = counts
    answer["compounds_considered"] = len(table)
    answer["tier_c_ids"] = sorted(r["chembl_id"] for r in results
                                  if r["decision"] == "PRIORITISED_TIER_C")
    return answer


    def main():
    job_file = sys.argv[1]
    first_index = int(sys.argv[2])
    how_many = int(sys.argv[3])
    data_folder = sys.argv[4]
    out_folder = sys.argv[5]

    if not os.path.isdir(out_folder):
        os.makedirs(out_folder)

    activities, assays, molecules = screen_core.load_raw_data(data_folder)
    table = screen_core.build_compound_table(activities, assays, molecules)
    on_pathway, _ = disease_knowledge.pathway_links_target_to_disease(
        "MTOR", "tuberous_sclerosis_complex")

    jobs = read_job_block(job_file, first_index, how_many)
    print("this task will run", len(jobs), "jobs starting at index", first_index)

    answers = []
    for job in jobs:
        if job["kind"] == "grid":
            answers.append(run_grid_job(table, job, on_pathway))
        else:
            answers.append(run_leave_out_job(table, job, on_pathway))
        print("   finished job", job["job_index"], job["kind"])

    out_file = os.path.join(out_folder, "block_" + str(first_index) + ".json")
    with open(out_file, "w") as handle:
        json.dump(answers, handle)
    print("wrote", out_file)


main()
