import json

jobs = []

ic50_cutoffs = [10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0]
lipinski_limits = [0, 1, 2]
confidences = [8, 9]
relation_choices = [True, False]
cns_choices = [True, False]
tpsa_choices = [70.0, 90.0]

for cutoff in ic50_cutoffs:
 for limit in lipinski_limits:
 for confidence in confidences:
 for exact in relation_choices:
 for cns in cns_choices:
 for tpsa in tpsa_choices:
 if not cns and tpsa != 90.0:
 continue
 jobs.append({
 "kind": "grid",
 "ic50_cutoff_nm": cutoff,
 "max_lipinski_violations": limit,
 "min_confidence": confidence,
 "require_exact_relation": exact,
 "apply_cns_rule": cns,
 "cns_max_tpsa": tpsa,
                        })

with open("data/activities.json") as handle:
activities = json.load(handle)
found = set()
for record in activities:
if record["document_chembl_id"]:
found.add(record["document_chembl_id"])
documents = sorted(found)
for document in documents:
jobs.append({"kind": "leave_one_document_out", "held_out_document": document})
with open("jobs.jsonl", "w") as handle:
for job in jobs:
handle.write(json.dumps(job) + "\n")
print("grid jobs:", sum(1 for j in jobs if j["kind"] == "grid"))
print("leave-one-document-out jobs:",
sum(1 for j in jobs if j["kind"] == "leave_one_document_out"))
print("total jobs:", len(jobs))
