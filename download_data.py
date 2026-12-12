import json
import subprocess
import os
import time

BASE = "https://www.ebi.ac.uk/chembl/api/data"
TARGET = "CHEMBL2842"
os.makedirs("data", exist_ok=True)


def get_json(url):
for attempt in range(4):
finished = subprocess.run(["curl", "-s", "--max-time", "120", url],
capture_output=True, text=True)
if finished.returncode == 0 and finished.stdout.strip().startswith("{"):
return json.loads(finished.stdout)
print("   retry", attempt + 1)
time.sleep(5)
raise SystemExit("could not download " + url)


def download_activities():
activities = []
offset = 0
while True:
url = (BASE + "/activity?target_chembl_id=" + TARGET +
"&standard_type=IC50&format=json&limit=1000&offset=" + str(offset))
 page = get_json(url)
 activities.extend(page["activities"])
print("   activities downloaded so far:", len(activities))
if page["page_meta"]["next"] is None:
 break
 offset = offset + 1000
time.sleep(1)
return activities


def download_in_batches(endpoint, id_field, id_list, result_key):
collected = []
batch_size = 40
for start in range(0, len(id_list), batch_size):
batch = id_list[start:start + batch_size]
url = (BASE + "/" + endpoint + "?" + id_field + "__in=" + ",".join(batch) +
"&format=json&limit=1000")
 page = get_json(url)
 collected.extend(page[result_key])
 print("   " + endpoint + " downloaded so far:", len(collected))
 time.sleep(0.5)
return collected


print("Step 1: downloading mTOR IC50 activity records from ChEMBL")
activity_records = download_activities()

assay_ids = set()
molecule_ids = set()
for record in activity_records:
if record["assay_chembl_id"]:
assay_ids.add(record["assay_chembl_id"])
if record["molecule_chembl_id"]:
 molecule_ids.add(record["molecule_chembl_id"])
assay_ids = sorted(assay_ids)
molecule_ids = sorted(molecule_ids)
print("unique assays:", len(assay_ids), " unique molecules:", len(molecule_ids))

print("Step 2: downloading the assay records")
assay_records = download_in_batches("assay", "assay_chembl_id", assay_ids, "assays")
print("Step 3: downloading the molecule records")
molecule_records = download_in_batches("molecule", "molecule_chembl_id", molecule_ids, "molecules")

with open("data/activities.json", "w") as handle:
json.dump(activity_records, handle)
with open("data/assays.json", "w") as handle:
json.dump(assay_records, handle)
with open("data/molecules.json", "w") as handle:
json.dump(molecule_records, handle)

print(" doone.")
print("activities:", len(activity_records))
print("assays:", len(assay_records))
print("molecules:", len(molecule_records))
