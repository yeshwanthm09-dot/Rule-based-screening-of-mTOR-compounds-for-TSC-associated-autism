import csv
import json
import subprocess
import os
import time

BASE = "https://www.ebi.ac.uk/chembl/api/data"
COMPLEXES = {"mTORC1": "CHEMBL4296661","mTORC2": "CHEMBL4523999",}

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


def download_all(url_without_offset):
records = []
offset = 0
while True:
page = get_json(url_without_offset + "&offset=" + str(offset))
records.extend(page["activities"])
if page["page_meta"]["next"] is None:
 break
offset = offset + 1000
time.sleep(0.5)
return records

complex_records = {}
for name in COMPLEXES:
target = COMPLEXES[name]
print("downloading", name, target)
url = BASE + "/activity?target_chembl_id=" + target + "&format=json&limit=1000"
complex_records[name] = download_all(url)
print("   ", len(complex_records[name]), "records")

with open("results/final_prioritised_set.csv") as handle:
final_ids = [row["chembl_id"] for row in csv.DictReader(handle)]
print("final compounds:", len(final_ids))

print("downloading every activity record for the final compounds")
per_compound = []
for start in range(0, len(final_ids), 20):
batch = final_ids[start:start + 20]
url = (BASE + "/activity?molecule_chembl_id__in=" + ",".join(batch) + "&format=json&limit=1000")
per_compound.extend(download_all(url))
print("   records so far:", len(per_compound))

with open("data/complex_activities.json", "w") as handle:
json.dump(complex_records, handle)
with open("data/final_compound_all_activities.json", "w") as handle:
json.dump(per_compound, handle)
print("saved")
