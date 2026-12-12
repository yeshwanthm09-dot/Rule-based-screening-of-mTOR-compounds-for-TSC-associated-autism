import json
import subprocess
import os
import time

BASE = "https://www.ebi.ac.uk/chembl/api/data"

OFF_TARGETS = {"PIK3CA": "CHEMBL4005", "PIK3CB": "CHEMBL3145", "PIK3CD": "CHEMBL3130", "PIK3CG": "CHEMBL3267",}
os.makedirs("data", exist_ok=True)

def get_json(url):
 for attempt in range(4):
 finished = subprocess.run(["curl", "-s", "--max-time", "120", url],
 capture_output=True, text=True)
  if finished.returncode == 0 and finished.stdout.strip().startswith("{"):
  return json.loads(finished.stdout)
  print("   retry", attempt + 1)
  time.sleep(5)
  aise SystemExit("could not download " + url)

everything = {}
for gene in OFF_TARGETS:
target_id = OFF_TARGETS[gene]
 print("downloading", gene, target_id)
 records = []
  offset = 0
  while True:
  url = (BASE + "/activity?target_chembl_id=" + target_id +
  "&standard_type=IC50&format=json&limit=1000&offset=" + str(offset))
   page = get_json(url)
   records.extend(page["activities"])
   if page["page_meta"]["next"] is None:
   break
   offset = offset + 1000
    time.sleep(1)
    print("   ", gene, len(records), "IC50 records")
    everything[gene] = records

with open("data/offtarget_activities.json", "w") as handle:
json.dump(everything, handle)
total = sum(len(everything[g]) for g in everything)
print("saved", total, "off-target IC50 records")
