# Rule-based screening of mTOR compounds for TSC-associated autism

Yeshwanth Mahesh, December 2026
Final project for BMIN 5200.

## What this does

Tuberous sclerosis complex is caused by loss of TSC1 or TSC2. That leaves mTOR
signalling switched on, and about 40% of children with TSC also have autism.
So mTOR inhibitors are worth looking at.

This program reads mTOR activity data from ChEMBL and sorts every compound into
one of three answers: prioritised, excluded, or insufficient evidence. It is a
rule engine, not a machine learning model. Ten rules run over the data until no
new conclusions appear.

For every compound it also keeps the list of rules that fired, so you can see
why it got the answer it got.


## The files

The rule engine:

- `rule_engine.py` - the ten rules and the loop that runs them
- `disease_knowledge.py` - TSC to mTOR pathway facts, and the test compound lists
- `screen_core.py` - loading the data, running the screen, writing output
- `screen_mtor.py` - run this to do the screen

Getting the data:

- `download_data.py` - mTOR IC50 records from ChEMBL
- `download_offtargets.py` - PI3K records, for selectivity
- `download_complexes.py` - mTORC1 and mTORC2 records

Further analysis:

- `extended_analysis.py` - PI3K selectivity, scaffolds, precision and recall
- `complex_analysis.py` - mTORC1 against mTORC2
- `make_figures.py` - the six result figures
- `make_architecture_figure.py` - the system diagram

The parameter sweep, :

- `make_job_list.py` - writes the list of runs to do
- `run_one_job.py` - does one block of runs
- `submit_hpc.sh` - SLURM script for a cluster
- `collect_results.py` - puts the output into one CSV

## How to run it

Run everything from inside this folder. The scripts use relative paths.

```

python3 download_data.py
python3 download_offtargets.py
python3 download_complexes.py
python3 screen_mtor.py data results
python3 extended_analysis.py
python3 complex_analysis.py
python3 make_figures.py
```

The downloads take a while and write about 130 MB into `data/`. That folder is
not in this repository because it is too big for GitHub, which is why you have
to run the download scripts first.


### The parameter sweep

The sweep reruns the screen 252 times with different threshold settings, plus
313 more runs each leaving out one source paper, to see how much the answer
depends on the choices I made. The results are already in `results/`, so you do
not need to run it.

On a cluster:

```
python3 make_job_list.py
sbatch submit_hpc.sh <path to this folder on the cluster>
python3 collect_results.py sensitivity results
```

On one machine:

```
python3 make_job_list.py
python3 run_one_job.py jobs.jsonl 0 565 data sensitivity
python3 collect_results.py sensitivity results
```

## What is in results/

- `final_prioritised_set.csv` - the 48 compounds
- `explanations.txt` - worked examples showing which rules fired and why
- `all_compounds.csv` - all 5,465 compounds with their answer and the reason
- `validation.json` - the known-inhibitor and negative-control results
- `selectivity.csv` - PI3K selectivity
- `complex_selectivity.csv` - mTORC1 against mTORC2, 87 compounds
- `scaffolds.csv` - scaffold families
- `sensitivity_grid.csv` - the 252 threshold combinations
- `precision_recall.csv` - precision and recall for each of those
- `lodo_runs.csv` - the leave-one-paper-out runs


## Where the data comes from

ChEMBL release 37, from the EMBL-EBI ChEMBL web services,
https://www.ebi.ac.uk/chembl/. ChEMBL data is CC BY-SA 3.0.

The target is mTOR: ChEMBL id CHEMBL2842, UniProt P42345, human, single
protein. The off-target data covers the four PI3K catalytic isoforms, PIK3CA
(CHEMBL4005), PIK3CB (CHEMBL3145), PIK3CD (CHEMBL3130) and PIK3CG
(CHEMBL3267). The complex data uses mTORC1 (CHEMBL4296661) and mTORC2
(CHEMBL4523999).
