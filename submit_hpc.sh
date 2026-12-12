#!/bin/bash
#SBATCH --partition=defq
#SBATCH --array=0-56
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=logs/task.out
#SBATCH --error=logs/task.err

PROJECT_DIR=$1
BLOCK_SIZE=10

cd "$PROJECT_DIR"
mkdir -p logs sensitivity

FIRST_INDEX=$(( SLURM_ARRAY_TASK_ID * BLOCK_SIZE ))
echo "array task $SLURM_ARRAY_TASK_ID on $(hostname)"
echo "running jobs $FIRST_INDEX to $(( FIRST_INDEX + BLOCK_SIZE - 1 ))"
date
python3 run_one_job.py jobs.jsonl "$FIRST_INDEX" "$BLOCK_SIZE" data sensitivity

echo "task finished"
date
