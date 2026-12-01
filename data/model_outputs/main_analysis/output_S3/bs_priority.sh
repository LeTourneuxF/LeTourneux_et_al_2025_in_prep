#!/bin/bash
#SBATCH --time=1:00:00
#SBATCH --account=def-legagn3
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --output=prty.out
#SBATCH --job-name=priority
#SBATCH --mail-user=frederic.letourneux.1@ulaval.ca
#SBATCH --mail-type=ALL

module load gcc/9.3.0
module load r/4.2.1

Rscript joint_analysis_priority.R