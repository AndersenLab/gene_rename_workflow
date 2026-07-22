#!/bin/bash
#SBATCH -A eande106
#SBATCH -p parallel
#SBATCH -t 24:00:00
#SBATCH -N 1
#SBATCH -n 24
#SBATCH --output=blastp.oe
#SBATCH --job-name="blastp"

source activate blast

blastp -query $query -db $lib -out ${tag}.pb.out -outfmt 6 -num_threads 24

