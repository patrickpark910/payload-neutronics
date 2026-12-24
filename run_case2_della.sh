#!/bin/bash
set -e

walltime=01:25:00
distances=(1 2 3 4 6 7 8 9 11 12 13 14) #(0 5 10 15 20 25 30 35 40 45 50 55 60 65 70)

mkdir -p slurm
for i in "${!distances[@]}"; do
    d=${distances[i]}
    job=c2-d${distances[i]}
    r=$(awk -v d="$d" 'BEGIN {printf "%.1f", (200 - d) / 2}')
    np=1e7
    (( d >= 25 )) && np=1e8

    cat > "slurm/case${job}.slurm" <<EOF
#!/bin/bash
#SBATCH --job-name=$job
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=4G
#SBATCH --time=$walltime
#SBATCH --output=slurm/%x-%j.out

# From the project root, run mkdir -p slurm && sbatch slurm/case${job}.slurm
set -e 

module purge
module load anaconda3/2025.6
conda activate openmc-env

python3 main.py -c 2 -r1 $r -d $d -r2 $r -np $np
EOF
    sbatch "slurm/case${job}.slurm"
done
