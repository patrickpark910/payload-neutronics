#!/bin/bash
set -e

walltime=01:05:00
distances=(0 5 10 15 20 25 30 35 40 45 50 55 60 65 70)
letters=abcdefghijklmnopqrstuvwxyz

mkdir -p slurm
for i in "${!distances[@]}"; do
    d=${distances[i]}
    job=2${letters:i:1}
    r=$(awk -v d="$d" 'BEGIN {printf "%.1f", (200 - d) / 2}')
    np=1e7
    (( d >= 25 )) && np=1e8

    cat > "slurm/run_case${job}_della.slurm" <<EOF
#!/bin/bash
#SBATCH --job-name=$job
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=4G
#SBATCH --time=$walltime
#SBATCH --output=slurm/%x-%j.out

# From the project root, run mkdir -p slurm && sbatch slurm/run_case${job}_della.slurm
set -e  # Exit immediately if a command fails (non-zero exit status)

module purge
module load anaconda3
conda activate openmc

python3 main.py -c 2 -r1 $r -d $d -r2 $r -np $np
EOF
    sbatch "slurm/run_case${job}_della.slurm"
done
