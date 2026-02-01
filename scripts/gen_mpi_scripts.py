script_header = """#!/usr/bin/env bash
#SBATCH --job-name={}
#SBATCH --output=out/{}.out
#SBATCH --error=err/{}.err
#SBATCH --ntasks={}
#SBATCH --cpus-per-task=2
#SBATCH --exclusive
#SBATCH --ntasks-per-node=1
#SBATCH --nodes={}
"""

samples = []
with open('samples-mpi.txt', 'r') as f:
    samples = [s.strip() for s in f.readlines()]

tasks = [1, 2, 4, 8, 16, 32, 64]

for ntasks in tasks:
    job_name = f'g16_mpi_{ntasks}'
    with open(f'scripts/srun_{ntasks}.sh', 'w') as f:
        code = script_header.format(job_name, job_name, job_name, ntasks, ntasks)
        for sample in samples:
            code += f'srun ./parsim-mpi {sample}\n'
        f.write(code)

with open(f'scripts/sbatch_all.sh', 'w') as f:
    for ntasks in tasks:
        f.write(f'sbatch srun_{ntasks}.sh\n')