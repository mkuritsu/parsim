#!/usr/bin/env bash
#SBATCH --job-name=g16_mpi_16
#SBATCH --output=out/g16_mpi_16.out
#SBATCH --error=err/g16_mpi_16.err
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=2
#SBATCH --exclusive
#SBATCH --ntasks-per-node=1
#SBATCH --nodes=16
srun ./parsim-mpi -50 10000 200 500000 10
srun ./parsim-mpi 1 5000 100 1000000 4
srun ./parsim-mpi 1 5000 100 1000000 100
srun ./parsim-mpi 3 5000 50 1000000 300
srun ./parsim-mpi 3 5000 50 1000000 500
srun ./parsim-mpi -6 200000 1000 10000000 20
srun ./parsim-mpi 6 100000 1000 10000000 30
