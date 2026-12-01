#!/bin/bash
# Example SLURM job for a cluster. Adjust the partition, modules and rank count.
# The number of MPI ranks must not exceed Nz+1 or Nx/2+1.
#SBATCH --job-name=igwdns
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --time=12:00:00
#SBATCH --output=igwdns_%j.out
module load gcc openmpi fftw openblas     # names depend on the cluster
export OPENBLAS_NUM_THREADS=1
srun ./igwdns cases/collision_phi90_highres.txt
