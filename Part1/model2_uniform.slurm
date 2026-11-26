#!/bin/bash
#SBATCH --account=lp_h_ds_students # Replace this with your own account
#SBATCH --job-name=bayesian_model2_uniform
#SBATCH --ntasks=1
#SBATCH --cluster=wice
#SBATCH --cpus-per-task=4
#SBATCH --time=13:00:00
#SBATCH --output=bayesian_model2_uniform_%j.out
#SBATCH --error=bayesian_model2_uniform_%j.err

cd /data/leuven/388/vsc38834/bayesian/Project # Replace this with your own directory

module purge

module load cluster/wice/batch
module load R/4.4.1-gfbf-2023b
module load JAGS/4.3.2-foss-2023b
module load R-bundle-CRAN/2024.06-foss-2023b

export R_LIBS_USER=$VSC_DATA/Rlibs/R-4.4.1

Rscript Part1/Q3_Data_Initialization_Model_2_Uniform.R