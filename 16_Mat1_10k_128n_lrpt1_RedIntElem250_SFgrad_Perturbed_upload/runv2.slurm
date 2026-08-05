#!/bin/bash
#SBATCH --job-name=2					 #Name of the job
#SBATCH -o slurmv2prob7.out      #Output file
#SBATCH -e slurmv2prob7.err       #Errors log file
##SBATCH --partition=DELL2     				 #Partition to be submitted to. View the partitions using sinfo command.
#SBATCH --nodes=1               				 #Number of nodes to use
#SBATCH --ntasks-per-node=1   					 #Number of cores to use per node
#SBATCH --nodelist=compute-28
##SBATCH --mem=100M						#memory assigned
#SBATCH --time=9-23:59:00						 #Set max wallclock time
#SBATCH --mail-type=ALL						#reports submission, exit, completion
#SBATCH --mail-user=shendesc@mail.uc.edu			#email user

mpirun -np 1 python Beam2D_10x1_NeoHook_Simp_v2prob7.py
