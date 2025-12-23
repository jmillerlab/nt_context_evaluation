#!/bin/bash
#SBATCH --time=00:15:00				# Time limit for the job (REQUIRED).
#SBATCH --job-name=validation_genes_fml		# Job name
#SBATCH --ntasks=1				# Number of cores for the job. Same as SBATCH -n 1
#SBATCH --mem=10G				# Total memory requested
#SBATCH --partition=normal			# Partition/queue to run the job in. (REQUIRED)
#SBATCH -e slurm-%j.err				# Error file for this job.
#SBATCH -o slurm-%j.out				# Output file for this job.
#SBATCH -A cca_mteb223_uksr			# Project allocation account name (REQUIRED)

declare -A gene_pos

gene_pos["dpm2"]="1458 1506 2430 2856 606"
gene_pos["ecm1"]="1747 3450 4714 5470 90"
gene_pos["linc00207"]="2154 257 2861 318 6"
gene_pos["nav2-as5"]="1613 1742 1743 2 4539"
gene_pos["wfdc5"]="1090 1249 551 5547 5649"

for gene in "dpm2" "ecm1" "linc00207" "nav2-as5" "wfdc5"; do
	singularity exec ../../SegmentNT_biases_plots.sif \
		python graph_different_contexts_general.py \
		-i ../../first_middle_last/first_middle_last_${gene}_nt_output_4096.txt \
		-e ../../genes_gtf.txt \
		-o output_html/first_middle_last_html/${gene}_first_middle_last_graph_INTERVAL_6_TEST \
		-g ${gene} \
		-p ${gene_pos["$gene"]} \
		-s \
		-v
done

#		-z \
