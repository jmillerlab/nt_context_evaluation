#!/bin/bash
#SBATCH --time=00:35:00				# Time limit for the job (REQUIRED).
#SBATCH --job-name=validation_genes_fml		# Job name
#SBATCH --ntasks=1				# Number of cores for the job. Same as SBATCH -n 1
#SBATCH --mem=10G				# Total memory requested
#SBATCH --partition=normal			# Partition/queue to run the job in. (REQUIRED)
#SBATCH -e slurm-%j.err				# Error file for this job.
#SBATCH -o slurm-%j.out				# Output file for this job.
#SBATCH -A cca_mteb223_uksr			# Project allocation account name (REQUIRED)

#for file in ../../pos/*_pos*.txt; do
for file in output_html/pos_html/TEST/position_plots_*_pos_*_interval_*_data_for_boxplots.tsv; do
        filename=$(basename "$file") 


	if [[ $filename =~ ^position_plots_(.*)_pos_(.*)_(.*)_interval_(.*)_data_for_boxplots\.tsv$ ]]; then
                gene="${BASH_REMATCH[1]}"
                position="${BASH_REMATCH[2]}"
                feature="${BASH_REMATCH[3]}"
                interval="${BASH_REMATCH[4]}"

		singularity exec ../../SegmentNT_biases_plots.sif \
			python graph_interval_boxplots.py \
			-i ${file} \
			-o "output_html/pos_html/stats_output/position_plots_${gene}_pos_${position}_${feature}" \
			-n ${interval} \
			-x 200 

        else
                echo "No match: $filename"
        fi
done


#			-z \
#			-a
