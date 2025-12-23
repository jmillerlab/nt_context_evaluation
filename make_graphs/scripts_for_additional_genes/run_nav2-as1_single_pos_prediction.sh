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
for file in ../../pos/nav2-as5_pos*.txt; do
        filename=$(basename "$file") 

        if [[ $filename =~ ^(.*)_pos(.*)\.txt$ ]]; then
                gene="${BASH_REMATCH[1]}"
                position="${BASH_REMATCH[2]}"

		singularity exec ../../SegmentNT_biases_plots.sif \
			python graph_pred_at_position_general.py \
			-i ${file} \
			-o "output_html/pos_html/TEST/position_plots_${gene}_pos_${position}" \
			-n 24 \
			-p ${position} \
			-v \
			-l "exon" "intron" "protein_coding" \
			-g ${gene}

        else
                echo "No match: $filename"
        fi
done


#			-c "5UTR" "3UTR" 
#			-z \
#			-a
