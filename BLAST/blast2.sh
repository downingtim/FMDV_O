#!/bin/bash

# Download FMDV serotype O complete genome with full annotation
echo "Downloading FMDV O complete genome with full annotation..."

# Use AY593768 - FMDV O/TAW/97 complete genome (~8kb with all genes annotated)
# This has the complete polyprotein with all structural and non-structural proteins

# Download FASTA sequence
efetch -db nucleotide -id AY593768 -format fasta > AY593768_FMDV_O_complete.fasta

# Download GenBank annotation file
efetch -db nucleotide -id AY593768 -format gb > AY593768_FMDV_O_complete.gb

echo "Complete genome downloaded (AY593768 - FMDV O/TAW/97)"
echo ""

# Also try another well-annotated complete genome as backup
echo "Downloading additional reference: AJ539138 (FMDV O UKG)..."
efetch -db nucleotide -id AJ539138 -format fasta > AJ539138_FMDV_O_UKG.fasta
efetch -db nucleotide -id AJ539138 -format gb > AJ539138_FMDV_O_UKG.gb

echo "Reference genomes downloaded successfully"
echo ""

# Create BLAST database from your query genome
echo "Creating BLAST database from O_SEA_Mya_98_TAI_21_2016..."
makeblastdb -in O_SEA_Mya_98_TAI_21_2016_PROKKA/O_SEA_Mya_98_TAI_21_2016.fna \
            -dbtype nucl \
            -out O_SEA_Mya_98_TAI_21_2016_blastdb \
            -title "O_SEA_Mya_98_TAI_21_2016" \
            -parse_seqids

echo "BLAST database created successfully"
echo ""

# Run BLAST with tabular output for AY593768
echo "Running BLAST: AY593768 complete genome vs O_SEA_Mya_98_TAI_21_2016..."
blastn -query AY593768_FMDV_O_complete.fasta \
       -db O_SEA_Mya_98_TAI_21_2016_blastdb \
       -out AY593768_vs_O_SEA_Mya_98.blast.txt \
       -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovs qcovhsp" \
       -evalue 1e-10 \
       -num_threads 4

echo "BLAST completed successfully"
echo ""

# Display BLAST results
echo "BLAST Results (AY593768):"
echo "========================="
cat AY593768_vs_O_SEA_Mya_98.blast.txt

# Run BLAST for AJ539138 as well
echo ""
echo "Running BLAST: AJ539138 complete genome vs O_SEA_Mya_98_TAI_21_2016..."
blastn -query AJ539138_FMDV_O_UKG.fasta \
       -db O_SEA_Mya_98_TAI_21_2016_blastdb \
       -out AJ539138_vs_O_SEA_Mya_98.blast.txt \
       -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovs qcovhsp" \
       -evalue 1e-10 \
       -num_threads 4

echo ""
echo "BLAST Results (AJ539138):"
echo "========================="
cat AJ539138_vs_O_SEA_Mya_98.blast.txt

# Create a more detailed BLAST output with alignment for primary reference
echo ""
echo "Creating detailed alignment view for AY593768..."
blastn -query AY593768_FMDV_O_complete.fasta \
       -db O_SEA_Mya_98_TAI_21_2016_blastdb \
       -out AY593768_vs_O_SEA_Mya_98.blast.detailed.txt \
       -outfmt "0" \
       -evalue 1e-10 \
       -num_threads 4

echo ""
echo "Results saved to:"
echo "  Primary reference (AY593768 - complete genome):"
echo "    - AY593768_vs_O_SEA_Mya_98.blast.txt (tabular)"
echo "    - AY593768_vs_O_SEA_Mya_98.blast.detailed.txt (with alignments)"
echo "  Secondary reference (AJ539138):"
echo "    - AJ539138_vs_O_SEA_Mya_98.blast.txt (tabular)"
echo ""
echo "Use AY593768 for annotation transfer (complete genome with all genes)"
