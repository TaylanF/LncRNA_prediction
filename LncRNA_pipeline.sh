#!/bin/bash
# =========================================================
# Genome Annotation & lncRNA Identification Pipeline
# =========================================================
# Organism: Monilinia fructicola / Monilinia laxa (fungal phytopathogens)
# Note: No trained Augustus model exists for Monilinia spp.
#       Botrytis cinerea is used as the closest available relative.
#
# Pipeline overview:
#   PART 1 — Genome Annotation
#     1. Repeat identification (RepeatModeler + RepeatMasker)
#     2. tRNA prediction (tRNAscan-SE)
#     3. ncRNA prediction (INFERNAL / cmsearch)
#     4. Ab initio gene prediction (Augustus)
#     5. Transcriptome-based annotation (GMAP + PASA)
#
#   PART 2 — lncRNA Identification
#     1. Transcript assembly (StringTie)
#     2. Merge & compare to reference (gffcompare)
#     3. Filter 1: coding potential — CPC2
#     4. Filter 2: coding potential — CPAT (threshold 0.54, Choi et al. 2022)
#     5. Filter 3: known ncRNA families — Rfam/INFERNAL
#     6. Interaction analysis (RNAhybrid, RNAplex, RNAplfold)

set -euo pipefail

# =========================================================
# PATHS — update these before running
# =========================================================
GENOME="genome.fa"
TRANSCRIPTOME="transcriptome.fa"
INPUT_BAM="input.bam"
REF_GTF="ref.gtf"
RFAM_CM="Rfam.cm"
RFAM_CLANIN="Rfam.clanin"

CPAT_HEXAMER="hexamer.tsv"
CPAT_LOGIT="logit.RData"
CODING_FA="coding.fa"
NONCODING_FA="noncoding.fa"

REPEAT_DIR="annotation/repeats"
TRNA_DIR="annotation/tRNA"
NCRNA_DIR="annotation/ncRNA"
AUGUSTUS_DIR="annotation/augustus"
PASA_DIR="annotation/pasa"
LNCRNA_DIR="lncrna"

mkdir -p "$REPEAT_DIR" "$TRNA_DIR" "$NCRNA_DIR" "$AUGUSTUS_DIR" "$PASA_DIR" "$LNCRNA_DIR"

echo "=== Pipeline started: $(date) ==="

# =========================================================
# PART 1 — GENOME ANNOTATION
# =========================================================

# ---------------------------------------------------------
# Step 1: Repeat identification
# ---------------------------------------------------------
echo "[REPEAT] Building RepeatModeler database..."
/path/to/RepeatModeler/BuildDatabase \
  -name Genome \
  -engine ncbi \
  "$GENOME"

echo "[REPEAT] Running RepeatModeler..."
RepeatModeler \
  -engine ncbi \
  -pa 4 \
  -database Genome

echo "[REPEAT] Running RepeatMasker..."
RepeatMasker \
  -engine crossmatch \
  -lib Genome-families.fa \
  -pa 4 \
  -nois \
  -dir "$REPEAT_DIR" \
  "$GENOME"

# ---------------------------------------------------------
# Step 2: tRNA prediction
# ---------------------------------------------------------
echo "[tRNA] Running tRNAscan-SE..."
tRNAscan-SE \
  -o "$TRNA_DIR/trnascan.results" \
  "$GENOME"

# ---------------------------------------------------------
# Step 3: Non-coding RNA prediction (INFERNAL)
# ---------------------------------------------------------
echo "[ncRNA] Running cmsearch (INFERNAL)..."
cmsearch \
  --tblout "$NCRNA_DIR/output.tblout" \
  --cut_ga \
  "$RFAM_CM" \
  "$GENOME"

# ---------------------------------------------------------
# Step 4: Ab initio gene prediction (Augustus)
# ---------------------------------------------------------
# No trained model for Monilinia spp. — Botrytis cinerea used as proxy.
echo "[AUGUSTUS] Running Augustus..."
export AUGUSTUS_CONFIG_PATH=/path/to/augustus/config

augustus \
  --strand=both \
  --species=botrytis_cinerea \
  "$GENOME" \
  > "$AUGUSTUS_DIR/genome.gtf"

# ---------------------------------------------------------
# Step 5: Transcriptome-based annotation (GMAP + PASA)
# ---------------------------------------------------------
echo "[PASA] Running GMAP alignment..."
/path/to/gmap/src/gmap \
  "$GENOME" \
  "$TRANSCRIPTOME" \
  -2 \
  > "$PASA_DIR/gmap_alignment.gff3"

echo "[PASA] Launching PASA..."
perl /path/to/PASA/Launch_PASA.pl \
  -c Align.config \
  -C -R \
  -g "$GENOME" \
  -t "$TRANSCRIPTOME" \
  -T -u "$TRANSCRIPTOME" \
  --USE_GMAP

echo "=== Genome annotation complete: $(date) ==="

# =========================================================
# PART 2 — lncRNA IDENTIFICATION
# =========================================================

# ---------------------------------------------------------
# Step 1: Transcript assembly with StringTie
# ---------------------------------------------------------
# -m 200: minimum transcript length (lncRNA size filter)
echo "[lncRNA] Assembling transcripts with StringTie..."
stringtie \
  -p 16 \
  -G "$REF_GTF" \
  -m 200 \
  -o "$LNCRNA_DIR/assembly.gtf" \
  "$INPUT_BAM"

# ---------------------------------------------------------
# Step 2: Merge & compare to reference annotation
# ---------------------------------------------------------
echo "[lncRNA] Running gffcompare..."
gffcompare \
  -r "$REF_GTF" \
  "$LNCRNA_DIR/assembly.gtf" \
  -o "$LNCRNA_DIR/merged"

# Extract novel transcripts (class codes u=intergenic, x=antisense, i=intronic)
awk '$3=="transcript"' "$LNCRNA_DIR/merged.annotated.gtf" \
  | grep -E 'class_code "u"|class_code "x"|class_code "i"' \
  > "$LNCRNA_DIR/novel_transcripts.gtf"

# ---------------------------------------------------------
# Step 3: Filter 1 — CPC2
# ---------------------------------------------------------
echo "[lncRNA] Running CPC2..."
python /path/to/CPC2.py \
  -i "$LNCRNA_DIR/candidates.fa" \
  -o "$LNCRNA_DIR/cpc2_output.tsv"

awk '$8 == "noncoding" {print $1}' "$LNCRNA_DIR/cpc2_output.tsv" \
  > "$LNCRNA_DIR/cpc2_noncoding_ids.txt"

echo "[lncRNA] CPC2 noncoding candidates: $(wc -l < "$LNCRNA_DIR/cpc2_noncoding_ids.txt")"

# ---------------------------------------------------------
# Step 4: Filter 2 — CPAT
# ---------------------------------------------------------
# Hexamer table and logit model built from this genome (not a heterologous ref).
# Threshold 0.54: coding_prob < 0.54 → noncoding
# Reference: Choi et al. 2022, BMC Genomics 23(1):132
echo "[lncRNA] Building CPAT hexamer table..."
make_hexamer_tab.py \
  -c "$CODING_FA" \
  -n "$NONCODING_FA" \
  > "$CPAT_HEXAMER"

echo "[lncRNA] Building CPAT logit model..."
make_logitModel.py \
  -c "$CODING_FA" \
  -n "$NONCODING_FA" \
  -x "$CPAT_HEXAMER" \
  -o "$LNCRNA_DIR/logit.RData"

echo "[lncRNA] Running CPAT assessment..."
cpat.py \
  -g "$LNCRNA_DIR/candidates.fa" \
  -d "$CPAT_LOGIT" \
  -x "$CPAT_HEXAMER" \
  -o "$LNCRNA_DIR/cpat_output.tsv"

awk -F'\t' 'NR>1 && $10 < 0.54 {print $1}' "$LNCRNA_DIR/cpat_output.tsv" \
  > "$LNCRNA_DIR/cpat_noncoding_ids.txt"

echo "[lncRNA] CPAT noncoding candidates: $(wc -l < "$LNCRNA_DIR/cpat_noncoding_ids.txt")"

# ---------------------------------------------------------
# Step 5: Filter 3 — Rfam/INFERNAL
# ---------------------------------------------------------
# Removes known ncRNA families; retains putative lncRNAs
echo "[lncRNA] Running cmscan against Rfam..."
cmscan \
  --rfam \
  --cut_ga \
  --nohmmonly \
  --tblout "$LNCRNA_DIR/rfam_output.tblout" \
  --fmt 2 \
  --clanin "$RFAM_CLANIN" \
  "$RFAM_CM" \
  "$LNCRNA_DIR/candidates.fa" \
  > "$LNCRNA_DIR/rfam_output.cmscan"

grep -v "^#" "$LNCRNA_DIR/rfam_output.tblout" \
  | awk '{print $4}' \
  | sort -u \
  > "$LNCRNA_DIR/rfam_hits.txt"

echo "[lncRNA] Rfam hits to exclude: $(wc -l < "$LNCRNA_DIR/rfam_hits.txt")"

# ---------------------------------------------------------
# Step 6: Intersect all three filters → final lncRNA candidates
# ---------------------------------------------------------
echo "[lncRNA] Intersecting filters..."
comm -12 \
  <(sort "$LNCRNA_DIR/cpc2_noncoding_ids.txt") \
  <(sort "$LNCRNA_DIR/cpat_noncoding_ids.txt") \
  | comm -23 - \
  <(sort "$LNCRNA_DIR/rfam_hits.txt") \
  > "$LNCRNA_DIR/final_lncrna_ids.txt"

echo "[lncRNA] Final lncRNA candidates: $(wc -l < "$LNCRNA_DIR/final_lncrna_ids.txt")"

# ---------------------------------------------------------
# Step 7: Interaction analysis
# ---------------------------------------------------------
echo "[INTERACTION] Running RNAhybrid..."
RNAhybrid \
  -v 4 \
  -e -25 \
  -p 0.05 \
  -d 8 \
  -t noncoding \
  -q miRNA.fa \
  > "$LNCRNA_DIR/rnahybrid_output.txt"

echo "[INTERACTION] Running RNAplex..."
RNAplex \
  input.genome \
  input.lncrna \
  1e-60 \
  > "$LNCRNA_DIR/rnaplex_output.txt"

echo "[INTERACTION] Running RNAplfold..."
RNAplfold < "$LNCRNA_DIR/candidates.fa"

echo "=== Pipeline finished: $(date) ==="