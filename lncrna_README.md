# Genome Annotation & lncRNA Identification Pipeline

A two-part pipeline for genome annotation and long non-coding RNA (lncRNA) identification in fungal phytopathogens (*Monilinia fructicola* and *Monilinia laxa*).

---

## Biological Context

*Monilinia* species are necrotrophic fungal pathogens causing brown rot disease in stone and pome fruits. As non-model organisms with no dedicated gene prediction model, ab initio annotation relies on *Botrytis cinerea* as the closest available trained species in Augustus. lncRNA identification applies a three-filter coding potential approach adapted from methods validated in fungal systems (Choi et al. 2022).

---

## Pipeline Overview

```
PART 1 — Genome Annotation
  Genome FASTA
      │
      ├─ RepeatModeler + RepeatMasker   → repeat-masked genome
      ├─ tRNAscan-SE                    → tRNA annotation
      ├─ INFERNAL (cmsearch)            → ncRNA annotation
      ├─ Augustus                       → ab initio gene models
      └─ GMAP + PASA                    → transcriptome-guided annotation

PART 2 — lncRNA Identification
  RNA-seq BAM
      │
      ├─ StringTie (-m 200)             → transcript assembly
      ├─ gffcompare                     → novel transcript identification
      ├─ CPC2                           → Filter 1: coding potential
      ├─ CPAT (threshold 0.54)          → Filter 2: coding potential
      ├─ cmscan / Rfam                  → Filter 3: known ncRNA removal
      └─ RNAhybrid / RNAplex / RNAplfold → interaction analysis
```

---

## Dependencies

| Tool | Purpose |
|---|---|
| [RepeatModeler](https://www.repeatmasker.org/RepeatModeler/) | De novo repeat family identification |
| [RepeatMasker](https://www.repeatmasker.org/) | Genome repeat masking |
| [tRNAscan-SE](http://lowelab.ucsc.edu/tRNAscan-SE/) | tRNA gene prediction |
| [INFERNAL](http://eddylab.org/infernal/) | RNA covariance model search |
| [Augustus](https://bioinf.uni-greifswald.de/augustus/) | Ab initio gene prediction |
| [GMAP](http://research-pub.gene.com/gmap/) | Transcriptome-to-genome alignment |
| [PASA](https://github.com/PASApipeline/PASApipeline) | Transcriptome-based annotation |
| [StringTie](https://ccb.jhu.edu/software/stringtie/) | Transcript assembly |
| [gffcompare](https://ccb.jhu.edu/software/stringtie/gffcompare.shtml) | GTF comparison and merging |
| [CPC2](https://cpc2.gao-lab.org/) | Coding potential assessment |
| [CPAT](https://cpat.readthedocs.io/) | Coding potential assessment |
| [Rfam](https://rfam.org/) | Non-coding RNA family database |
| [RNAhybrid](https://bibiserv.cebitec.uni-bielefeld.de/rnahybrid) | miRNA–lncRNA interaction prediction |
| [RNAplex / RNAplfold](https://www.tbi.univie.ac.at/RNA/) | RNA–RNA interactions, secondary structure |

---

## CPAT Threshold

The coding probability cutoff of **0.54** is applied to the `coding_prob` column of CPAT output. Transcripts with `coding_prob < 0.54` are classified as noncoding.

This threshold was adapted from **Choi et al. 2022** (*Genome-wide profiling of long non-coding RNAs of the rice blast fungus Magnaporthe oryzae during infection*), which established 0.54 as appropriate for fungal organisms — substantially lower than the mammalian default of 0.364, reflecting differences in genome composition.

Importantly, the hexamer frequency table and logit model used by CPAT were trained on *Monilinia*-specific coding and noncoding sequences rather than a heterologous reference, improving classification accuracy for this non-model organism.

---

## lncRNA Filter Logic

Candidates must pass all three filters to be retained as putative lncRNAs:

| Filter | Tool | Criterion | Rationale |
|---|---|---|---|
| 1 | CPC2 | Predicted "noncoding" | ORF-based coding potential |
| 2 | CPAT | `coding_prob < 0.54` | Hexamer-based coding potential |
| 3 | Rfam/INFERNAL | No significant hit | Exclude known ncRNA families |

The intersection is computed with `comm`, producing a final candidate list with full provenance.

---

## Notes

- **Augustus species model:** No *Monilinia*-specific model is available in Augustus. *Botrytis cinerea* was selected as the phylogenetically closest trained species.
- **Rfam hit rate:** For non-model fungal organisms, Rfam hit rates are typically low. This is expected and does not indicate a pipeline issue.
- **StringTie `-m 200`:** Enforces a minimum transcript length of 200 bp, consistent with the conventional lncRNA size definition.
- **Interaction analysis:** RNAhybrid, RNAplex, and RNAplfold are run on final lncRNA candidates to predict regulatory interactions with miRNAs and target genes.

---

## Reference

Choi, G., Jeon, J., Lee, H., Zhou, S., & Lee, Y. H. (2022). Genome-wide profiling of long non-coding RNA of the rice blast fungus *Magnaporthe oryzae* during infection. *BMC Genomics*, 23(1), 132. https://doi.org/10.1186/s12864-022-08358-0
