# Avocado-genomics
Code associated with Minciencias grant 923 from 2023 "Establishment of a genomic sequencing model and integration of omics data in Colombian accessions" and the manuscript "Unveiling the Genomic Landscape of Divergence in Colombian Avocados through two de novo Reference Genomes for Andean Lineages"

# Comparative Genomics Analysis Pipelines

A collection of Bash pipelines for genome assembly, annotation, RNA-seq quality control, phylogenomics, orthology inference, and molecular evolution analyses.

These workflows were developed to support comparative genomics studies using long-read genome assemblies, transcriptomic data, and evolutionary analyses across multiple avocado genomes.

---

## Repository Contents

```text
.
├── Assembly.sh
├── Annotation.sh
├── QC_RNASeq.sh
├── Phylo.sh
├── dNdS.sh
└── README.md
```

---

## Workflow Overview

The repository includes five main pipelines:

| Script | Purpose |
|----------|----------|
| `Assembly.sh` | Genome assembly and assembly quality assessment |
| `Annotation.sh` | Structural and functional genome annotation |
| `QC_RNASeq.sh` | RNA-seq quality control and preprocessing |
| `Phylo.sh` | Orthology inference and phylogenomic analyses |
| `dNdS.sh` | Positive selection and molecular evolution analyses |

---

# 1. Genome Assembly

## Description

`Assembly.sh` performs de novo genome assembly from long-read sequencing data and evaluates assembly quality.

### Typical Software

- HiFiasm
- Longstich
- RagTag
- BUSCO
- QUAST

### Input

- PacBio HiFi reads (`FASTQ`)

### Output

- Genome assembly (`FASTA`)
- Assembly statistics
- BUSCO completeness reports
- Quality assessment reports

---

# 2. Genome Annotation

## Description

`Annotation.sh` performs structural and functional genome annotation using transcriptomic and homology-based evidence.

### Typical Software

- RepeatModeler
- RepeatMasker
- BRAKER3
- AUGUSTUS
- GeneMark
- tRNAscan-SE
- barrnap


### Input

- Genome assembly
- RNA-seq reads
- Protein evidence from uniprot and Hass reference

### Output

- Gene models (`GFF3`)
- Protein sequences
- Transcript sequences
- Functional annotations
- Gene Ontology (GO) terms

---

# 3. RNA-seq Quality Control

## Description

`QC_RNASeq.sh` performs RNA-seq data preprocessing and quality assessment prior to downstream analyses.

### Typical Software

- FastQC
- fastp
- MultiQC
- SAMtools

### Input

- Paired-end RNA-seq FASTQ files

### Output

- Quality reports
- Filtered reads
- Trimmed reads
- MultiQC summary report

---

# 4. Phylogenomics and Orthology Inference

## Description

`Phylo.sh` identifies orthologous genes among species and reconstructs phylogenetic relationships.

### Typical Software

- OrthoFinder
- MAFFT
- MUSCLE
- IQ-TREE
- FastTree

### Input

- Protein FASTA files from multiple species

### Output

- Orthogroups
- Single-copy orthologs
- Multiple sequence alignments
- Species phylogenetic tree


---

# 5. Positive Selection Analysis

## Description

`dNdS.sh` is a custom script to estimate rates of molecular evolution and identifies genes under positive selection using orthologous coding sequences.

### Typical Software

- PAL2NAL
- PAML (codeml)
- HyPhy
- KaKs_Calculator

### Input

- Coding sequences (CDS)
- Orthologous genes
- Species phylogeny

### Output

- Codon alignments
- dN/dS estimates
- Selection statistics
- Candidate positively selected genes

---

# Requirements

The pipelines are intended for Linux-based systems and high-performance computing (HPC) environments.

## General Dependencies

- Bash ≥ 4.0
- GNU Parallel
- Python ≥ 3.8
- SAMtools
- BEDTools
- SeqKit

Additional software requirements depend on the specific workflow being executed.

---

---

# Reproducibility

To ensure reproducibility, we recommend:

- Recording all software versions.
- Using Conda environments or containers.
- Storing configuration files together with analysis outputs.
- Versioning reference databases used for annotation and phylogenomic analyses.

---

# Citation

If you use these pipelines in your research, please cite the original software packages employed in each workflow, and the published paper

---

# License

This project is distributed under the MIT License.

---

# Author

**Valeria Velásquez-Zapata**

Computational Genomics and Evolutionary Biology

For questions, bug reports, or feature requests, please open a GitHub issue.
