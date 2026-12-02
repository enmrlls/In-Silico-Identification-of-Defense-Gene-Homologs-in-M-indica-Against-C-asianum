# In-Silico-Identification-of-Defense-Gene-Homologs-in-M-indica-Against-C-asianum

# In Silico Identification and Phylogenetic Characterization of Defense Gene Homologs in *Mangifera indica* Against *Colletotrichum asianum*

**Course:** LBBBI29 - Group 4 N27B  
**Authors:** Annika Miruni B. Miralles, Mishael Lucine R. Pagcatipunan, Alexandro Roman C. Villaruel  
**Institution:** De La Salle University Manila

## Project Overview
Mango (*Mangifera indica*) anthracnose, caused by the fungal pathogen *Colletotrichum asianum*, significantly impacts crop quality and yield. This project utilizes a purely *in silico* approach to identify, classify, and phylogenetically characterize candidate defense genes in the *M. indica* genome (GCF_011075055.1). 

The pipeline identifies **Nucleotide-Binding Leucine-Rich Repeats (NLRs)** and **Glycoside Hydrolases (GH9, GH18, GH19)**. It also includes a reciprocal BLASTp against *C. asianum* virulence factors and a cross-species transcriptomic overlap analysis using a *C. siamense* dataset to validate differential expression.

---

## Repository Structure

```text
├── NLR_Pipeline/
│   ├── NLR_master.sh                  # Bash script for NLR identification & phylogeny
│   ├── nlr_parse.py                   # Python script for motif parsing
│   └── ...
├── GH_Pipeline/
│   ├── 01_GH_Identification_Pipeline.R # BLAST, InterProScan parsing, MEGA prep
│   ├── 02_Pathogen_Reciprocal_BLAST.R  # C. asianum virulence factor BLAST
│   ├── 03_Transcriptomic_Overlap.R     # DEG mapping & GO overlap
│   ├── Positive_Negative_Control_FDR.R # BLASTp pipeline controls
│   └── ...
├── Data/                              # Place raw input files here (FASTA, GFF, Excel)
├── Results/                           # Output tables and figures
└── README.md
