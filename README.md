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

Here is a complete, professionally formatted `README.md` file for your GitHub repository. 

Since your group split the work into **Person A (NLR pipeline - Bash)** and **Person B/C (GH pipeline & Transcriptomics - R)**, I have structured the README to clearly organize both halves of the project. This will look incredibly professional to your professor and any reviewers.

You can copy and paste this directly into a file named `README.md` in your GitHub repository.

***

```markdown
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
```

---

## Prerequisites & Software
To reproduce these analyses, the following software and environments are required:
*   **Command-line:** Conda, HMMER (v3.4), MAFFT (v7.526), trimAl, IQ-TREE (v3.1.4), NCBI Datasets CLI, SeqKit (v2.14.0).
*   **R Environment (v4.0+):** `Biostrings`, `rBLAST`, `dplyr`, `tidyr`, `stringr`, `readxl`.
*   **GUI/Web Tools:** MEGA 12 (for GH phylogenetics), InterProScan (web server), NCBI Batch CD-Search, iTOL.
*   **Data Inputs:** 
    *   *M. indica* Proteome & GFF3 (GCF_011075055.1)
    *   *C. asianum* Proteome & GFF3 (GCA_009806415.1)
    *   Tommy Atkins GH queries (from Jiménez-Maldonado et al., 2024)
    *   Liu et al. (2025) DEG dataset (`12864_2025_11631_MOESM1_ESM.xlsx`)

---

## Workflow Execution

### Part 1: NLR Identification & Phylogeny (Person A)
The NLR pipeline is automated via a Bash script.
1. Ensure the conda environment `nlr` is activated.
2. Place the required `data/mindica.faa`, `data/mindica.gff`, and RefPlantNLR sequences in the `Data` folder.
3. Run the master script:
   ```bash
   chmod +x NLR_master.sh
   ./NLR_master.sh
   ```
   *Note: This script requires manual checkpoints for NCBI Batch CD-Search and RefPlantNLR download.*
4. Outputs: `cand_tiers_cd.tsv` (559 genes reduced to 123 NLR candidates) and `nlr.treefile` (IQ-TREE).

### Part 2: GH Identification & Tree Preparation (Person B/C)
Run the R script to perform BLASTp, parse InterProScan results, remove false positives, and prepare FASTA files for MEGA 12.
1. Open `01_GH_Identification_Pipeline.R` in RStudio.
2. Ensure the raw `M_indica_proteome.faa` and `GH_queries.faa` are in the working directory.
3. Run the script. 
4. **Manual Step:** Import the generated `GH9_tree_input.fasta`, `GH18_tree_input.fasta`, and `GH19_tree_input.fasta` into **MEGA 12**. Align with MUSCLE, trim gaps, and build Maximum-Likelihood trees (Adaptive Bootstrap).
5. Outputs: `Table1_FINAL_with_class.tsv` (111 validated GH candidates).

### Part 3: Pathogen Reciprocal BLAST (Person C)
This script extracts effectors/PCWDEs from the *C. asianum* genome and runs a reciprocal BLASTp.
1. Open `02_Pathogen_Reciprocal_BLAST.R`.
2. Run the script.
3. Outputs: `Pathogen_Virulence_Factors.faa` and `Reciprocal_Best_Hits.tsv`.

### Part 4: Transcriptomic Cross-Referencing (Person C)
This script maps Mango candidates to LOC IDs and overlaps them with the Liu et al. (2025) DEG lists.
1. Open `03_Transcriptomic_Overlap.R`.
2. Ensure the NCBI `feature_table.txt` and `12864_2025_11631_MOESM1_ESM.xlsx` are in the directory.
3. Run the script.
4. Outputs: `Candidates_DEG_GO_overlap_FINAL.tsv` (identifies overlapping candidate loci).

### Part 5: Pipeline Controls (Person C)
To validate the BLASTp pipeline, run `Positive_Negative_Control_FDR.R`.
*   **Positive Control:** Held-out *Arabidopsis* chitinase (Expected: > 0 hits).
*   **Negative Control:** Shuffled *M. indica* sequences (Expected: 0 hits).
*   **Decoy FDR:** Queries vs. reversed proteome (Empirical FDR: 0%).

---

## Key Outputs & Figures
*   **Table 1:** Validated GH defense candidates (GH9, GH18, GH19).
*   **Table 2:** NLR classifications (CNL, TNL, NL).
*   **Figures:** ML Phylogenetic trees for NLRs, GH9, GH18, and GH19.
*   **Transcriptomic Results:** Differentially expressed candidate loci.

## License & Attribution
This project was conducted for academic purposes under LBBBI29. Reference sequences utilized are attributed to their respective NCBI, UniProt, and RefPlantNLR accessions as documented in the manuscript.
```
