#!/usr/bin/env bash
# =====================================================================
# MASTER NLR IDENTIFICATION + NB-ARC PHYLOGENY PIPELINE
# M. indica (GCF_011075055.1), Group 4 N27B / LBBBI29
#
# Run from Terminal with:
#   chmod +x ~/capstone/personA_NLR_master.sh
#   ~/capstone/personA_NLR_master.sh
# =====================================================================

set -o pipefail

# Load conda for non-interactive bash, then activate the project environment.
CONDA_BASE="/opt/homebrew/Caskroom/miniconda/base"
if [[ -f "$CONDA_BASE/etc/profile.d/conda.sh" ]]; then
  source "$CONDA_BASE/etc/profile.d/conda.sh"
else
  echo "ERROR: conda.sh not found at $CONDA_BASE/etc/profile.d/conda.sh"
  exit 1
fi
conda activate nlr || { echo "ERROR: could not activate conda environment 'nlr'"; exit 1; }

mkdir -p "$HOME/capstone"
cd "$HOME/capstone"
export THREADS="$(sysctl -n hw.ncpu)"
echo "Using $THREADS CPU threads."



# ---------------------------------------------------------------------
# STEP 0 - ONE-TIME SETUP (conda + environment)
# ---------------------------------------------------------------------

hmmscan -h | head -3
mafft --version
iqtree3 --version        # NOTE: IQ-TREE 3 binary is "iqtree3" (iqtree2 not found)
datasets --version
seqkit version
# RESULT: HMMER 3.4 (Aug 2023) | MAFFT v7.526 (2024/Apr/26) | IQ-TREE 3.1.4
#         (MacOS Intel 64-bit build, runs via Rosetta) | datasets 18.41.1 | seqkit v2.14.0

# ---------------------------------------------------------------------
# STEP 1 - PROJECT FOLDERS
# ---------------------------------------------------------------------
mkdir -p nlr/{data,hmm,hits,align,tree,logs} && cd nlr
echo "Project directory: $PWD"


# ---------------------------------------------------------------------
# STEP 2 - HOST PROTEOME + GFF3 (M. indica, GCF_011075055.1)
# ---------------------------------------------------------------------
datasets download genome accession GCF_011075055.1 --include protein,gff3 --filename data/mindica.zip
unzip -o data/mindica.zip -d data/mindica
cp data/mindica/ncbi_dataset/data/GCF_011075055.1/protein.faa data/mindica.faa
cp data/mindica/ncbi_dataset/data/GCF_011075055.1/genomic.gff data/mindica.gff
seqkit stats data/mindica.faa
# RESULT: 52,078 protein sequences (NCBI file includes all isoforms), 26,105,808 aa

grep -oE '"name":"(cultivar|isolate|strain)","value":"[^"]*"' data/mindica/ncbi_dataset/data/assembly_data_report.jsonl
# RESULT: cultivar = Alphonso

# ---------------------------------------------------------------------
# STEP 3 - PFAM HMMs (NB-ARC, LRR, TIR, CC, RPW8)
# ---------------------------------------------------------------------
# PF00931 NB-ARC | PF00560 LRR_1 | PF13855 LRR_8 | PF01582 TIR | PF13676 TIR_2
# PF18052 Rx_N (CC-type) | PF05659 RPW8
for P in PF00931 PF00560 PF13855 PF01582 PF13676 PF18052 PF05659; do
  curl -L "https://www.ebi.ac.uk/interpro/api/entry/pfam/${P}?annotation=hmm" -o hmm/${P}.hmm.gz
  gunzip -f hmm/${P}.hmm.gz
done
head -n 5 hmm/PF00931.hmm
grep -H "^NAME" hmm/*.hmm
# RESULT: NB-ARC (PF00931.30, model length 152), LRR_1, LRR_8, TIR, TIR_2, Rx_N, RPW8
grep -c "^GA" hmm/*.hmm            # RESULT: 1 for every file (GA thresholds present)

cat hmm/PF*.hmm > hmm/nlr_domains.hmm
hmmpress -f hmm/nlr_domains.hmm
# RESULT: pressed 7 HMMs


# ---------------------------------------------------------------------
# STEP 4 - DOMAIN SCAN OF THE WHOLE PROTEOME (Pfam GA thresholds)
# ---------------------------------------------------------------------
hmmscan --cut_ga --cpu $THREADS --domtblout hits/mindica.domtblout \
        hmm/nlr_domains.hmm data/mindica.faa > logs/hmmscan_mindica.log

grep -vc "^#" hits/mindica.domtblout
grep -v "^#" hits/mindica.domtblout | awk '{print $1}' | sort | uniq -c
# RESULT: 10,915 domain hits | LRR_1 6231 | LRR_8 1370 | NB-ARC 1829 | RPW8 16 |
#         Rx_N 1018 | TIR 232 | TIR_2 219
awk '!/^#/ && $1=="NB-ARC"{print $4}' hits/mindica.domtblout | sort -u | wc -l
# RESULT: 1,815 unique NB-ARC proteins


# ---------------------------------------------------------------------
# STEP 5 - PARSER: classify NLRs, check motifs, extract NB-ARC, add GFF3 coords
# ---------------------------------------------------------------------
cat > nlr_parse.py <<'PY_PARSE'
import sys, re, collections
from Bio import SeqIO

faa, domtbl, out = sys.argv[1], sys.argv[2], sys.argv[3]
gff = sys.argv[4] if len(sys.argv) > 4 else None

ROLE = {"NB-ARC": "NBARC", "LRR_1": "LRR", "LRR_8": "LRR",
        "TIR": "TIR", "TIR_2": "TIR", "Rx_N": "CC", "RPW8": "RPW8"}

MOTIFS = {
    "Ploop":   r"G[A-Z]{1,4}GK[ST]",
    "kinase2": r"[LIVMF]{2,4}D[DE]V",
    "GLPL":    r"GL[PA]L",
    "MHD":     r"[MIL]HD",
}

def ordered_motifs(region):
    """Motifs must occur in order: P-loop -> kinase-2 -> GLPL -> MHD."""
    out = {k: False for k in MOTIFS}
    pos = 0
    for k in ("Ploop", "kinase2", "GLPL", "MHD"):
        m = re.compile(MOTIFS[k]).search(region, pos)
        if not m:
            break
        out[k] = True
        pos = m.end()
    return out

seqs = {r.id: r for r in SeqIO.parse(faa, "fasta")}
doms = collections.defaultdict(list)
for line in open(domtbl):
    if line.startswith("#"):
        continue
    f = line.split()
    model, prot = f[0], f[3]
    if model not in ROLE:
        continue
    doms[prot].append((int(f[19]), int(f[20]), ROLE[model], float(f[11])))

coords = {}
if gff:
    tmp = collections.defaultdict(lambda: [None, 10**12, 0, None, None])
    for l in open(gff):
        if l.startswith("#"): continue
        p = l.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] != "CDS": continue
        a = dict(x.split("=", 1) for x in p[8].split(";") if "=" in x)
        pid = a.get("protein_id")
        if not pid: continue
        t = tmp[pid]
        t[0], t[3], t[4] = p[0], p[6], a.get("gene", "")
        t[1], t[2] = min(t[1], int(p[3])), max(t[2], int(p[4]))
    coords = tmp

rows, nb_records = [], []
for prot, d in doms.items():
    d.sort()
    roles = {x[2] for x in d}
    if "NBARC" not in roles:
        continue
    s, e = [(a, b) for a, b, r, _ in d if r == "NBARC"][0]
    seq = str(seqs[prot].seq)
    region = seq[max(0, s - 1 - 40): e + 200]
    hits = ordered_motifs(region)
    n_term = "T" if "TIR" in roles else "C" if "CC" in roles else "R" if "RPW8" in roles else ""
    cls = n_term + ("NL" if "LRR" in roles else "N")
    arch = "-".join(r for _, _, r, _ in d)
    c = coords.get(prot, [None, None, None, None, None])
    rows.append([prot, len(seq), cls, arch, s, e,
                 *(int(hits[k]) for k in MOTIFS),
                 int(all(hits.values())),
                 c[0], c[1] if c[1] != 10**12 else None, c[2], c[3], c[4]])
    nb_records.append((prot, seq[s - 1:e]))

hdr = ["protein", "length", "class", "architecture", "NBARC_start", "NBARC_end",
       *MOTIFS.keys(), "all_motifs", "seqid", "start", "end", "strand", "gene"]
with open(out + ".tsv", "w") as fh:
    fh.write("\t".join(hdr) + "\n")
    for r in rows:
        fh.write("\t".join("" if x is None else str(x) for x in r) + "\n")
with open(out + ".nbarc.faa", "w") as fh:
    for pid, s in nb_records:
        fh.write(f">{pid}\n{s}\n")
print(f"{len(rows)} NB-ARC proteins written to {out}.tsv")
PY_PARSE

python nlr_parse.py data/mindica.faa hits/mindica.domtblout hits/cand data/mindica.gff
awk -F'\t' 'NR>1{print NF}' hits/cand.tsv | sort | uniq -c      # sanity: every row has 16 fields
tail -n +2 hits/cand.tsv | cut -f3 | sort | uniq -c | sort -rn   # class counts (proteins)
awk -F'\t' 'NR>1{p+=$7;k+=$8;g+=$9;m+=$10;a+=$11}END{print "Ploop",p,"kinase2",k,"GLPL",g,"MHD",m,"all4",a}' hits/cand.tsv
# RESULT: 1,815 NB-ARC proteins; all rows 16 columns
# RESULT (proteins): CN 913 | N 597 | TN 104 | CNL 78 | NL 66 | TNL 41 | RN 16
# RESULT (motifs, proteins): Ploop 1780 | kinase2 1017 | GLPL 692 | MHD 572 | all4 572


# ---------------------------------------------------------------------
# STEP 6 - COLLAPSE ISOFORMS: one protein per gene
#          (prefer isoform with LRR, then all 4 motifs, then longest)
# ---------------------------------------------------------------------
cat > collapse.py <<'PY_COLLAPSE'
import pandas as pd
df = pd.read_csv("hits/cand.tsv", sep="\t", keep_default_na=False)
df["gene"] = df["gene"].replace("", pd.NA).fillna(df["protein"])
df["has_LRR"] = df["class"].str.endswith("NL").astype(int)
# keep one isoform per gene: prefer LRR, then all motifs, then longest
df = df.sort_values(["has_LRR", "all_motifs", "length"], ascending=False)
g = df.drop_duplicates("gene").copy()
g.to_csv("hits/cand_per_gene.tsv", sep="\t", index=False)
print("proteins:", len(df), " genes:", len(g))
print(g["class"].value_counts().to_string())
print("genes with LRR:", int(g.has_LRR.sum()))
print("genes with all 4 motifs:", int(g.all_motifs.sum()))
print("genes with LRR + all 4 motifs:", int(((g.has_LRR == 1) & (g.all_motifs == 1)).sum()))
print(g["length"].describe().round(0).to_string())
PY_COLLAPSE
python collapse.py
# RESULT: 1,815 proteins -> 559 genes
# RESULT (genes): N 215 | CN 178 | TN 77 | NL 45 | TNL 19 | CNL 16 | RN 9
# RESULT: 80 genes with Pfam LRR | 142 with all 4 motifs | 28 with Pfam LRR + all 4 motifs
# RESULT: protein length median 963 aa (range 142-4211)


# ---------------------------------------------------------------------
# STEP 7 - FIRST TIERING (HMMER/Pfam evidence only) + export ID lists
# ---------------------------------------------------------------------
python - <<'PY_TIER'
import pandas as pd
g = pd.read_csv("hits/cand_per_gene.tsv", sep="\t")
def tier(r):
    if r.all_motifs == 1 and r.has_LRR == 1: return "NLR candidate (LRR + 4 motifs)"
    if r.all_motifs == 1: return "Complete NBS, no LRR detected"
    if r.has_LRR == 1: return "LRR, incomplete motifs"
    return "Partial NBS"
g["tier"] = g.apply(tier, axis=1)
g.to_csv("hits/cand_tiers.tsv", sep="\t", index=False)
print(g["tier"].value_counts().to_string())
g[(g.all_motifs == 1) | (g.has_LRR == 1)]["protein"].to_csv("hits/cd_ids.txt", index=False, header=False)
g[g.all_motifs == 1]["protein"].to_csv("hits/tree_ids.txt", index=False, header=False)
PY_TIER
# RESULT: Partial NBS 365 | Complete NBS no LRR 114 | LRR incomplete motifs 52 | NLR candidate 28

seqkit grep -f hits/cd_ids.txt data/mindica.faa > hits/cand.faa
grep -c ">" hits/cand.faa
# RESULT: 194 sequences (114 + 52 + 28) sent to CD-Search


# ---------------------------------------------------------------------
# STEP 8 - [MANUAL] NCBI BATCH CD-SEARCH (domain validation)
# ---------------------------------------------------------------------
# Browser: NCBI Batch CD-Search -> upload ~/capstone/nlr/hits/cand.faa
#   Database: CDD (full)    E-value: 0.001    Result mode: Standard
# Download the table (hitdata.txt), then:
if [[ ! -s hits/cdsearch.txt ]]; then
  echo
  echo "MANUAL CHECKPOINT 1: Upload hits/cand.faa to NCBI Batch CD-Search."
  echo "Use CDD (full), E-value 0.001, Standard result mode."
  echo "Download the tabular result as hitdata.txt."
  read -r -p "Press Enter when hitdata.txt is in ~/Downloads (or Ctrl-C to stop)... "
  if [[ -s "$HOME/Downloads/hitdata.txt" ]]; then
    mv "$HOME/Downloads/hitdata.txt" hits/cdsearch.txt
  else
    echo "ERROR: ~/Downloads/hitdata.txt not found. Save the CD-Search table as hits/cdsearch.txt and rerun."
    exit 1
  fi
fi
# RESULT: 194 queries returned. LRR evidence came mostly from NLR-type LRR models
#   (LRR_RPS2 pfam23247, LRR_14 pfam23598, LRR_R13L1-DRL21 pfam25019) that were NOT in
#   our HMMER set (only LRR_1, LRR_8). TIR-type NLRs often show their NB-ARC region
#   as the large model PLN03210 instead of pfam00931.

# ---------------------------------------------------------------------
# STEP 9 - MERGE CD-SEARCH LRR EVIDENCE INTO THE TIERS
#          (LRR counted if Pfam LRR OR CD-Search LRR-specific model,
#           and the CD hit must lie C-terminal to the NB-ARC hit)
# ---------------------------------------------------------------------
cat > cd_merge.py <<'PY_MERGE'
import re, sys, pandas as pd

cd_file = sys.argv[1] if len(sys.argv) > 1 else "hits/cdsearch.txt"
tiers_file = sys.argv[2] if len(sys.argv) > 2 else "hits/cand_tiers.tsv"
out_file = sys.argv[3] if len(sys.argv) > 3 else "hits/cand_tiers_cd.tsv"

# LRR-specific CDD/Pfam models seen in the results (NLR-type LRRs + generic LRRs)
STRONG = {"pfam23247", "pfam23598", "pfam25019", "pfam13855", "pfam23286",
          "cd00116", "pfam12799", "pfam00560", "cd21340"}
GENERIC = {"COG4886"}          # generic 'leucine-rich repeat protein' COG

rows = []
for l in open(cd_file):
    if l.startswith("#") or l.startswith("Query") or not l.strip():
        continue
    f = l.rstrip("\n").split("\t")
    m = re.search(r">(\S+)", f[0])
    if not m or f[1] == "superfamily":
        continue
    rows.append((m.group(1), int(f[3]), int(f[4]), f[7]))
cd = pd.DataFrame(rows, columns=["protein", "start", "end", "acc"])

g = pd.read_csv(tiers_file, sep="\t")

def flags(r):
    h = cd[cd.protein == r.protein]
    down = h[h.start >= r.NBARC_end - 30]          # C-terminal to the NB-ARC hit
    return pd.Series({"in_cdsearch": len(h) > 0,
                      "cd_LRR_specific": down.acc.isin(STRONG).any(),
                      "cd_LRR_generic_only": down.acc.isin(GENERIC).any() and not down.acc.isin(STRONG).any()})
g = pd.concat([g, g.apply(flags, axis=1)], axis=1)

# Final LRR call: Pfam LRR (HMMER) OR CD-Search LRR-specific model
g["LRR_final"] = (g.has_LRR == 1) | g.cd_LRR_specific

def tier(r):
    if r.all_motifs == 1 and r.LRR_final: return "NLR candidate (LRR + 4 motifs)"
    if r.all_motifs == 1: return "Complete NBS, no LRR detected"
    if r.LRR_final: return "LRR, incomplete motifs"
    return "Partial NBS"
g["tier_final"] = g.apply(tier, axis=1)
g.to_csv(out_file, sep="\t", index=False)

print("--- CD-Search LRR evidence by earlier tier (only genes sent to CD-Search) ---")
sub = g[g.in_cdsearch]
print(pd.crosstab(sub.tier, [sub.cd_LRR_specific]).to_string())
print("generic-LRR-only (COG4886, no specific LRR model):", int(sub.cd_LRR_generic_only.sum()))
print("\n--- Final tiers ---")
print(g.tier_final.value_counts().to_string())
PY_MERGE

python cd_merge.py hits/cdsearch.txt hits/cand_tiers.tsv hits/cand_tiers_cd.tsv
# RESULT (CD-Search found an LRR-specific model): "Complete NBS, no LRR" 95/114 |
#   "LRR, incomplete motifs" 47/52 | "NLR candidate" 28/28 | 15 genes generic COG4886 only
# RESULT (FINAL TIERS, 559 genes): NLR candidate (LRR + 4 motifs) 123 |
#   LRR, incomplete motifs 52 | Complete NBS, no LRR detected 19 | Partial NBS 365


# ---------------------------------------------------------------------
# STEP 10 - CANDIDATE BREAKDOWN + TREE INPUT
# ---------------------------------------------------------------------
python - <<'PY_TYPES'
import pandas as pd
g = pd.read_csv("hits/cand_tiers_cd.tsv", sep="\t")
c = g[g.tier_final.str.startswith("NLR")].copy()
c["type"] = c["class"].str[0].map({"C": "CNL", "T": "TNL", "R": "RNL"}).fillna("NL (no CC/TIR/RPW8 hit)")
print(c["type"].value_counts().to_string())
PY_TYPES
# RESULT: CNL 70 | NL (no CC/TIR/RPW8 hit) 30 | TNL 22 | RNL 1   (= 123 candidates)

seqkit grep -f hits/tree_ids.txt hits/cand.nbarc.faa > hits/cand_tree.nbarc.faa
grep -c ">" hits/cand_tree.nbarc.faa
# RESULT: 142 sequences (123 candidates + 19 complete-NBS without a confirmed LRR)


# ---------------------------------------------------------------------
# STEP 11 - CHECKS ON ISOFORM COLLAPSE AND SPLIT NB-ARC HITS
# ---------------------------------------------------------------------
# (a) proteins with TWO Pfam NB-ARC hits (the parser only used the first)
awk '!/^#/ && $1=="NB-ARC"{n[$4]++; l[$4]=l[$4] sprintf(" [hmm %s-%s ali %s-%s]",$16,$17,$18,$19)} END{for(p in n) if(n[p]>1) print p, n[p], l[p]}' hits/mindica.domtblout | sort
# RESULT: 14 proteins have two NB-ARC hits
awk '!/^#/ && $1=="NB-ARC"{n[$4]++} END{for(p in n) if(n[p]>1) print p}' hits/mindica.domtblout | sort > hits/multi_nbarc_ids.txt
python - <<'PY_MULTI'
import pandas as pd
ids = set(open("hits/multi_nbarc_ids.txt").read().split())
d = pd.read_csv("hits/cand.tsv", sep="\t", keep_default_na=False)
print(d[d.protein.isin(ids)][["protein","gene","class","NBARC_start","NBARC_end","all_motifs"]].to_string(index=False))
g = pd.read_csv("hits/cand_tiers_cd.tsv", sep="\t")
print(g[g.protein.isin(ids)][["protein","gene","tier_final"]].to_string(index=False))
tree = set(open("hits/tree_ids.txt").read().split())
print("in tree set:", sorted(ids & tree))
PY_MULTI
# RESULT: none of the 14 has all 4 motifs; they sit in "LRR, incomplete motifs" (5 genes)
#         and "Partial NBS" (5 genes); none is in the tree set -> no NLR candidate lost.

# (b) did isoform collapse drop any gene that has an all-4-motif isoform?
python - <<'PY_ISO'
import pandas as pd
d = pd.read_csv("hits/cand.tsv", sep="\t", keep_default_na=False)
d["gene"] = d["gene"].replace("", pd.NA).fillna(d["protein"])
print("genes with any isoform carrying all 4 motifs:", d[d.all_motifs==1].gene.nunique())
PY_ISO
# RESULT: 142 = same as the representative-isoform count -> collapse lost no genes


# ---------------------------------------------------------------------
# STEP 12 - REFERENCE NLRs (RefPlantNLR) + OUTGROUPS
# ---------------------------------------------------------------------
# [MANUAL] Browser: RefPlantNLR Zenodo record -> full-length amino acid FASTA
#   (downloaded as ~/Downloads/refplantnlr_all.fasta)
if [[ ! -s data/refplantnlr_all.faa ]]; then
  echo
  echo "MANUAL CHECKPOINT 2: Download the RefPlantNLR full-length amino-acid FASTA."
  echo "Place the downloaded file at: $PWD/data/refplantnlr_all.faa"
  read -r -p "Press Enter after placing the FASTA there (or Ctrl-C to stop)... "
fi
if [[ ! -s data/refplantnlr_all.faa ]]; then
  echo "ERROR: data/refplantnlr_all.faa is missing."
  exit 1
fi
seqkit stats data/refplantnlr_all.faa
# RESULT: 415 sequences (matches RefPlantNLR v.20200528_415), 459,878 aa, 380-2,629 aa
# NOTE: record the Zenodo version/DOI used in Methods.

grep ">" data/refplantnlr_all.faa | head -n 20
echo "--- anthracnose-related ---"; grep ">" data/refplantnlr_all.faa | grep -iE "Rcg1|RCT1|Co-1"
echo "--- CNL ---"; grep ">" data/refplantnlr_all.faa | grep -iE "ZAR1|RPM1|RPS2|RPS5|Sr33|Mla|Pik"
echo "--- TNL ---"; grep ">" data/refplantnlr_all.faa | grep -iE "Roq1|RPS4|RPP1|RPP4|RPP5|N$|L6|Bs4"
echo "--- RNL ---"; grep ">" data/refplantnlr_all.faa | grep -iE "NRG1|ADR1"
# RESULT: RCT1 and Rcg1 are in RefPlantNLR (Co-1 not found)

# Chosen 19 plant references: the two anthracnose-related NLRs (RCT1 - Medicago TNL,
# Rcg1 - maize CNL) + well-characterised CNL / TNL / RNL across plants.
cat > data/ref_names.txt <<'EOF'
RCT1
Rcg1
ZAR1
RPM1
RPS2
RPS5
Sr33
MLA10
Pik-1
NbNRC2a
NbNRC4a
Roq1
RPP1-NdA
RPS4
N
L6
AtNRG1.1
NRG1
ADR1
EOF
seqkit grep -f data/ref_names.txt data/refplantnlr_all.faa > data/refs_plant.faa
cp data/refs_plant.faa data/refs.faa
grep -c ">" data/refs.faa
# RESULT: 19 plant references

# Outgroups (animal NB-ARC proteins): OUT_CED4 (C. elegans CED-4, 549 aa) and
# OUT_APAF1 (human Apaf-1, 1,248 aa) were saved earlier as data/out_ced4.faa and
# data/out_apaf1.faa (sequences typed in via heredoc, not downloaded).
for f in data/out_ced4.faa data/out_apaf1.faa; do
  if [[ ! -s "$f" ]]; then
    echo "ERROR: required outgroup FASTA is missing: $f"
    echo "Add the verified CED-4 and Apaf-1 FASTA files, then rerun."
    exit 1
  fi
done
seqkit stats data/out_ced4.faa data/out_apaf1.faa
cat data/out_ced4.faa data/out_apaf1.faa >> data/refs.faa
grep -c ">" data/refs.faa
# RESULT: 21 sequences (19 plant + 2 outgroups)
# TO DO (NOT RUN): verify the outgroup sequences against UniProt and record accessions
#   (CED-4: P30429, Apaf-1: O14727 - check before citing), e.g.:
#   curl -s "https://rest.uniprot.org/uniprotkb/P30429.fasta" | seqkit seq -s | head -c 80
#   and compare with: seqkit seq -s data/out_ced4.faa | head -c 80


# ---------------------------------------------------------------------
# STEP 13 - EXTRACT THE REFERENCES' NB-ARC THE SAME WAY AS THE CANDIDATES
# ---------------------------------------------------------------------
hmmscan --cut_ga --cpu $THREADS --domtblout hits/refs.domtblout hmm/nlr_domains.hmm data/refs.faa > /dev/null
touch data/empty.gff
python nlr_parse.py data/refs.faa hits/refs.domtblout hits/refs data/empty.gff
grep -c ">" hits/refs.nbarc.faa
awk '!/^#/ && $1=="NB-ARC"{n[$4]++} END{for(p in n) if(n[p]>1) print p, n[p]}' hits/refs.domtblout
seqkit fx2tab -n -l hits/refs.nbarc.faa | sort -k2,2n | head -n 5
# RESULT: 21 NB-ARC extracts (21/21 references and outgroups hit NB-ARC); no reference has a
#         split NB-ARC after the Pik-2 -> Pik-1 swap; shortest extracts 117-144 aa


# ---------------------------------------------------------------------
# STEP 14 - ALIGNMENT + TRIMMING (NB-ARC only)
# ---------------------------------------------------------------------
cat hits/cand_tree.nbarc.faa hits/refs.nbarc.faa > align/nlr_all.faa
seqkit stats align/nlr_all.faa
seqkit seq -n align/nlr_all.faa | sort | uniq -d          # duplicate names check (none)
# RESULT: 163 sequences (142 mango + 19 plant refs + 2 outgroups), 117-180 aa

mafft --auto --thread $THREADS align/nlr_all.faa > align/nbarc.aln
# RESULT: 279 alignment columns

# Compare trimming settings
trimal -in align/nbarc.aln -out align/nbarc.trim.aln -automated1      # -> 81 columns (too short)
trimal -in align/nbarc.aln -out align/trim_gappyout.aln -gappyout     # -> 127 columns
trimal -in align/nbarc.aln -out align/trim_gt02.aln -gt 0.2           # -> 163 columns
trimal -in align/nbarc.aln -out align/trim_gt05.aln -gt 0.5           # -> 151 columns
seqkit stats align/trim_*.aln

cp align/trim_gt02.aln align/nbarc.trim.aln


# ---------------------------------------------------------------------
# STEP 15 - ML TREE (IQ-TREE 3.1.4), rooted with the two animal NB-ARC outgroups
# ---------------------------------------------------------------------
caffeinate -i iqtree3 -s align/nbarc.trim.aln -m MFP -B 1000 -bnni -T AUTO --seed 12345 \
          --prefix tree/nlr -o OUT_CED4,OUT_APAF1
# RESULT (run 30 Nov 2026, 12:24-12:44, 19 min wall-clock, 3 threads chosen):
#   163 sequences, 163 columns, 157 parsimony-informative sites
#   best model (BIC): JTT+F+R5 | best log-likelihood -22797.343 | 1000 UFBoot (-bnni)
#   7 identical sequences noted; XP_044483188.1 ignored in the search, added back at the end
#   4 sequences failed the composition chi2 test: XP_044474769.1, XP_044484483.1,
#     XP_044511659.1 (the only RNL candidate), RPM1 - kept in the analysis
# FILES: tree/nlr.treefile (ML tree), tree/nlr.contree (consensus), tree/nlr.iqtree (report),
#        tree/nlr.log, tree/nlr.splits.nex, tree/nlr.ufboot


# ---------------------------------------------------------------------
# STEP 16 - iTOL ANNOTATION FILES (tip colour strips)
# ---------------------------------------------------------------------
python - <<'PY_ITOL'
import pandas as pd
g = pd.read_csv("hits/cand_tiers_cd.tsv", sep="\t")
g = g[g.all_motifs == 1]
nmap = {"C": "CC", "T": "TIR", "R": "RPW8"}
mango_type = {r["protein"]: nmap.get(r["class"][0], "No N-term hit") for _, r in g.iterrows()}
mango_tier = {r["protein"]: ("NLR candidate" if r["tier_final"].startswith("NLR") else "Complete NBS, no LRR") for _, r in g.iterrows()}
ref_type = {}
for n in "RCT1 Roq1 RPP1-NdA RPS4 N L6".split(): ref_type[n] = "TIR"
for n in "ZAR1 RPM1 RPS2 RPS5 Sr33 MLA10 Pik-1 Rcg1 NbNRC2a NbNRC4a".split(): ref_type[n] = "CC"
for n in "AtNRG1.1 NRG1 ADR1".split(): ref_type[n] = "RPW8"
outs = ["OUT_CED4", "OUT_APAF1"]

def strip(path, title, cmap, data):
    with open(path, "w") as f:
        f.write("DATASET_COLORSTRIP\nSEPARATOR TAB\n")
        f.write(f"DATASET_LABEL\t{title}\nCOLOR\t#000000\nLEGEND_TITLE\t{title}\n")
        f.write("LEGEND_SHAPES\t" + "\t".join("1" for _ in cmap) + "\n")
        f.write("LEGEND_COLORS\t" + "\t".join(cmap.values()) + "\n")
        f.write("LEGEND_LABELS\t" + "\t".join(cmap.keys()) + "\n")
        f.write("STRIP_WIDTH\t30\nMARGIN\t5\nBORDER_WIDTH\t0\nSHOW_STRIP_LABELS\t0\nDATA\n")
        for k, v in data.items():
            f.write(f"{k}\t{cmap[v]}\t{v}\n")

src = {p: "Mango" for p in mango_type}
src.update({n: "Reference" for n in ref_type})
src.update({n: "Outgroup" for n in outs})
strip("tree/itol_source.txt", "Sequence source",
      {"Mango": "#c7c7c7", "Reference": "#000000", "Outgroup": "#ff7f0e"}, src)

typ = dict(mango_type); typ.update(ref_type)
strip("tree/itol_ntype.txt", "N-terminal domain",
      {"CC": "#1f77b4", "TIR": "#d62728", "RPW8": "#2ca02c", "No N-term hit": "#9e9e9e"}, typ)

strip("tree/itol_tier.txt", "Mango candidate tier",
      {"NLR candidate": "#6a3d9a", "Complete NBS, no LRR": "#cab2d6"}, mango_tier)
print(len(src), "tips annotated")
PY_ITOL
# RESULT: 163 tips annotated. Upload tree/nlr.treefile to iTOL, then drag the 3 itol_*.txt files on.

# ---------------------------------------------------------------------
# STEP 17 - TREE AND REFERENCE SANITY CHECKS
# ---------------------------------------------------------------------
python - <<'PY_RN'
import pandas as pd
from Bio import Phylo
g = pd.read_csv("hits/cand_tiers_cd.tsv", sep="\t")
print(g[(g.all_motifs==1) & g["class"].str.startswith("R")][["protein","class","tier_final"]])
t = Phylo.read("tree/nlr.treefile", "newick")
print("terminals under outgroup ancestor:", len(t.common_ancestor("OUT_CED4","OUT_APAF1").get_terminals()))
PY_RN
# RESULT: the only RN-class gene in the tree set is XP_044511659.1 (counted as the RNL candidate)
# RESULT: the MRCA of the two outgroups contains all 163 tips, i.e. the two outgroups do NOT
#         form a clade in the ML tree. NOTE: rooting on them is therefore not clean; report the
#         tree as unrooted or say the root placement is uncertain.

python - <<'PY_REFMOTIF'
import pandas as pd
r = pd.read_csv("hits/refs.tsv", sep="\t", keep_default_na=False)
p = r[~r.protein.str.startswith("OUT_")]
print(p[["protein","class","Ploop","kinase2","GLPL","MHD","all_motifs"]].to_string(index=False))
print("plant refs with NB-ARC:", len(p), "/19; all 4 motifs:", int(p.all_motifs.sum()), "; Pfam LRR call:", int(p["class"].str.endswith("NL").sum()))
PY_REFMOTIF
# RESULT: 19/19 plant references have an NB-ARC hit, but only 5/19 pass the strict
#         ordered 4-motif test (L6, Roq1, NbNRC2a, RPM1, ZAR1) and only 5/19 get a Pfam LRR call.


# ---------------------------------------------------------------------
# STEP 18 - CONTROLS
# ---------------------------------------------------------------------
# (a) Decoy: reversed M. indica proteome through the same scan
seqkit seq -t protein -r data/mindica.faa > data/mindica_rev.faa
hmmscan --cut_ga --cpu $THREADS --domtblout hits/mindica_rev.domtblout hmm/nlr_domains.hmm data/mindica_rev.faa > /dev/null
awk '!/^#/ && $1=="NB-ARC"{print $4}' hits/mindica_rev.domtblout | sort -u | wc -l
# RESULT: 0 NB-ARC hits in 52,078 reversed proteins (empirical FDR 0 for NB-ARC at Pfam GA)

# (b) Negative control: ribosomal protein / actin / tubulin proteins, 5 random samples of 100
seqkit grep -n -r -i -p "ribosomal protein|\bactin\b|tubulin" data/mindica.faa > data/neg_pool.faa
for i in 1 2 3 4 5; do
  seqkit sample -n 100 -s $i data/neg_pool.faa > data/neg_$i.faa
  hmmscan --cut_ga --cpu $THREADS --domtblout hits/neg_$i.domtblout hmm/nlr_domains.hmm data/neg_$i.faa > /dev/null
  echo "replicate $i: NB-ARC hits = $(awk '!/^#/ && $1=="NB-ARC"{print $4}' hits/neg_$i.domtblout | sort -u | wc -l)"
done
# RESULT: pool of 689 housekeeping proteins; 0/100 NB-ARC hits in all 5 replicates (FPR 0%)

# ---------------------------------------------------------------------
# STEP 19 - MOTIF-CRITERION DIAGNOSTICS (is the strict 4-motif filter too harsh?)
# ---------------------------------------------------------------------
cat > motif_diag.py <<'PY_DIAG'
import re, pandas as pd
from Bio import SeqIO
ORDER = ("Ploop", "kinase2", "GLPL", "MHD")
STRICT = {"Ploop": r"G[A-Z]{1,4}GK[ST]", "kinase2": r"[LIVMF]{2,4}D[DE]V",
          "GLPL": r"GL[PA]L", "MHD": r"[MIL]HD"}
RELAX = {"Ploop": r"G[A-Z]{1,4}G[KR][ST]", "kinase2": r"[LIVMFAC]{2,5}D[DEG][VILM]",
         "GLPL": r"G[LMIVF][PA][LIVMA]", "MHD": r"[MILVF]HD"}

def chain(pats, reg):
    pos = 0
    for k in ORDER:
        m = re.compile(pats[k]).search(reg, pos)
        if not m:
            return False
        pos = m.end()
    return True

def run(tsv, faa, label):
    d = pd.read_csv(tsv, sep="\t", keep_default_na=False)
    seqs = {r.id: str(r.seq) for r in SeqIO.parse(faa, "fasta")}
    rows = []
    for _, r in d.iterrows():
        s, e = int(r.NBARC_start), int(r.NBARC_end)
        reg = seqs[r.protein][max(0, s - 1 - 40): e + 200]
        row = {"protein": r.protein}
        for tag, pats in (("strict", STRICT), ("relaxed", RELAX)):
            for k in ORDER:
                row[f"{tag}_{k}_indep"] = bool(re.search(pats[k], reg))
            row[f"{tag}_ordered_all4"] = chain(pats, reg)
        rows.append(row)
    t = pd.DataFrame(rows)
    print(f"\n=== {label}: {len(t)} proteins ===")
    print(t.drop(columns="protein").sum().to_string())
    return t

refs = run("hits/refs.tsv", "data/refs.faa", "references")
refs = refs[~refs.protein.str.startswith("OUT_")]
print("references failing relaxed ordered all-4:", list(refs[~refs.relaxed_ordered_all4].protein))
run("hits/cand.tsv", "data/mindica.faa", "mango NB-ARC proteins")
PY_DIAG
python motif_diag.py
# RESULT (references, 21 incl. outgroups): strict ordered all-4 = 5 | relaxed ordered all-4 = 10
#   fail even the relaxed test: RCT1, RPP1-NdA, RPS4, Pik-1, Rcg1, AtNRG1.1, NRG1, ADR1, RPS2
# RESULT (mango, 1,815 proteins): strict ordered all-4 = 572 | relaxed ordered all-4 = 1195

# Chance rate and gene-level sensitivity

cat > motif_sens.py <<'PY_SENS'
import re, random
import pandas as pd
from Bio import SeqIO

ORDER4 = ("Ploop", "kinase2", "GLPL", "MHD")
STRICT = {"Ploop": r"G[A-Z]{1,4}GK[ST]", "kinase2": r"[LIVMF]{2,4}D[DE]V",
          "GLPL": r"GL[PA]L", "MHD": r"[MIL]HD"}
RELAX = {"Ploop": r"G[A-Z]{1,4}G[KR][ST]", "kinase2": r"[LIVMFAC]{2,5}D[DEG][VILM]",
         "GLPL": r"G[LMIVF][PA][LIVMA]", "MHD": r"[MILVF]HD"}

def chain(pats, reg, order):
    pos = 0
    for k in order:
        m = re.compile(pats[k]).search(reg, pos)
        if not m:
            return False
        pos = m.end()
    return True

random.seed(1)
seqs = {r.id: str(r.seq) for r in SeqIO.parse("data/mindica.faa", "fasta")}
d = pd.read_csv("hits/cand.tsv", sep="\t", keep_default_na=False)
nb = set(d.protein)
pool = [s for p, s in seqs.items() if p not in nb and len(s) >= 390]

def window(s):
    i = random.randint(0, len(s) - 390)
    return s[i:i + 390]

wins = [window(random.choice(pool)) for _ in range(3000)]
print("proteins without NB-ARC hit and >=390 aa:", len(pool))
for lab, pats in (("strict", STRICT), ("relaxed", RELAX)):
    r4 = sum(chain(pats, w, ORDER4) for w in wins) / len(wins)
    r3 = sum(chain(pats, w, ORDER4[:3]) for w in wins) / len(wins)
    print(f"{lab}: chance rate of ordered 4 motifs = {r4:.3f}, first 3 motifs = {r3:.3f}")

d["gene"] = d["gene"].replace("", pd.NA).fillna(d["protein"])
def region(r):
    s, e = int(r.NBARC_start), int(r.NBARC_end)
    return seqs[r.protein][max(0, s - 41): e + 200]
d["relaxed4"] = [chain(RELAX, region(r), ORDER4) for _, r in d.iterrows()]
d["relaxed3"] = [chain(RELAX, region(r), ORDER4[:3]) for _, r in d.iterrows()]
d["strict4"] = d.all_motifs.astype(int) == 1
d["pfamLRR"] = d["class"].str.endswith("NL")
g = d.groupby("gene").agg(strict4=("strict4", "max"), relaxed4=("relaxed4", "max"),
                          relaxed3=("relaxed3", "max"), pfamLRR=("pfamLRR", "max"))
print("\ngenes:", len(g))
print("strict 4-motif genes:", int(g.strict4.sum()))
print("relaxed 4-motif genes:", int(g.relaxed4.sum()), "(gained:", int((g.relaxed4 & ~g.strict4).sum()), ")")
print("relaxed first-3-motif genes:", int(g.relaxed3.sum()))
print("genes gained under relaxed that also have a Pfam LRR call:", int((g.relaxed4 & ~g.strict4 & g.pfamLRR).sum()))
PY_SENS
python motif_sens.py
# RESULT: 25,820 proteins without an NB-ARC hit used as the null (3,000 random 390-aa windows)
#   chance rate of ordered 4 motifs: strict 0.000, relaxed 0.000 (first 3 motifs 0.000 / 0.001)
#   genes: 559 | strict 4-motif 142 | relaxed 4-motif 299 (157 gained) | relaxed first-3-motif 374
#   157 gained genes: 28 also have a Pfam LRR call
