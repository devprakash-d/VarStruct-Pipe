# VarStruct-Pipe

**Automated GRCh38 Clinical Variant Annotation, Hybrid 3D Structural Prioritization & QA Validation Pipeline (Nextflow DSL2)**

VarStruct-Pipe is an end-to-end clinical genomics workflow designed to take a multi-allelic **GRCh38 VCF**, filter sequencing artifacts, annotate rare missense variants with **South Asian (gnomAD SAS)** population frequencies, **ClinVar**, and **PubMed**, map prioritized variants onto **experimental 3D protein structures** (RCSB PDB + SWISS-MODEL fallback) with automated **headless PyMOL** visualizations, load results into a **normalized SQLite database**, verify accuracy against a ground-truth benchmark, and generate a self-contained **HTML clinical report**.

## Pipeline Architecture

```mermaid
flowchart LR
    A["Raw GRCh38 VCF<br/>(28 records / 29 alleles)"] --> B["1. QC & Normalization<br/>(QUAL >= 30, DP >= 10, split multi-allelic)"]
    B --> C["2. VEP + gnomAD SAS + ClinVar + PubMed<br/>(Filter rare missense: SAS AF < 0.01)"]
    C --> D["3. Hybrid 3D Mapping & PyMOL<br/>(RCSB PDB mmCIF -> SWISS-MODEL -> UNRESOLVED)"]
    D --> E["4. Normalized SQLite DB<br/>(4 tables + NEEDS_CURATOR_REVIEW guardrail)"]
    E --> F["5. Automated QA Gate<br/>(7 assertions vs expected_truth.json)"]
    F --> G["6. Self-Contained HTML Clinical Report"]
```

## Benchmark Performance (Synthetic GRCh38 Panel: EGFR, MYH7, TP53, BRCA1)

| Metric | Benchmark Result |
| :--- | :--- |
| Raw VCF Records -> Normalized QC-Passed Alleles | 28 records (29 alleles) -> **24 alleles passed** |
| Low-Quality Artifact Rejection (QUAL < 30 or DP < 10) | **5 / 5 (100% rejected)** |
| Multi-Allelic Hotspot Splitting (TP53 chr17:7673802 C>T,G) | **2 / 2 split & annotated (p.Arg273His, p.Arg273Pro)** |
| Pathogenic Control Capture & 3D Mapping | **10 / 10 (100% shortlisted & mapped to RCSB PDB)** |
| Common South Asian Benign Filtering (gnomAD SAS > 1%) | **4 / 4 excluded from 3D compute (AUTO_BENIGN_COMMON)** |
| Human-in-the-Loop VUS Guardrail | **8 / 8 VUS routed to NEEDS_CURATOR_REVIEW** |
| Disordered Region Control (BRCA1 p.Tyr179His) | **Flagged UNRESOLVED (no false structural over-interpretation)** |
| Automated QA Gate (scripts/05_qa_validate.py) | **7 / 7 PASS** |

## 3D Structural Gallery (Headless Open-Source PyMOL)

*Red sticks & C-alpha sphere: target variant residue · Marine blue: 5 Å interaction pocket · Orange: organic ligand · Yellow: structural metal ion (Zn2+)*

| EGFR p.Leu858Arg (PDB 8A27, 1.07 Å) | MYH7 p.Arg453Cys (PDB 4PA0, 2.25 Å) | TP53 p.Arg273His (PDB 3D06, 1.20 Å) |
| :---: | :---: | :---: |
| <img src="results/renders/EGFR_p_Leu858Arg_8A27.png" width="260" alt="EGFR p.Leu858Arg"> | <img src="results/renders/MYH7_p_Arg453Cys_4PA0.png" width="260" alt="MYH7 p.Arg453Cys"> | <img src="results/renders/TP53_p_Arg273His_3D06.png" width="260" alt="TP53 p.Arg273His"> |
| Buried (RSA 0.169) · 5.12 Å to inhibitor KY9 | Motor domain beta-sheet core (RSA 0.302) | DNA-binding pocket · 12.61 Å to structural ZN |

## Key Engineering & Clinical Design Decisions

- **SIFTS Coordinate Reconciliation (`auth_seq_id` vs. `label_seq_id`)**: EBI PDBe `best_structures` reports 1-based `label_seq_id` offsets while Biopython's `MMCIFParser` indexes by `auth_seq_id`. `scripts/03_pdb_swissmodel_pymol.py` verifies wild-type 3-letter amino acid identity across top PDB candidates before falling back, preventing false `UNRESOLVED` drops on truncated kinase/BRCT crystal structures and engineered mutant templates.
- **Hybrid Experimental-First 3D Strategy**: Prioritizes high-resolution **RCSB PDB** mmCIF structures, falls back to **SWISS-MODEL** homology templates (flagging `QMEANDisCo < 0.60`), and explicitly flags intrinsically disordered loops (`BRCA1 p.Tyr179His`) as `UNRESOLVED`.
- **Pure-Python Biophysical Metrics**: Uses `Bio.PDB.SASA.ShrakeRupley` normalized against Tien et al. (2013) MaxASA for Relative Solvent Accessibility (RSA) burial classification (`RSA < 0.20` = `BURIED`) alongside experimental B-factors and nearest heteroatom/ligand distances.
- **Normalized Relational Schema & Human-in-the-Loop Governance**: `results/variant_intel.db` enforces foreign-key integrity across `variants`, `annotations`, `structural_context`, and `literature_evidence`. Uncertain or conflicting variants are automatically routed to `NEEDS_CURATOR_REVIEW` rather than auto-classified.
- **Clinical Privacy Boundary**: This portfolio benchmark uses synthetic GRCh38 VCF data with public Ensembl VEP and NCBI REST APIs. For real patient sequencing data (PHI), production deployment must run **offline Ensembl VEP** against local caches, local ClinVar/gnomAD mirrors, and air-gapped PDB archives.

## Quickstart

```bash
# 1. Clone repository
git clone https://github.com/devprakash-d/VarStruct-Pipe.git
cd VarStruct-Pipe

# 2. Create Conda environment (macOS Apple Silicon & Linux)
conda env create -f environment.yml
conda activate varstruct-pipe

# 3. Run the complete 6-stage Nextflow DSL2 pipeline
nextflow run main.nf --outdir results
```

## Repository Layout

```text
VarStruct-Pipe/
├── main.nf                           # Nextflow DSL2 workflow (6 processes)
├── nextflow.config                   # Pipeline parameters & manifest
├── environment.yml                   # Reproducible Conda environment
├── data/
│   ├── sample_clinical.vcf           # Synthetic GRCh38 benchmark VCF (28 records)
│   └── expected_truth.json           # Ground-truth QA benchmark
├── scripts/
│   ├── 01_qc_filter.py               # QC filtering & multi-allelic normalization
│   ├── 02_vep_clinvar.py             # Ensembl VEP + gnomAD SAS + ClinVar + PubMed
│   ├── 03_pdb_swissmodel_pymol.py    # Hybrid PDB/SWISS-MODEL mapping & SASA/RSA
│   ├── render_3d.py                  # Headless Open-Source PyMOL .pml renderer
│   ├── 04_build_sqlite.py            # 4-table normalized SQLite loader
│   ├── 05_qa_validate.py             # 7-check automated QA gate
│   └── 06_make_report.py             # Self-contained HTML clinical report generator
└── results/
    ├── variant_intel.db              # Normalized clinical variant SQLite database
    ├── qa_validation_report.json     # 7/7 PASS benchmark verification
    ├── clinical_variant_report.html  # Shareable HTML report with embedded 3D renders
    └── renders/*.png                 # Headless PyMOL 3D visualizations
```

## Author

**Devprakash D** — M.Tech Computational Biology
