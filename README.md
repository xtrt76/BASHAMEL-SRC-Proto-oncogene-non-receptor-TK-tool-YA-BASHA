# BASHAMEL — SRC Proto-Oncogene, Non-Receptor TK Tool YA BASHA

An interactive, AI-powered 5-tier mutation pathogenicity diagnostic and bioinformatics workbench for **Human SRC** (`NM_005417.5` / `NP_005408.1` / UniProt `P12931`), styled with a clinical H&E **Stained Slide** light/dark interface and built for **MSA University — Faculty of Pharmacy, Department of Microbiology & Immunology (PHM451 Bioinformatics, Fall 2026)**.

## Features
- **5-Tier Mutation Pathogenicity Classifier & Scale:** Classifies any amino acid substitution in human SRC (1–536 aa) into **Pathogenic**, **Likely Pathogenic**, **Uncertain**, **Likely Benign**, or **Benign** with wild-type sequence verification and **Gain-of-Function (GoF)** vs. **Loss-of-Function (LoF)** distinction.
- **Interactive 536-aa Protein Architecture Ruler:** Plots mutations across SH4, Unique, SH3, SH2, Linker, Kinase (SH1), and the C-terminal regulatory tail (`E527–Y530`).
- **6-Species Color-Coded Conservation Strips:** Displays physicochemical residue alignments from Clustal Omega across Human, Mouse, Rat, Zebrafish, Fruit Fly, and *C. elegans* for the ATP P-loop (`276–284`), catalytic `K298`, and active-site `D389` (`HRDL`).
- **Complete Part 1 Research Hub & Part 2 Structural Layer:** Integrates UniProt/dbSNP (`E527K`, `rs879255268`, `VAR_076919` — Thrombocytopenia 6), sex-sorted GTEx expression, NCBI BLASTP & UniProt Align homology, Primer-BLAST/OligoCalc/UCSC PCR validation, MEGA12 phylogeny, MEME nucleotide-colored promoter motifs, and **AlphaFold DB (`AF-P12931-F1`) / AlphaMissense** scoring.
- **Dual-Mode AI Assistant & Printable Report:** Works 100% offline/GitHub-Pages-safe with optional local-storage live Gemini/OpenAI API support, light/dark slide theme toggle, and one-click print report formatting.

## Team Members (PHM451 — Group A: SRC)
| Student Name | University ID |
|---|---|
| Abanoub Akram | 243771 |
| Nada Essam Shawky | 246901 |
| Saif-Eldien Hamdy Owais | 245693 |
| Sondos Belal Hassan | 247293 |
| Verena Remon | 240281 |
| Ziyad Ahmed Mohamed | 200571 |
| Amr Khaled Kamel | 246555 |

## How to Run Locally
1. Clone or download this repository.
2. Open `index.html` directly in any modern web browser (no build tools or `npm install` required).

## Disclaimer
Created strictly for academic educational coursework (MSA University PHM451). Predictions must not be used for clinical diagnosis without certified laboratory confirmation and genetic counseling.