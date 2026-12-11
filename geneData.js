// ============================================================================
// BASHAMEL SRC-Proto-oncogene, non-receptor TK tool YA BASHA
// Complete Part 1 + Part 2 Bioinformatics Dataset for Human SRC (P12931)
// ============================================================================

const SRC_DATA = {
  gene: {
    symbol: "SRC",
    fullName: "Proto-oncogene tyrosine-protein kinase Src (non-receptor tyrosine kinase)",
    mrnaAccession: "NM_005417.5",
    proteinAccession: "NP_005408.1",
    uniprotId: "P12931",
    ensemblId: "ENSG00000197122.13",
    entrezId: "6714",
    chromosome: "20q11.23 (chr20:37,344,685-37,406,050, plus strand)",
    length: 536,
    molecularWeight: "59.91 kDa",
    ecNumber: "EC 2.7.10.2",
    sequence:
      "MGSNKSKPKDASQRRRSLEPAENVHGAGGGAFPASQTPSKPASADGHRGPSAAFAPAAAEPKLFGGFNSS" +
      "DTVTSPQRAGPLAGGVTTFVALYDYESRTETDLSFKKGERLQIVNNTEGDWWLAHSLSTGQTGYIPSNYV" +
      "APSDSIQAEEWYFGKITRRESERLLLNAENPRGTFLVRESETTKGAYCLSVSDFDNAKGLNVKHYKIRKL" +
      "DSGGFYITSRTQFNSLQQLVAYYSKHADGLCHRLTTVCPTSKPQTQGLAKDAWEIPRESLRLEVKLGQGC" +
      "FGEVWMGTWNGTTRVAIKTLKPGTMSPEAFLQEAQVMKKLRHEKLVQLYAVVSEEPIYIVTEYMSKGSLL" +
      "DFLKGETGKYLRLPQLVDMAAQIASGMAYVERMNYVHRDLRAANILVGENLVCKVADFGLARLIEDNEYT" +
      "ARQGAKFPIKWTAPEAALYGRFTIKSDVWSFGILLTELTTKGRVPYPGMVNREVLDQVERGYRMPCPPEC" +
      "PESLHDLMCQCWRKEPEERPTFEYLQAFLEDYFTSTEPQYQPGENL"
  },

  team: [
    { name: "Abanoub Akram", id: "243771" },
    { name: "Nada Essam Shawky", id: "246901" },
    { name: "Saif-Eldien Hamdy Owais", id: "245693" },
    { name: "Sondos Belal Hassan", id: "247293" },
    { name: "Verena Remon", id: "240281" },
    { name: "Ziyad Ahmed Mohamed", id: "200571" },
    { name: "Amr Khaled Kamel", id: "246555" }
  ],

  // Task 1: Disease Association
  disease: {
    name: "Thrombocytopenia 6 (THC6)",
    omim: "MIM:616937",
    inheritance: "Autosomal Dominant",
    summary:
      "A congenital hematologic disorder marked by decreased circulating platelets, increased bleeding risk, impaired clotting, bone abnormalities, and elevated risk of myelofibrosis. Caused by gain-of-function SRC variants that trigger constitutive kinase activation and defective megakaryopoiesis.",
    oncogenicRole:
      "Elevated SRC tyrosine kinase activity is also implicated in solid tumors (notably colon carcinoma), where C-terminal regulatory tail disruption locks SRC in an active state."
  },

  // Functional Protein Domains mapped directly to Stained Slide CSS classes
  domains: [
    {
      name: "SH4 / Membrane Anchor",
      short: "SH4",
      cssClass: "d-sh4",
      start: 1,
      end: 19,
      conservation: "Moderately conserved",
      plddt: 58,
      role: "Contains Gly2 N-myristoylation site required for plasma membrane and focal adhesion targeting."
    },
    {
      name: "Unique Domain",
      short: "Unique",
      cssClass: "d-unique",
      start: 20,
      end: 83,
      conservation: "Variable",
      plddt: 44,
      role: "Intrinsically disordered N-terminal region specific to SRC among Src-family kinases; lower cross-species constraint."
    },
    {
      name: "SH3 Domain",
      short: "SH3",
      cssClass: "d-sh3",
      start: 84,
      end: 145,
      conservation: "Highly conserved",
      plddt: 94,
      role: "Binds proline-rich motifs and stabilizes the closed, autoinhibited conformation via intramolecular SH2-kinase linker binding."
    },
    {
      name: "SH2 Domain",
      short: "SH2",
      cssClass: "d-sh2",
      start: 151,
      end: 248,
      conservation: "Highly conserved",
      plddt: 95,
      role: "Phosphotyrosine-binding module that engages phosphorylated Tyr530 in the C-terminal tail to keep SRC inactive."
    },
    {
      name: "SH2-Kinase Linker",
      short: "Linker",
      cssClass: "d-linker",
      start: 249,
      end: 269,
      conservation: "Moderately conserved",
      plddt: 87,
      role: "Regulatory polyproline-like linker bridging SH2 and catalytic domain; engages SH3 during autoinhibition."
    },
    {
      name: "Protein Tyrosine Kinase Domain (SH1)",
      short: "Kinase (SH1)",
      cssClass: "d-kinase",
      start: 270,
      end: 523,
      conservation: "Highly conserved",
      plddt: 96,
      role: "Catalytic core containing the ATP-binding P-loop (276–284), catalytic K298, proton acceptor D389, and activation loop Y419."
    },
    {
      name: "C-Terminal Regulatory Tail",
      short: "C-Tail",
      cssClass: "d-tail",
      start: 524,
      end: 536,
      conservation: "Highly conserved",
      plddt: 82,
      role: "Critical negative-regulatory switch harboring E527 (THC6 hotspot) and CSK inhibitory phosphorylation site Y530."
    }
  ],

  // Task 6: Key Binding & Catalytic Sites + Verified 6-Species Clustal Omega Windows
  functionalSites: [
    {
      name: "ATP-Binding P-Loop",
      start: 276,
      end: 284,
      motif: "LGQGCFGEV",
      conservation: "Moderately conserved",
      evidence:
        "100% conserved across vertebrates (Human, Mouse, Rat, Zebrafish); minor conservative variation in Drosophila (LGSGQFGDV) and C. elegans (LGDGNFGEV) per Clustal Omega alignment.",
      alignmentWindow: {
        title: "Clustal Omega Conservation Strip — ATP-Binding P-Loop (Human 276–284)",
        startPos: 276,
        rows: [
          { species: "Homo sapiens", id: "NP_005408.1", seq: "LGQGCFGEV" },
          { species: "Mus musculus", id: "NP_001399611.1", seq: "LGQGCFGEV" },
          { species: "Rattus norvegicus", id: "NP_001418422.1", seq: "LGQGCFGEV" },
          { species: "Danio rerio", id: "NP_001003837.3", seq: "LGQGCFGEV" },
          { species: "D. melanogaster", id: "NP_476849.1", seq: "LGSGQFGDV" },
          { species: "C. elegans", id: "NP_001364774.1", seq: "LGDGNFGEV" }
        ]
      }
    },
    {
      name: "ATP-Binding Catalytic Lysine",
      start: 298,
      end: 298,
      motif: "K298 (VAIKTLKP)",
      conservation: "Highly conserved",
      evidence:
        "Invariant Lysine across all 6 aligned species (Human, Mouse, Rat, Zebrafish, Fly, Worm); coordinates alpha/beta phosphates of ATP.",
      alignmentWindow: {
        title: "Clustal Omega Conservation Strip — Catalytic Lys298 Region (Human 295–302)",
        startPos: 295,
        rows: [
          { species: "Homo sapiens", id: "NP_005408.1", seq: "VAIKTLKP" },
          { species: "Mus musculus", id: "NP_001399611.1", seq: "VAIKTLKP" },
          { species: "Rattus norvegicus", id: "NP_001418422.1", seq: "VAIKTLKP" },
          { species: "Danio rerio", id: "NP_001003837.3", seq: "VAIKTLKP" },
          { species: "D. melanogaster", id: "NP_476849.1", seq: "VAIKTLKS" },
          { species: "C. elegans", id: "NP_001364774.1", seq: "VAIKTMKP" }
        ]
      }
    },
    {
      name: "Active Site Proton Acceptor",
      start: 389,
      end: 389,
      motif: "D389 (HRDL motif)",
      conservation: "Highly conserved",
      evidence:
        "Invariant Aspartate across all 6 species; acts as the catalytic base (proton acceptor) during tyrosine phosphorylation.",
      alignmentWindow: {
        title: "Clustal Omega Conservation Strip — Active Site Asp389 HRDL Motif (Human 385–392)",
        startPos: 385,
        rows: [
          { species: "Homo sapiens", id: "NP_005408.1", seq: "YVHRDLRA" },
          { species: "Mus musculus", id: "NP_001399611.1", seq: "YVHRDLRA" },
          { species: "Rattus norvegicus", id: "NP_001418422.1", seq: "YVHRDLRA" },
          { species: "Danio rerio", id: "NP_001003837.3", seq: "YVHRDLRA" },
          { species: "D. melanogaster", id: "NP_476849.1", seq: "YIHRDLAA" },
          { species: "C. elegans", id: "NP_001364774.1", seq: "LVHRDLAA" }
        ]
      }
    },
    {
      name: "Activation Loop Autophosphorylation Site",
      start: 419,
      end: 419,
      motif: "Y419",
      conservation: "Highly conserved",
      evidence:
        "Autophosphorylation at Tyr419 stabilizes the open, catalytically active conformation of SRC."
    },
    {
      name: "C-Terminal Autoinhibitory Switch",
      start: 527,
      end: 531,
      motif: "EPQYQ (E527–Y530)",
      conservation: "Highly conserved",
      evidence:
        "Phosphorylation of Tyr530 by CSK enables SH2-tail docking. Disrupting E527 (E527K) or Y530 locks SRC constitutively active."
    }
  ],

  // Curated Variants Spanning All 5 Diagnostic Tiers + Mechanism Tags (gof / lof)
  knownVariants: {
    E527K: {
      tier: "Pathogenic",
      score: 97,
      mechType: "gof",
      mechLabel: "Gain-of-Function (Constitutive Activation)",
      codonChange: "GAG → AAG (c.1579G>A)",
      variantId: "rs879255268 / VAR_076919",
      classification: "Missense Variant (Gain-of-Function)",
      diseaseLink: "Thrombocytopenia 6 (THC6, OMIM:616937)",
      alphaMissense: 0.9828,
      mechanism:
        "Replaces negatively charged Glutamate-527 with positively charged Lysine directly upstream of inhibitory Tyr530. Disrupts intramolecular SH2/C-tail autoinhibition, driving constitutive SRC kinase activity, hyper-autophosphorylation, and defective megakaryopoiesis.",
      recommendations: [
        "Confirm heterozygous germline status via clinical-grade Sanger or NGS panel testing for hereditary thrombocytopenia (THC6).",
        "Refer to hematology for baseline complete blood count (CBC), platelet morphology/function assays, and bleeding-risk assessment.",
        "Monitor longitudinally for skeletal/bone abnormalities and progressive myelofibrosis, which are reported clinical features of THC6.",
        "Offer genetic counseling and cascade family testing due to autosomal dominant inheritance (50% transmission risk)."
      ]
    },
    K298M: {
      tier: "Pathogenic",
      score: 95,
      mechType: "lof",
      mechLabel: "Loss-of-Function (Kinase-Dead)",
      codonChange: "AAG → ATG (c.893A>T)",
      variantId: "UniProt Experimental Mutagenesis / Catalytic Control",
      classification: "Missense Variant (Loss-of-Function / Kinase-Dead)",
      diseaseLink: "Abolished Tyrosine Kinase Catalysis",
      alphaMissense: 0.991,
      mechanism:
        "Substitutes the invariant ATP-coordinating Lys298 (highly conserved across all 6 species in our Clustal Omega alignment) with hydrophobic Methionine, producing a completely kinase-dead SRC enzyme.",
      recommendations: [
        "Note mechanistic distinction: K298M causes complete catalytic loss-of-function rather than the gain-of-function mechanism seen in THC6.",
        "Evaluate in functional kinase assays if detected in somatic or germline sequencing.",
        "Correlate with clinical phenotype via a medical geneticist before assigning THC6 diagnosis."
      ]
    },
    D389N: {
      tier: "Pathogenic",
      score: 96,
      mechType: "lof",
      mechLabel: "Loss-of-Function (Active Site)",
      codonChange: "GAC → AAC (c.1165G>A)",
      variantId: "Active Site Proton Acceptor Variant",
      classification: "Missense Variant (Catalytic Loss-of-Function)",
      diseaseLink: "Loss of Proton Acceptor Activity",
      alphaMissense: 0.994,
      mechanism:
        "Eliminates the catalytic Asp389 carboxylate in the invariant HRDL active-site motif identified in Task 6, abolishing proton transfer during substrate tyrosine phosphorylation.",
      recommendations: [
        "Treat as biochemically deleterious to enzymatic catalysis; verify zygosity and inheritance pattern.",
        "Confirm whether variant is somatic or germline before clinical interpretation.",
        "Refer to specialist genetic counseling for functional follow-up."
      ]
    },
    "Q531*": {
      tier: "Pathogenic",
      score: 94,
      mechType: "gof",
      mechLabel: "Gain-of-Function (C-Tail Truncation)",
      codonChange: "CAG → TAG (c.1591C>T)",
      variantId: "Somatic Oncogenic Truncation (Colon Carcinoma)",
      classification: "Nonsense Variant (C-Terminal Truncation)",
      diseaseLink: "Oncogenic Constitutive SRC Activation (Colorectal Cancer)",
      alphaMissense: null,
      mechanism:
        "Introduces a premature stop codon immediately after Tyr530, truncating residues 531–536 required for CSK recognition and C-terminal negative regulation, promoting constitutive activation.",
      recommendations: [
        "If found in tumor profiling, evaluate alongside colorectal/solid-tumor oncogenic driver panels.",
        "Assess potential clinical trial eligibility for SRC-family tyrosine kinase inhibitors (e.g., dasatinib/bosutinib investigational contexts).",
        "Distinguish somatic tumor occurrence from germline hematologic disease."
      ]
    },
    E527Q: {
      tier: "Likely Pathogenic",
      score: 80,
      mechType: "gof",
      mechLabel: "Probable Gain-of-Function",
      codonChange: "GAG → CAG (c.1579G>C)",
      variantId: "rs879255268 (Alternate Allele)",
      classification: "Missense Variant",
      diseaseLink: "Same hotspot codon as THC6 (E527K)",
      alphaMissense: 0.892,
      mechanism:
        "Reported in our Task 1 dbSNP lookup as the second allele at rs879255268 (GAG→CAG). Removes the negative charge of Glu527 adjacent to Tyr530, likely weakening autoinhibitory tail docking, though less drastic electrostatically than E527K.",
      recommendations: [
        "Correlate closely with platelet counts, bleeding history, and family segregation studies.",
        "Perform functional phosphorylation assays or hematology review before definitive pathogenic reclassification.",
        "Consider genetic counseling given proximity to established autosomal dominant THC6 locus."
      ]
    },
    Y530F: {
      tier: "Likely Pathogenic",
      score: 86,
      mechType: "gof",
      mechLabel: "Gain-of-Function (Unphosphorylatable Y530)",
      codonChange: "TAT → TTT (c.1589A>T)",
      variantId: "Constitutive Activation Site Variant",
      classification: "Missense Variant (Gain-of-Function)",
      diseaseLink: "Constitutive SRC Kinase Activation",
      alphaMissense: 0.915,
      mechanism:
        "Removes the hydroxyl phosphorylation acceptor on inhibitory Tyr530, preventing CSK-mediated phosphorylation and SH2-domain tail docking, resulting in constitutive kinase activation.",
      recommendations: [
        "Evaluate for gain-of-function hematologic (platelet) or oncogenic signaling phenotypes depending on germline vs. somatic context.",
        "Confirm with clinical molecular laboratory and hematology/oncology specialist."
      ]
    },
    Q529E: {
      tier: "Uncertain",
      score: 52,
      mechType: null,
      mechLabel: "Uncertain Mechanism (VUS)",
      codonChange: "CAG → GAG (c.1585C>G)",
      variantId: "ClinVar RCV003313872.2",
      classification: "Missense Variant (VUS)",
      diseaseLink: "Submitted for Thrombocytopenia 6 — Uncertain Significance",
      alphaMissense: 0.56,
      mechanism:
        "Located in the C-terminal regulatory tail next to Tyr530, but Glutamine→Glutamate preserves polarity and lacks sufficient functional or pedigree segregation proof to confirm pathogenicity.",
      recommendations: [
        "Do not make irreversible clinical decisions based solely on a Variant of Uncertain Significance (VUS).",
        "Monitor periodic ClinVar re-classifications and consider parental/family segregation testing if clinically indicated.",
        "Evaluate standard hematologic markers independently of genotype."
      ]
    },
    A34P: {
      tier: "Uncertain",
      score: 45,
      mechType: null,
      mechLabel: "Uncertain (Unique Domain)",
      codonChange: "GCC → CCC (chr20:37384253 G>C)",
      variantId: "ClinVar VUS (Unique Domain)",
      classification: "Missense Variant (VUS)",
      diseaseLink: "ClinVar Uncertain Significance",
      alphaMissense: 0.28,
      mechanism:
        "Resides in the variable N-terminal Unique domain (pLDDT ~44), outside catalytic and regulatory switches, though Proline introduces backbone rigidity.",
      recommendations: [
        "Manage clinically based on phenotype rather than variant status alone.",
        "Re-check ClinVar periodically for updated population frequency or functional evidence."
      ]
    },
    S43N: {
      tier: "Likely Benign",
      score: 24,
      mechType: null,
      mechLabel: "Neutral / Tolerated",
      codonChange: "AGC → AAC (in-silico reference test)",
      variantId: "Unique Domain Reference Variant",
      classification: "Missense Variant (Conservative Polar)",
      diseaseLink: "No established disease association",
      alphaMissense: 0.11,
      mechanism:
        "Conservative polar substitution (Ser→Asn) inside the poorly conserved, disordered Unique domain (20–83) with no overlap with SH3, SH2, kinase, or C-tail regulatory sites.",
      recommendations: [
        "Unlikely to cause Thrombocytopenia 6 or impair SRC tyrosine kinase activity.",
        "Routine clinical care; investigate alternative genetic causes if patient has unexplained thrombocytopenia."
      ]
    },
    A56G: {
      tier: "Benign",
      score: 12,
      mechType: null,
      mechLabel: "Benign Polymorphism",
      codonChange: "GCC → GGC (in-silico benign benchmark)",
      variantId: "Variable Domain Benign Benchmark",
      classification: "Missense Variant (Conservative Small Aliphatic)",
      diseaseLink: "No established disease association",
      alphaMissense: 0.06,
      mechanism:
        "Minimal physicochemical shift (Alanine→Glycine) in the low-constraint, intrinsically disordered N-terminal Unique domain (residues 20–83), far from all conserved binding and catalytic sites.",
      recommendations: [
        "Predicted harmless polymorphism; no SRC-specific clinical surveillance required.",
        "If bleeding symptoms exist, evaluate other hereditary platelet disorder genes."
      ]
    }
  },

  // Task 2: GTEx Human Tissue Expression (from PDF)
  expression: {
    source: "GTEx Portal (Adult GTEx • ENSG00000197122.13)",
    maleHighest: { tissue: "Bladder", tpm: 59.91 },
    femaleHighest: { tissue: "Bladder", tpm: 65.66 },
    maleLowest: { tissue: "Skeletal muscle", tpm: 1.28 },
    femaleLowest: { tissue: "Skeletal muscle", tpm: 1.267 },
    interpretation:
      "SRC expression is strongly tissue-dependent across both sexes, peaking in Bladder (65.66 TPM in females vs. 59.91 TPM in males) and dropping lowest in Skeletal muscle (1.267 TPM in females vs. 1.280 TPM in males). Overall patterns are highly consistent between sexes, with only minor sex-specific differences."
  },

  // Tasks 3 & 4: Homologs (NCBI BLASTP) + UniProt Align Identity Matrix (from PDF)
  homologs: [
    { species: "Homo sapiens", common: "Human (Query)", accession: "NP_005408.1", uniprot: "P12931", blastIdentity: "100.00%", queryCover: "100%", eValue: "0.0", alignMatrixHuman: "100.00%" },
    { species: "Mus musculus", common: "Mouse", accession: "NP_001399611.1", uniprot: "P05480-1", blastIdentity: "97.79%", queryCover: "100%", eValue: "0.0", alignMatrixHuman: "99.25%" },
    { species: "Rattus norvegicus", common: "Rat", accession: "NP_001418422.1", uniprot: "Q9WUD9-2", blastIdentity: "97.79%", queryCover: "100%", eValue: "0.0", alignMatrixHuman: "99.25%" },
    { species: "Danio rerio", common: "Zebrafish", accession: "NP_001003837.3", uniprot: "Q1JPZ3", blastIdentity: "82.81%", queryCover: "100%", eValue: "0.0", alignMatrixHuman: "83.80%" },
    { species: "Drosophila melanogaster", common: "Fruit Fly", accession: "NP_476849.1", uniprot: "Q9V9J3", blastIdentity: "60.49%", queryCover: "83%", eValue: "0.0", alignMatrixHuman: "57.14%" },
    { species: "Caenorhabditis elegans", common: "Roundworm", accession: "NP_001364774.1", uniprot: "G5EE56", blastIdentity: "56.02%", queryCover: "83%", eValue: "0.0", alignMatrixHuman: "52.06%" }
  ],

  // Task 5: Primer Design & Validation (from PDF)
  primers: {
    template: "NM_001412682.1 (Mouse Src homolog, transcript variant 3, mRNA)",
    tools: "NCBI Primer-BLAST, OligoCalc, UCSC In-Silico PCR",
    pairName: "Primer Pair 3",
    forward: { seq: "ACAGTGCTAGCCACCGAATA", length: 20, gc: "50.00%", tm: "58.81 °C", selfComp: "2.00" },
    reverse: { seq: "TCCTTGGGCTTGCTCTTGTT", length: 20, gc: "50.00%", tm: "59.81 °C", selfComp: "2.00" },
    validationSummary:
      "Specific to intended target template; ideal balanced 50% GC content on both strands; close melting temperatures (ΔTm = 1.00 °C) ensuring uniform annealing; checked in OligoCalc and UCSC In-Silico PCR for low self-dimer/hairpin risk."
  },

  // Task 7: Phylogenetic Tree (from PDF)
  phylogeny: {
    tool: "MEGA12 (Neighbor-Joining Method • 1,000 Bootstrap Replicates)",
    branchLengthSum: "1.044",
    clusters: [
      "Mus musculus and Rattus norvegicus form the tightest sister pair (84% bootstrap).",
      "Homo sapiens clusters directly with the rodent clade (100% bootstrap), confirming high mammalian SRC conservation.",
      "Danio rerio (Zebrafish) joins the vertebrate super-cluster.",
      "Drosophila melanogaster branches separately outside vertebrates.",
      "Caenorhabditis elegans is the most evolutionarily distant outgroup."
    ]
  },

  // Task 8: Promoter Motifs (from PDF)
  motifs: [
    { id: "Motif 1", consensus: "TTTATACAT", width: 9, note: "AT-rich TATA-like core promoter element conserved across aligned homolog promoters." },
    { id: "Motif 2", consensus: "AAACGTG", width: 7, note: "E-box / bHLH-like transcription factor binding motif (CACGTG/AACGTG family)." },
    { id: "Motif 3", consensus: "AAACATGGAA", width: 10, note: "Conserved 10-bp upstream regulatory motif identified via MEME Suite (Bayes threshold 9.21)." }
  ],

  // Part 2: Novel Bioinformatics Tool Discovery (AlphaFold DB + AlphaMissense)
  novelTool: {
    name: "AlphaFold DB (AF-P12931-F1) + AlphaMissense Deep-Learning Predictor",
    taskUpgraded: "Task 1 & Task 6 — Structural Mutation Impact & Binding-Site Geometry",
    standardToolsCompared: "UniProt Variant Annotations, dbSNP, and 1D Clustal Omega Sequence Alignment",
    whatItDoes:
      "Predicts the full 3D atomic coordinates of all 536 residues of human SRC (4,214 atoms, per-residue pLDDT confidence) and uses AlphaMissense deep structural embeddings to score every possible missense substitution from 0 (benign) to 1 (pathogenic).",
    addedValue:
      "Standard 1D alignments cannot reveal 3D spatial contacts between distant domains. AlphaFold reveals how the C-terminal tail (E527–Y530) physically folds back to dock onto the SH2 domain, explaining why E527K (AlphaMissense = 0.9828) activates the kinase despite sitting outside the catalytic core—while showing that N-terminal Unique domain residues (pLDDT < 50) are intrinsically disordered and tolerate benign substitutions."
  }
};