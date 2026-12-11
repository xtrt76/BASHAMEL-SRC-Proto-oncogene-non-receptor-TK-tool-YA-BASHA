// ============================================================================
// BASHAMEL SRC Diagnostic Engine + Stained Slide UI + Dual-Mode AI Assistant
// ============================================================================

const AA_INFO = {
  A: { name: "Alanine", group: "nonpolar", resClass: "hyd", charge: 0, size: 1 },
  R: { name: "Arginine", group: "positive", resClass: "bas", charge: 1, size: 4 },
  N: { name: "Asparagine", group: "polar", resClass: "pol", charge: 0, size: 2 },
  D: { name: "Aspartate", group: "negative", resClass: "aci", charge: -1, size: 2 },
  C: { name: "Cysteine", group: "special", resClass: "spc", charge: 0, size: 2 },
  Q: { name: "Glutamine", group: "polar", resClass: "pol", charge: 0, size: 3 },
  E: { name: "Glutamate", group: "negative", resClass: "aci", charge: -1, size: 3 },
  G: { name: "Glycine", group: "special", resClass: "spc", charge: 0, size: 0 },
  H: { name: "Histidine", group: "positive", resClass: "bas", charge: 0.5, size: 3 },
  I: { name: "Isoleucine", group: "nonpolar", resClass: "hyd", charge: 0, size: 3 },
  L: { name: "Leucine", group: "nonpolar", resClass: "hyd", charge: 0, size: 3 },
  K: { name: "Lysine", group: "positive", resClass: "bas", charge: 1, size: 4 },
  M: { name: "Methionine", group: "nonpolar", resClass: "hyd", charge: 0, size: 3 },
  F: { name: "Phenylalanine", group: "aromatic", resClass: "aro", charge: 0, size: 4 },
  P: { name: "Proline", group: "special", resClass: "spc", charge: 0, size: 2 },
  S: { name: "Serine", group: "polar", resClass: "pol", charge: 0, size: 1 },
  T: { name: "Threonine", group: "polar", resClass: "pol", charge: 0, size: 2 },
  W: { name: "Tryptophan", group: "aromatic", resClass: "aro", charge: 0, size: 5 },
  Y: { name: "Tyrosine", group: "aromatic", resClass: "aro", charge: 0, size: 4 },
  V: { name: "Valine", group: "nonpolar", resClass: "hyd", charge: 0, size: 2 },
  "*": { name: "Stop Codon", group: "stop", resClass: "spc", charge: 0, size: 0 }
};

const THREE_TO_ONE = {
  ALA: "A", ARG: "R", ASN: "N", ASP: "D", CYS: "C", GLN: "Q", GLU: "E",
  GLY: "G", HIS: "H", ILE: "I", LEU: "L", LYS: "K", MET: "M", PHE: "F",
  PRO: "P", SER: "S", THR: "T", TRP: "W", TYR: "Y", VAL: "V", TER: "*", STOP: "*"
};

const TIER_ORDER = [
  { name: "Benign", cls: "t-b" },
  { name: "Likely Benign", cls: "t-lb" },
  { name: "Uncertain", cls: "t-vus" },
  { name: "Likely Pathogenic", cls: "t-lp" },
  { name: "Pathogenic", cls: "t-p" }
];

let lastAnalysis = null;

// ---------------- PARSER ----------------
function parseMutation(rawInput) {
  const cleaned = rawInput.trim().replace(/^p\./i, "");

  let match = cleaned.match(/^([A-Za-z]{1,4})\s*(\d{1,3})\s*([A-Za-z*]{1,4}|fs)$/i);
  if (match) return normalizeParsed(match[1], parseInt(match[2], 10), match[3]);

  match = cleaned.match(/(?:pos(?:ition)?\s*)?(\d{1,3})\s*[:\-]?\s*([A-Za-z]{1,3})\s*(?:->|→|>|to)\s*([A-Za-z*]{1,4}|fs)/i);
  if (match) return normalizeParsed(match[2], parseInt(match[1], 10), match[3]);

  return { error: "Unrecognized format. Try E527K, p.E527K, position 527: E->K, or Q531*." };
}

function normalizeParsed(wtRaw, pos, altRaw) {
  const toOne = (code) => {
    const up = code.toUpperCase();
    if (up === "FS") return "FS";
    if (up.length === 1 && AA_INFO[up]) return up;
    if (THREE_TO_ONE[up]) return THREE_TO_ONE[up];
    return null;
  };

  const wt = toOne(wtRaw);
  const alt = toOne(altRaw);
  if (!wt || wt === "*" || wt === "FS") return { error: `Invalid wild-type amino acid: "${wtRaw}".` };
  if (!alt) return { error: `Invalid mutant amino acid: "${altRaw}".` };
  if (pos < 1 || pos > SRC_DATA.gene.length) {
    return { error: `Position ${pos} is out of range for human SRC (1–${SRC_DATA.gene.length} aa).` };
  }

  const canonicalWt = SRC_DATA.gene.sequence[pos - 1];
  const key = `${canonicalWt}${pos}${alt === "FS" ? "fs" : alt}`;
  return {
    inputWt: wt,
    canonicalWt,
    wtMismatch: wt !== canonicalWt,
    pos,
    alt,
    label: `${canonicalWt}${pos}${alt === "FS" ? "fs" : alt}`,
    key
  };
}

// ---------------- 5-TIER DIAGNOSTIC ENGINE ----------------
function getDomainAt(pos) {
  return (
    SRC_DATA.domains.find((d) => pos >= d.start && pos <= d.end) || {
      name: "Inter-domain Region",
      short: "Inter",
      cssClass: "d-linker",
      conservation: "Moderately conserved",
      plddt: 70,
      role: "Linker region between structured SRC modules."
    }
  );
}

function getSiteAt(pos) {
  return SRC_DATA.functionalSites.find((s) => pos >= s.start && pos <= s.end) || null;
}

function getAlignmentWindowForPos(pos) {
  for (const site of SRC_DATA.functionalSites) {
    if (site.alignmentWindow) {
      const start = site.alignmentWindow.startPos;
      const end = start + site.alignmentWindow.rows[0].seq.length - 1;
      if (pos >= start && pos <= end) return site.alignmentWindow;
    }
  }
  return null;
}

function scorePhysicochemical(wt, alt) {
  if (alt === "*" || alt === "FS") return { delta: 35, note: "Truncating alteration disrupting downstream protein sequence." };
  if (wt === alt) return { delta: -45, note: "Synonymous change — identical amino acid retained." };
  const a = AA_INFO[wt];
  const b = AA_INFO[alt];
  let pts = 8;
  const notes = [];

  if (a.charge !== 0 && b.charge !== 0 && Math.sign(a.charge) !== Math.sign(b.charge)) {
    pts += 22;
    notes.push(`Opposite electrostatic charge reversal (${a.name} → ${b.name})`);
  } else if (a.charge !== b.charge) {
    pts += 14;
    notes.push(`Charge alteration (${a.name} → ${b.name})`);
  }

  if (a.group !== b.group) {
    pts += 10;
    notes.push(`Chemical class shift (${a.group} → ${b.group})`);
  } else {
    notes.push(`Conservative chemical group (${a.group})`);
  }

  if (wt === "P" || alt === "P" || wt === "G" || alt === "C") {
    pts += 10;
    notes.push("Involves structurally sensitive residue (Pro/Gly/Cys)");
  }

  if (Math.abs(a.size - b.size) >= 3) {
    pts += 8;
    notes.push("Large steric side-chain volume change");
  }

  return { delta: pts, note: notes.join("; ") + "." };
}

function tierFromScore(score) {
  if (score >= 88) return "Pathogenic";
  if (score >= 70) return "Likely Pathogenic";
  if (score >= 40) return "Uncertain";
  if (score >= 20) return "Likely Benign";
  return "Benign";
}

function tierClassFor(tier) {
  switch (tier) {
    case "Pathogenic": return "t-p";
    case "Likely Pathogenic": return "t-lp";
    case "Uncertain": return "t-vus";
    case "Likely Benign": return "t-lb";
    default: return "t-b";
  }
}

function analyzeMutation(rawInput) {
  const parsed = parseMutation(rawInput);
  if (parsed.error) return parsed;

  const domain = getDomainAt(parsed.pos);
  const site = getSiteAt(parsed.pos);
  const alignmentWindow = getAlignmentWindowForPos(parsed.pos);
  const curated = SRC_DATA.knownVariants[parsed.key];

  if (curated) {
    return {
      ...parsed,
      domain,
      site,
      alignmentWindow,
      isCurated: true,
      tier: curated.tier,
      score: curated.score,
      mechType: curated.mechType,
      mechLabel: curated.mechLabel,
      codonChange: curated.codonChange,
      variantId: curated.variantId,
      classification: curated.classification,
      diseaseLink: curated.diseaseLink,
      alphaMissense: curated.alphaMissense,
      evidence: [
        `Curated Database Match (${curated.variantId}): ${curated.diseaseLink}.`,
        `Mechanism: ${curated.mechanism}`,
        `Domain Context: ${domain.name} (${domain.start}–${domain.end} aa; ${domain.conservation}; AlphaFold pLDDT ≈ ${domain.plddt}).`,
        site
          ? `Functional Site Hit: ${site.name} (${site.motif}) — ${site.conservation}. ${site.evidence}`
          : `Evolutionary Constraint: Mammalian SRC shares 97.79% BLASTP identity (99.25% Clustal) across Human/Mouse/Rat; ${domain.conservation} in this module.`,
        curated.alphaMissense !== null
          ? `Part 2 Novel AI Layer (AlphaMissense): Score ${curated.alphaMissense.toFixed(4)} / 1.000.`
          : "Part 2 Novel AI Layer (AlphaFold 3D): Truncates C-terminal structural switch required for autoinhibition."
      ],
      recommendations: curated.recommendations
    };
  }

  // Dynamic Rule-Based Scoring for Any Novel SRC Variant (1–536)
  let score = 20;
  const evidence = [];
  let classification = "Missense Variant (In-Silico Predicted)";
  let mechType = null;
  let mechLabel = "In-Silico Evaluation";

  if (parsed.alt === parsed.canonicalWt) {
    score = 5;
    classification = "Synonymous (Silent) Substitution";
    mechLabel = "Silent / Neutral";
    evidence.push("Wild-type and mutant amino acids are identical; protein primary sequence is unchanged.");
  } else if (parsed.alt === "*" || parsed.alt === "FS") {
    classification = parsed.alt === "*" ? "Nonsense (Truncating) Variant" : "Frameshift Variant";
    if (parsed.pos >= 524) {
      score = 91;
      mechType = "gof";
      mechLabel = "Probable Gain-of-Function (C-Tail Loss)";
      evidence.push("Truncates the C-terminal negative regulatory tail (residues 524–536), risking loss of Tyr530 autoinhibition and constitutive SRC activation.");
    } else {
      score = 93;
      mechType = "lof";
      mechLabel = "Loss-of-Function (Truncation / NMD)";
      evidence.push(`Premature truncation at residue ${parsed.pos} eliminates downstream catalytic/regulatory domains or triggers nonsense-mediated decay.`);
    }
  } else {
    if (domain.conservation === "Highly conserved") {
      score += 28;
      evidence.push(`Located in ${domain.name} (${domain.start}–${domain.end} aa), a highly conserved functional module (AlphaFold pLDDT ≈ ${domain.plddt}).`);
    } else if (domain.conservation === "Moderately conserved") {
      score += 14;
      evidence.push(`Located in ${domain.name} (${domain.start}–${domain.end} aa), showing moderate cross-species conservation.`);
    } else {
      score -= 8;
      evidence.push(`Located in the variable, intrinsically disordered ${domain.name} (${domain.start}–${domain.end} aa; AlphaFold pLDDT ≈ ${domain.plddt}), which tolerates sequence variation.`);
    }

    if (site) {
      const siteBoost = site.conservation === "Highly conserved" ? 32 : 24;
      score += siteBoost;
      evidence.push(`DIRECT HIT on ${site.name} (${site.motif} — ${site.conservation}): ${site.evidence}`);
      if (parsed.pos >= 524) {
        mechType = "gof";
        mechLabel = "Suspected Gain-of-Function (Autoinhibition)";
      } else {
        mechType = "lof";
        mechLabel = "Suspected Loss-of-Function (Catalytic)";
      }
    } else {
      evidence.push("No direct overlap with the core ATP-binding P-loop (276–284), catalytic K298, active site D389, or Y530 switch.");
    }

    const phys = scorePhysicochemical(parsed.canonicalWt, parsed.alt);
    score += phys.delta;
    evidence.push(`Biochemical Shift: ${phys.note}`);
    evidence.push(
      "Tissue Context (GTEx): SRC is broadly expressed with highest levels in Bladder (59.91–65.66 TPM) and lowest in Skeletal muscle (1.267–1.280 TPM), alongside strong megakaryocyte/platelet signaling."
    );
  }

  score = Math.max(4, Math.min(96, Math.round(score)));
  const tier = tierFromScore(score);

  const recommendations =
    tier === "Pathogenic" || tier === "Likely Pathogenic"
      ? [
          "Validate variant via certified clinical sequencing and check ClinVar/gnomAD for newly published case reports.",
          "Assess whether mutation disrupts C-terminal autoinhibition (gain-of-function → THC6 hematology workup) or catalytic kinase activity (loss-of-function).",
          "Consider genetic counseling and functional phosphorylation studies before definitive clinical action."
        ]
      : tier === "Uncertain"
      ? [
          "Classify as Variant of Uncertain Significance (VUS); avoid standalone clinical action based solely on in-silico prediction.",
          "Evaluate family segregation, platelet counts/morphology, and future ClinVar updates.",
          "Check 3D structural neighborhood in AlphaFold DB (AF-P12931-F1) for potential allosteric contacts."
        ]
      : [
          "Low predicted impact on SRC catalytic activity and C-terminal regulation.",
          "Unlikely to explain Thrombocytopenia 6; investigate other hereditary thrombocytopenia genes if patient is symptomatic."
        ];

  return {
    ...parsed,
    domain,
    site,
    alignmentWindow,
    isCurated: false,
    tier,
    score,
    mechType,
    mechLabel,
    codonChange: "Novel / User-Entered Protein Variant",
    variantId: "In-Silico Multi-Evidence Evaluation",
    classification,
    diseaseLink:
      parsed.pos >= 524
        ? "Potential C-Terminal Regulatory Switch Effect (THC6 / Oncogenic Risk)"
        : "General SRC Structure-Function Evaluation",
    alphaMissense: Number((score / 100).toFixed(2)),
    evidence,
    recommendations
  };
}

// ---------------- UI HELPERS ----------------
function renderAlignmentStrip(windowData, highlightPos = null) {
  const len = windowData.rows[0].seq.length;
  const colConservation = [];

  for (let i = 0; i < len; i++) {
    const colChars = windowData.rows.map((r) => r.seq[i]);
    const counts = {};
    colChars.forEach((c) => { counts[c] = (counts[c] || 0) + 1; });
    const maxCount = Math.max(...Object.values(counts));
    const ratio = maxCount / colChars.length;
    if (ratio === 1) colConservation.push("v5");
    else if (ratio >= 0.8) colConservation.push("v4");
    else if (ratio >= 0.65) colConservation.push("v3");
    else if (ratio >= 0.5) colConservation.push("v2");
    else colConservation.push("");
  }

  const rowsHtml = windowData.rows
    .map((row) => {
      const cells = row.seq
        .split("")
        .map((ch, idx) => {
          const resClass = AA_INFO[ch]?.resClass || "spc";
          const isHit = highlightPos !== null && windowData.startPos + idx === highlightPos ? " hit" : "";
          return `<span class="res ${resClass}${isHit}" title="${row.species} • Pos ${windowData.startPos + idx}: ${ch}">${ch}</span>`;
        })
        .join("");

      return `
        <div class="aln-row">
          <span class="aln-label"><i>${row.species}</i> (${row.id.split(".")[0]})</span>
          ${cells}
        </div>`;
    })
    .join("");

  const convBars = colConservation.map((v) => `<i class="${v}" title="Column conservation"></i>`).join("");

  return `
    <div class="aln-block">
      <h4>${windowData.title}</h4>
      <div class="aln-wrap">
        ${rowsHtml}
        <div class="conv">${convBars}</div>
      </div>
    </div>`;
}

function colorizeMotif(seq) {
  return seq
    .split("")
    .map((nt) => `<span class="n${nt}">${nt}</span>`)
    .join("");
}

function renderDomainBar() {
  const bar = document.getElementById("domainBar");
  const legend = document.getElementById("domainLegend");
  bar.innerHTML = "";
  legend.innerHTML = "";

  const total = SRC_DATA.gene.length;
  SRC_DATA.domains.forEach((d) => {
    const widthPct = (((d.end - d.start + 1) / total) * 100).toFixed(2);
    const seg = document.createElement("div");
    seg.className = `domain-seg ${d.cssClass}`;
    seg.style.width = `${widthPct}%`;
    seg.title = `${d.name} (${d.start}–${d.end} aa): ${d.role}`;
    seg.textContent = Number(widthPct) > 6 ? d.short : "";
    bar.appendChild(seg);

    const item = document.createElement("div");
    item.className = "legend-item";
    item.innerHTML = `<span class="legend-dot ${d.cssClass}"></span><span>${d.short} (${d.start}–${d.end})</span>`;
    legend.appendChild(item);
  });
}

function renderParseChips(res) {
  const box = document.getElementById("parseChips");
  if (!res || res.error) {
    box.innerHTML = "";
    return;
  }
  const altName = res.alt === "FS" ? "Frameshift" : AA_INFO[res.alt]?.name || res.alt;
  box.innerHTML = `
    <span class="chip plain">Parsed:</span>
    <span class="chip">WT: ${res.canonicalWt} (${AA_INFO[res.canonicalWt].name})</span>
    <span class="chip">Pos: ${res.pos} / ${SRC_DATA.gene.length}</span>
    <span class="chip">Alt: ${res.alt} (${altName})</span>
    <span class="chip">${res.domain.short}</span>
    ${res.site ? `<span class="chip">${res.site.name}</span>` : ""}
  `;
}

function updatePin(res) {
  const pin = document.getElementById("mutationPin");
  const pinText = document.getElementById("mutationPinText");
  const pinLabel = document.getElementById("pinLabel");
  const pct = Math.max(2, Math.min(98, (res.pos / SRC_DATA.gene.length) * 100));
  pin.style.left = `${pct.toFixed(1)}%`;
  pinText.textContent = res.label;
  pinLabel.textContent = `Residue ${res.canonicalWt}${res.pos} → ${res.domain.name} (${res.domain.conservation})`;
}

function renderResult(res) {
  const container = document.getElementById("resultContainer");
  renderParseChips(res);

  if (res.error) {
    container.innerHTML = `<div class="error-box"><strong>Input Error:</strong> ${res.error}</div>`;
    return;
  }

  lastAnalysis = res;
  updatePin(res);

  const tClass = tierClassFor(res.tier);
  const mismatchHtml = res.wtMismatch
    ? `<div class="warn-box">
        <strong>Wild-Type Auto-Correction:</strong> You entered <code>${res.inputWt}${res.pos}${res.alt}</code>,
        but canonical human SRC (<code>NP_005408.1</code> / <code>P12931</code>) has
        <strong>${AA_INFO[res.canonicalWt].name} (${res.canonicalWt})</strong> at position ${res.pos}.
        Analysis below reflects verified position <strong>${res.label}</strong>.
      </div>`
    : "";

  const mechBadge = res.mechType
    ? `<span class="mech ${res.mechType}">${res.mechLabel}</span>`
    : `<span class="chip plain">${res.mechLabel}</span>`;

  const tierScaleHtml = `
    <div class="tier-scale" aria-label="5-tier pathogenicity scale">
      ${TIER_ORDER.map(
        (t) => `<div class="seg ${t.cls} ${t.name === res.tier ? "active" : ""}">${t.name}</div>`
      ).join("")}
    </div>`;

  const alignmentHtml = res.alignmentWindow ? renderAlignmentStrip(res.alignmentWindow, res.pos) : "";

  container.innerHTML = `
    <div class="result-banner ${tClass}">
      ${mismatchHtml}
      <div class="result-top">
        <div>
          <h2 class="verdict-title">
            <svg viewBox="0 0 24 24" aria-hidden="true"><circle cx="12" cy="12" r="10"/></svg>
            <span>${res.tier} — ${res.label}</span>
          </h2>
          <p class="verdict-sub">
            ${res.isCurated ? "✓ Verified Curated Variant Match" : "⚙ Multi-Database In-Silico Prediction"} •
            ${res.diseaseLink} &nbsp; ${mechBadge}
          </p>
        </div>

        <div class="score-meter">
          <div style="display:flex; justify-content:space-between;">
            <span>Pathogenicity Index</span>
            <strong>${res.score} / 100</strong>
          </div>
          <div class="score-bar-track">
            <div class="score-bar-fill" style="width:${res.score}%;"></div>
          </div>
        </div>
      </div>

      ${tierScaleHtml}

      <div class="meta-grid">
        <div class="meta-box">
          <div class="label">Variant Reference</div>
          <div class="val mono">${res.variantId}</div>
        </div>
        <div class="meta-box">
          <div class="label">Variant Class</div>
          <div class="val">${res.classification}</div>
        </div>
        <div class="meta-box">
          <div class="label">Protein Domain</div>
          <div class="val">${res.domain.name}</div>
        </div>
        <div class="meta-box">
          <div class="label">Conservation &amp; AlphaFold</div>
          <div class="val">${res.site ? res.site.conservation : res.domain.conservation} (pLDDT ~${res.domain.plddt})</div>
        </div>
      </div>

      <div class="two-col-detail">
        <div class="detail-panel">
          <h4>Scientific Evidence &amp; Multi-Database Rationale</h4>
          <ul>
            ${res.evidence.map((e) => `<li>${e}</li>`).join("")}
            <li><strong>Codon Details:</strong> <code>${res.codonChange}</code></li>
          </ul>
        </div>
        <div class="detail-panel">
          <h4>Clinical Recommendations &amp; Next Steps</h4>
          <ul>
            ${res.recommendations.map((r) => `<li>${r}</li>`).join("")}
          </ul>
        </div>
      </div>

      ${alignmentHtml}
    </div>
  `;
}

function renderResearchHub() {
  const hub = document.getElementById("researchHubContent");
  const exp = SRC_DATA.expression;
  const pr = SRC_DATA.primers;
  const nv = SRC_DATA.novelTool;
  const atpAlign = SRC_DATA.functionalSites[0].alignmentWindow;
  const activeAlign = SRC_DATA.functionalSites[2].alignmentWindow;

  hub.innerHTML = `
    <!-- Task 1 -->
    <article class="research-card">
      <span class="task-tag">Task 1 • UniProt &amp; dbSNP</span>
      <h3>Disease &amp; Variant Association</h3>
      <p><strong>${SRC_DATA.disease.name}</strong> (${SRC_DATA.disease.omim} • ${SRC_DATA.disease.inheritance})</p>
      <p class="muted">${SRC_DATA.disease.summary}</p>
      <ul>
        <li><strong>Lead Variant:</strong> <code>E527K</code> (<code>VAR_076919</code>, <code>rs879255268</code>)</li>
        <li><strong>Codon Changes:</strong> <code>GAG → AAG</code> (Glu→Lys) &amp; <code>GAG → CAG</code> (Glu→Gln)</li>
        <li><strong>Classification:</strong> Missense Variant — <span class="mech gof">Gain-of-Function</span></li>
      </ul>
    </article>

    <!-- Task 2 -->
    <article class="research-card">
      <span class="task-tag">Task 2 • GTEx Portal</span>
      <h3>Sex-Sorted Human Tissue Expression</h3>
      <div class="bar-row">
        <div class="bar-row-head"><span>Bladder — Female (Highest)</span><strong>${exp.femaleHighest.tpm} TPM</strong></div>
        <div class="bar-track"><div class="bar-fill-female" style="width:100%"></div></div>
      </div>
      <div class="bar-row">
        <div class="bar-row-head"><span>Bladder — Male (Highest)</span><strong>${exp.maleHighest.tpm} TPM</strong></div>
        <div class="bar-track"><div class="bar-fill-male" style="width:91%"></div></div>
      </div>
      <div class="bar-row">
        <div class="bar-row-head"><span>Skeletal Muscle — Male (Lowest)</span><strong>${exp.maleLowest.tpm} TPM</strong></div>
        <div class="bar-track"><div class="bar-fill-male" style="width:4%"></div></div>
      </div>
      <div class="bar-row">
        <div class="bar-row-head"><span>Skeletal Muscle — Female (Lowest)</span><strong>${exp.femaleLowest.tpm} TPM</strong></div>
        <div class="bar-track"><div class="bar-fill-female" style="width:4%"></div></div>
      </div>
      <p class="muted" style="margin-top:10px;">${exp.interpretation}</p>
    </article>

    <!-- Tasks 3 & 4 -->
    <article class="research-card full-span">
      <span class="task-tag">Tasks 3 &amp; 4 • NCBI BLASTP &amp; UniProt Align (Clustal Omega)</span>
      <h3>Cross-Species Homologs &amp; Percent Identity Matrix</h3>
      <div class="table-wrap">
        <table>
          <thead>
            <tr>
              <th>Organism</th>
              <th>RefSeq Protein</th>
              <th>UniProt ID</th>
              <th>BLASTP Identity</th>
              <th>Query Cover</th>
              <th>UniProt Align vs. Human</th>
            </tr>
          </thead>
          <tbody>
            ${SRC_DATA.homologs
              .map(
                (h) => `
              <tr>
                <td><em>${h.species}</em> (${h.common})</td>
                <td class="mono">${h.accession}</td>
                <td class="mono">${h.uniprot}</td>
                <td><strong>${h.blastIdentity}</strong></td>
                <td>${h.queryCover}</td>
                <td>${h.alignMatrixHuman}</td>
              </tr>`
              )
              .join("")}
          </tbody>
        </table>
      </div>
    </article>

    <!-- Task 5 -->
    <article class="research-card">
      <span class="task-tag">Task 5 • Primer-BLAST, OligoCalc &amp; UCSC PCR</span>
      <h3>In-Silico Primer Design &amp; Validation</h3>
      <p class="muted">Template: <code>${pr.template}</code> (${pr.pairName})</p>
      <ul>
        <li><strong>Forward (5'→3'):</strong> <code>${pr.forward.seq}</code><br/>GC: ${pr.forward.gc} | Tm: ${pr.forward.tm} | Self-Comp: ${pr.forward.selfComp}</li>
        <li><strong>Reverse (5'→3'):</strong> <code>${pr.reverse.seq}</code><br/>GC: ${pr.reverse.gc} | Tm: ${pr.reverse.tm} | Self-Comp: ${pr.reverse.selfComp}</li>
      </ul>
      <p class="muted">${pr.validationSummary}</p>
    </article>

    <!-- Task 7 -->
    <article class="research-card">
      <span class="task-tag">Task 7 • MEGA12 Neighbor-Joining</span>
      <h3>Phylogenetic Tree Summary</h3>
      <p class="muted">${SRC_DATA.phylogeny.tool} • Sum of branch lengths: ${SRC_DATA.phylogeny.branchLengthSum}</p>
      <ul>
        ${SRC_DATA.phylogeny.clusters.map((c) => `<li>${c}</li>`).join("")}
      </ul>
    </article>

    <!-- Task 6 Full-Span with Color-Coded MSA Strips -->
    <article class="research-card full-span">
      <span class="task-tag">Task 6 • UniProt Features + Clustal Omega Conservation Strips</span>
      <h3>Binding &amp; Active Site Conservation Across 6 Species</h3>
      <ul>
        ${SRC_DATA.functionalSites
          .slice(0, 3)
          .map(
            (s) =>
              `<li><strong>${s.name} (${s.start === s.end ? s.start : `${s.start}–${s.end}`}):</strong> <code>${s.motif}</code> — <strong>${s.conservation}</strong>. ${s.evidence}</li>`
          )
          .join("")}
      </ul>
      ${renderAlignmentStrip(atpAlign)}
      ${renderAlignmentStrip(activeAlign)}
    </article>

    <!-- Task 8 -->
    <article class="research-card full-span">
      <span class="task-tag">Task 8 • MEME Suite Promoter Analysis</span>
      <h3>Conserved Promoter Motifs (Width 6–10)</h3>
      <div class="motif-pill-row">
        ${SRC_DATA.motifs
          .map(
            (m) => `
          <div class="motif-box">
            <div style="font-size:0.76rem; color:var(--muted);">${m.id} (${m.width} bp)</div>
            <div class="motif-seq">${colorizeMotif(m.consensus)}</div>
            <div style="font-size:0.8rem; color:var(--muted); margin-top:4px;">${m.note}</div>
          </div>`
          )
          .join("")}
      </div>
    </article>

    <!-- Part 2 Novel Tool -->
    <article class="research-card full-span novel-highlight">
      <span class="task-tag">Part 2 • Bioinformatics Tool Discovery Layer</span>
      <h3>${nv.name}</h3>
      <p><strong>Task Upgraded:</strong> ${nv.taskUpgraded} &nbsp;|&nbsp; <strong>Compared Against:</strong> ${nv.standardToolsCompared}</p>
      <p class="muted"><strong>What It Does:</strong> ${nv.whatItDoes}</p>
      <p style="margin-bottom:0;"><strong>Added Insight Beyond Standard Tools:</strong> ${nv.addedValue}</p>
    </article>
  `;
}

function renderTeamFooter() {
  const grid = document.getElementById("teamGrid");
  grid.innerHTML = SRC_DATA.team
    .map(
      (m) => `
    <div class="member-pill">
      <span>${m.name}</span>
      <span class="member-id">${m.id}</span>
    </div>`
    )
    .join("");
}

// ---------------- THEME TOGGLE ----------------
function syncThemeButton() {
  const btn = document.getElementById("themeToggleBtn");
  const isDark = document.documentElement.dataset.theme === "dark";
  btn.textContent = isDark ? "☀ Light Slide" : "☾ Dark Slide";
}

// ---------------- AI ASSISTANT ENGINE ----------------
function appendChatMessage(role, text) {
  const box = document.getElementById("chatMessages");
  const div = document.createElement("div");
  div.className = `msg ${role}`;
  div.textContent = text;
  box.appendChild(div);
  box.scrollTop = box.scrollHeight;
}

function buildBuiltInReply(question) {
  const q = question.toLowerCase();

  const mutMatch = question.match(/\b([A-Za-z]\d{1,3}[A-Za-z*])\b/);
  if (mutMatch) {
    const res = analyzeMutation(mutMatch[1]);
    if (!res.error) {
      renderResult(res);
      document.getElementById("mutationInput").value = res.label;
      return (
        `Analyzed ${res.label} (${res.tier} • Score ${res.score}/100):\n` +
        `• Domain: ${res.domain.name} (${res.domain.conservation})\n` +
        `• Mechanism: ${res.mechLabel}\n` +
        `• Evidence: ${res.evidence[0]}\n` +
        `• Details: ${res.evidence[1] || res.domain.role}\n` +
        `• Key Recommendation: ${res.recommendations[0]}`
      );
    }
  }

  if (q.includes("gtex") || q.includes("express") || q.includes("male") || q.includes("female") || q.includes("bladder") || q.includes("muscle")) {
    const e = SRC_DATA.expression;
    return (
      `GTEx Human Tissue Expression for SRC (ENSG00000197122.13):\n` +
      `• Highest (Female): ${e.femaleHighest.tissue} (${e.femaleHighest.tpm} TPM)\n` +
      `• Highest (Male): ${e.maleHighest.tissue} (${e.maleHighest.tpm} TPM)\n` +
      `• Lowest (Male): ${e.maleLowest.tissue} (${e.maleLowest.tpm} TPM)\n` +
      `• Lowest (Female): ${e.femaleLowest.tissue} (${e.femaleLowest.tpm} TPM)\n\n` +
      `Interpretation: ${e.interpretation}`
    );
  }

  if (q.includes("bind") || q.includes("active") || q.includes("conser") || q.includes("276") || q.includes("298") || q.includes("389")) {
    return (
      `SRC Binding & Active Site Conservation (Task 6 — UniProt + Clustal Omega):\n` +
      `1. ATP-Binding P-Loop (276–284, LGQGCFGEV): Moderately conserved — identical in vertebrates, slight variation in fly & C. elegans.\n` +
      `2. ATP-Binding Lysine (K298): Highly conserved — 100% invariant across all 6 species.\n` +
      `3. Active Site Proton Acceptor (D389): Highly conserved — 100% invariant in the HRDL catalytic motif.\n` +
      `4. C-Terminal Regulatory Switch (E527–Y530): Highly conserved — mutations here disrupt autoinhibition and cause THC6.`
    );
  }

  if (q.includes("primer") || q.includes("pcr") || q.includes("gc") || q.includes("tm")) {
    const p = SRC_DATA.primers;
    return (
      `In-Silico Primer Validation (Task 5 — ${p.tools}):\n` +
      `• Template: ${p.template} (${p.pairName})\n` +
      `• Forward (5'→3'): ${p.forward.seq} (GC ${p.forward.gc}, Tm ${p.forward.tm})\n` +
      `• Reverse (5'→3'): ${p.reverse.seq} (GC ${p.reverse.gc}, Tm ${p.reverse.tm})\n` +
      `• Validation: ${p.validationSummary}`
    );
  }

  if (q.includes("tree") || q.includes("phylo") || q.includes("blast") || q.includes("homolog") || q.includes("species") || q.includes("mega")) {
    return (
      `Evolutionary & Homology Findings (Tasks 3, 4 & 7):\n` +
      `• Closest mammals: Mouse & Rat (97.79% BLASTP identity, 99.25% Clustal vs. Human; 84% sister bootstrap; 100% clade bootstrap with Human).\n` +
      `• Zebrafish: 82.81% BLASTP identity (100% cover), grouping inside the vertebrate cluster.\n` +
      `• Fruit Fly (60.49%) & C. elegans (56.02%, most distant outgroup) still preserve key kinase catalytic residues.`
    );
  }

  if (q.includes("motif") || q.includes("promoter") || q.includes("meme")) {
    return (
      `Promoter Motif Logos (Task 8 — MEME Suite, width 6–10):\n` +
      SRC_DATA.motifs.map((m) => `• ${m.id}: ${m.consensus} (${m.width} bp) — ${m.note}`).join("\n")
    );
  }

  if (q.includes("alphafold") || q.includes("alphamissense") || q.includes("part 2") || q.includes("novel") || q.includes("discovery")) {
    const nv = SRC_DATA.novelTool;
    return (
      `Part 2 Novel Bioinformatics Tool: ${nv.name}\n` +
      `• Compared with: ${nv.standardToolsCompared}\n` +
      `• Added Insight: ${nv.addedValue}`
    );
  }

  if (q.includes("limit") || q.includes("eval") || q.includes("accuracy") || q.includes("bias")) {
    return (
      `AI Evaluation & Key Limitations:\n` +
      `1. Educational tool only — not a substitute for certified clinical ACMG/AMP genetic review.\n` +
      `2. Gain-of-function (e.g., E527K causing THC6) and loss-of-function (e.g., kinase-dead K298M) are both deleterious but produce different phenotypes.\n` +
      `3. Protein-level scoring does not capture deep intronic splicing or copy-number changes.\n` +
      `4. Built-in assistant strictly grounds answers in our verified Part 1 & 2 SRC datasets to prevent hallucinations.`
    );
  }

  if (q.includes("thc6") || q.includes("disease") || q.includes("thrombocytopenia") || q.includes("e527k")) {
    const v = SRC_DATA.knownVariants.E527K;
    return (
      `Thrombocytopenia 6 (THC6, OMIM:616937) & SRC E527K:\n` +
      `• Variant: ${v.variantId} | Codon: ${v.codonChange} | AlphaMissense: ${v.alphaMissense}\n` +
      `• Mechanism: ${v.mechanism}\n` +
      `• Clinical Features: Low platelet count, bleeding tendency, defective megakaryopoiesis, bone abnormalities, and myelofibrosis risk (autosomal dominant).`
    );
  }

  if (q.includes("team") || q.includes("group") || q.includes("who")) {
    return (
      `BASHAMEL PHM451 Team (MSA University):\n` +
      SRC_DATA.team.map((m) => `• ${m.name} (${m.id})`).join("\n")
    );
  }

  const currentNote = lastAnalysis
    ? `Currently loaded variant: ${lastAnalysis.label} (${lastAnalysis.tier}, ${lastAnalysis.score}/100). `
    : "";

  return (
    `${currentNote}I can explain any SRC mutation (just type a code like E527K, K298M, D389N, Y530F, or Q529E), ` +
    `compare GTEx male/female expression, summarize BLASTP/Clustal homology, inspect conserved binding sites (276–284, K298, D389), ` +
    `review Primer Pair 3, explain the MEGA12 phylogenetic tree, or discuss our AlphaFold/AlphaMissense Part 2 layer.`
  );
}

async function queryOptionalLiveLLM(question, provider, apiKey) {
  const systemPrompt =
    `You are BASHAMEL AI, a scientific bioinformatics assistant for MSA University PHM451 studying human SRC (UniProt P12931, NP_005408.1, 536 aa). ` +
    `Use these verified group results: Disease=Thrombocytopenia 6 (THC6, E527K, rs879255268, VAR_076919, AlphaMissense 0.9828); ` +
    `GTEx highest=Bladder (F:65.66, M:59.91 TPM), lowest=Skeletal muscle (M:1.280, F:1.267 TPM); ` +
    `BLASTP homologs=Mouse/Rat 97.79%, Zebrafish 82.81%, Fly 60.49%, C. elegans 56.02%; ` +
    `Binding sites=ATP loop 276-284 (moderately conserved), K298 (highly conserved), active D389 (highly conserved); ` +
    `Primers=F:ACAGTGCTAGCCACCGAATA / R:TCCTTGGGCTTGCTCTTGTT (GC 50%, Tm 58.81/59.81°C); ` +
    `Current analyzed variant=${lastAnalysis ? `${lastAnalysis.label} (${lastAnalysis.tier})` : "E527K"}. ` +
    `Answer concisely with scientific rigor.`;

  if (provider === "gemini") {
    const url = `https://generativelanguage.googleapis.com/v1beta/models/gemini-2.5-flash:generateContent?key=${encodeURIComponent(apiKey)}`;
    const resp = await fetch(url, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        contents: [{ role: "user", parts: [{ text: `${systemPrompt}\n\nUser question: ${question}` }] }]
      })
    });
    if (!resp.ok) throw new Error(`Gemini HTTP ${resp.status}`);
    const data = await resp.json();
    return data.candidates?.[0]?.content?.parts?.[0]?.text || buildBuiltInReply(question);
  }

  if (provider === "openai") {
    const resp = await fetch("https://api.openai.com/v1/chat/completions", {
      method: "POST",
      headers: {
        "Content-Type": "application/json",
        Authorization: `Bearer ${apiKey}`
      },
      body: JSON.stringify({
        model: "gpt-4o-mini",
        messages: [
          { role: "system", content: systemPrompt },
          { role: "user", content: question }
        ]
      })
    });
    if (!resp.ok) throw new Error(`OpenAI HTTP ${resp.status}`);
    const data = await resp.json();
    return data.choices?.[0]?.message?.content || buildBuiltInReply(question);
  }

  return buildBuiltInReply(question);
}

async function handleChatSubmit(question) {
  if (!question.trim()) return;
  appendChatMessage("user", question);

  const provider = localStorage.getItem("src_ai_provider") || "builtin";
  const apiKey = localStorage.getItem("src_ai_key") || "";

  if (provider !== "builtin" && apiKey) {
    appendChatMessage("bot", "Thinking with live AI...");
    const msgs = document.getElementById("chatMessages");
    const placeholder = msgs.lastElementChild;
    try {
      const reply = await queryOptionalLiveLLM(question, provider, apiKey);
      placeholder.textContent = reply;
    } catch (err) {
      placeholder.textContent =
        `Live API fallback (${err.message}). Using Built-In SRC Engine:\n\n` + buildBuiltInReply(question);
    }
  } else {
    appendChatMessage("bot", buildBuiltInReply(question));
  }
}

function updateAiStatusLabel() {
  const provider = localStorage.getItem("src_ai_provider") || "builtin";
  const hasKey = Boolean(localStorage.getItem("src_ai_key"));
  const statusEl = document.getElementById("aiModeStatus");
  if (provider === "gemini" && hasKey) statusEl.textContent = "Mode: Live Gemini API (Local Key)";
  else if (provider === "openai" && hasKey) statusEl.textContent = "Mode: Live OpenAI API (Local Key)";
  else statusEl.textContent = "Mode: Built-In SRC Research Engine (Offline-Safe)";
}

// ---------------- INITIALIZATION ----------------
document.addEventListener("DOMContentLoaded", () => {
  syncThemeButton();
  renderDomainBar();
  renderResearchHub();
  renderTeamFooter();
  renderResult(analyzeMutation("E527K"));
  updateAiStatusLabel();

  appendChatMessage(
    "bot",
    "Welcome to BASHAMEL SRC Diagnostic AI! I am loaded with your group's complete Part 1 & Part 2 SRC research (UniProt P12931, GTEx, BLASTP, Clustal Omega, Primer-BLAST, MEGA12, MEME, and AlphaFold/AlphaMissense). Ask me any question or type a mutation code like K298M, D389N, or Q529E."
  );

  // Theme Toggle
  document.getElementById("themeToggleBtn").addEventListener("click", () => {
    const next = document.documentElement.dataset.theme === "dark" ? "light" : "dark";
    document.documentElement.dataset.theme = next;
    localStorage.setItem("theme", next);
    syncThemeButton();
  });

  // One-Page Print Report
  document.getElementById("printReportBtn").addEventListener("click", () => {
    window.print();
  });

  // Tabs
  document.querySelectorAll(".tab-btn").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll(".tab-btn").forEach((b) => b.classList.remove("active"));
      document.querySelectorAll(".tab-panel").forEach((p) => p.classList.remove("active"));
      btn.classList.add("active");
      document.getElementById(`tab-${btn.dataset.tab}`).classList.add("active");
    });
  });

  // Mutation Form
  document.getElementById("mutationForm").addEventListener("submit", (e) => {
    e.preventDefault();
    const val = document.getElementById("mutationInput").value;
    renderResult(analyzeMutation(val));
  });

  // Preset Chips
  document.querySelectorAll(".preset-chip").forEach((chip) => {
    chip.addEventListener("click", () => {
      document.getElementById("mutationInput").value = chip.dataset.mut;
      renderResult(analyzeMutation(chip.dataset.mut));
    });
  });

  // AI Drawer Toggle
  const layout = document.querySelector(".workspace-layout");
  const toggleBtn = document.getElementById("toggleChatBtn");
  toggleBtn.addEventListener("click", () => {
    layout.classList.toggle("chat-collapsed");
    toggleBtn.textContent = layout.classList.contains("chat-collapsed")
      ? "✦ Open AI Assistant"
      : "✦ Hide AI Assistant";
  });
  document.getElementById("closeChatBtn").addEventListener("click", () => {
    layout.classList.add("chat-collapsed");
    toggleBtn.textContent = "✦ Open AI Assistant";
  });

  // Chat Form & Quick Chips
  document.getElementById("chatForm").addEventListener("submit", (e) => {
    e.preventDefault();
    const input = document.getElementById("chatInput");
    const text = input.value;
    input.value = "";
    handleChatSubmit(text);
  });

  document.querySelectorAll(".chat-chip").forEach((chip) => {
    chip.addEventListener("click", () => handleChatSubmit(chip.dataset.q));
  });

  // Optional API Key Settings
  const apiPanel = document.getElementById("apiSettingsPanel");
  document.getElementById("apiSettingsToggle").addEventListener("click", () => {
    apiPanel.classList.toggle("hidden");
    document.getElementById("apiProvider").value = localStorage.getItem("src_ai_provider") || "builtin";
    document.getElementById("apiKeyInput").value = localStorage.getItem("src_ai_key") || "";
  });

  document.getElementById("saveApiBtn").addEventListener("click", () => {
    const prov = document.getElementById("apiProvider").value;
    const key = document.getElementById("apiKeyInput").value.trim();
    localStorage.setItem("src_ai_provider", prov);
    if (key) localStorage.setItem("src_ai_key", key);
    else localStorage.removeItem("src_ai_key");
    updateAiStatusLabel();
    apiPanel.classList.add("hidden");
  });

  document.getElementById("clearApiBtn").addEventListener("click", () => {
    localStorage.removeItem("src_ai_provider");
    localStorage.removeItem("src_ai_key");
    document.getElementById("apiProvider").value = "builtin";
    document.getElementById("apiKeyInput").value = "";
    updateAiStatusLabel();
    apiPanel.classList.add("hidden");
  });
});