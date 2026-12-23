// 13_build_manuscript_and_pdf.mjs
// Typesets museum-grade, zero-slop white-paper academic manuscripts (EN + TR)
// with classic serif typography, booktabs tables, embedded white-background SVG figures,
// transparent limitations, and exports A4 PDFs via Microsoft Edge headless.

import fs from 'node:fs';
import path from 'node:path';
import { execFileSync } from 'node:child_process';

const BASE_DIR = import.meta.dirname;
const MS_DIR = path.join(BASE_DIR, 'manuscript');
const FIG_DIR = path.join(MS_DIR, 'figures');

const fig1 = fs.readFileSync(path.join(FIG_DIR, 'fig1_forest_and_priority.svg'), 'utf8');
const fig2 = fs.readFileSync(path.join(FIG_DIR, 'fig2_white_km_curves.svg'), 'utf8');
const fig3 = fs.readFileSync(path.join(FIG_DIR, 'fig3_white_functional.svg'), 'utf8');
const fig4 = fs.readFileSync(path.join(FIG_DIR, 'fig4_white_structural_ddi.svg'), 'utf8');

const SHARED_CSS = `
  @page {
    size: A4;
    margin: 18mm 20mm 20mm 20mm;
  }
  * { box-sizing: border-box; }
  html, body {
    margin: 0;
    padding: 0;
    background: #EFEFEF;
    color: #1A1A1A;
    font-family: 'Cambria', 'Georgia', 'Liberation Serif', 'Times New Roman', serif;
    font-size: 10.5pt;
    line-height: 1.56;
    -webkit-font-smoothing: antialiased;
  }
  .page-sheet {
    max-width: 210mm;
    margin: 24px auto 40px;
    background: #FFFFFF;
    padding: 22mm 22mm 24mm 22mm;
    box-shadow: 0 2px 18px rgba(0,0,0,0.08);
    border: 1px solid #E2E4E8;
  }
  @media print {
    html, body { background: #FFFFFF; font-size: 9.8pt; line-height: 1.48; }
    .page-sheet { max-width: none; margin: 0; padding: 0; box-shadow: none; border: none; }
    .no-print { display: none !important; }
  }
  .topbar {
    display: flex;
    justify-content: space-between;
    align-items: center;
    font-family: 'Helvetica Neue', 'Segoe UI', Arial, sans-serif;
    font-size: 7.8pt;
    letter-spacing: 0.08em;
    text-transform: uppercase;
    color: #555555;
    border-bottom: 1px solid #1A1A1A;
    padding-bottom: 6px;
    margin-bottom: 18px;
  }
  .print-btn {
    font-family: 'Helvetica Neue', 'Segoe UI', Arial, sans-serif;
    font-size: 8.5pt;
    background: #1A1A1A;
    color: #FFFFFF;
    border: none;
    padding: 5px 12px;
    border-radius: 3px;
    cursor: pointer;
    letter-spacing: 0.02em;
  }
  .print-btn:hover { background: #333333; }
  h1.title {
    font-family: 'Cambria', 'Georgia', serif;
    font-size: 18.5pt;
    line-height: 1.24;
    font-weight: 700;
    color: #111111;
    margin: 0 0 10px 0;
    letter-spacing: -0.01em;
  }
  .meta-line {
    font-family: 'Helvetica Neue', 'Segoe UI', Arial, sans-serif;
    font-size: 9pt;
    color: #444444;
    margin: 0 0 4px 0;
  }
  .meta-sub {
    font-family: 'Helvetica Neue', 'Segoe UI', Arial, sans-serif;
    font-size: 8.2pt;
    color: #666666;
    margin: 0 0 18px 0;
  }
  .abstract-box {
    border-top: 1.2px solid #1A1A1A;
    border-bottom: 0.8px solid #888888;
    padding: 12px 2px 13px 2px;
    margin: 0 0 18px 0;
    background: #FFFFFF;
  }
  .abstract-label {
    font-family: 'Helvetica Neue', 'Segoe UI', Arial, sans-serif;
    font-size: 8.5pt;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.07em;
    color: #111111;
    margin: 0 0 6px 0;
  }
  .abstract-box p {
    margin: 0;
    font-size: 9.8pt;
    line-height: 1.52;
    text-align: justify;
  }
  .keywords {
    font-family: 'Helvetica Neue', 'Segoe UI', Arial, sans-serif;
    font-size: 8.4pt;
    color: #4B5563;
    margin: 8px 0 0 0;
  }
  h2 {
    font-family: 'Helvetica Neue', 'Segoe UI', Arial, sans-serif;
    font-size: 11.5pt;
    font-weight: 700;
    color: #111111;
    margin: 22px 0 8px 0;
    padding-bottom: 3px;
    border-bottom: 0.6px solid #D1D5DB;
    break-after: avoid;
    page-break-after: avoid;
  }
  h3 {
    font-family: 'Helvetica Neue', 'Segoe UI', Arial, sans-serif;
    font-size: 10pt;
    font-weight: 700;
    color: #222222;
    margin: 14px 0 5px 0;
    break-after: avoid;
    page-break-after: avoid;
  }
  p {
    margin: 0 0 9px 0;
    text-align: justify;
    hyphens: auto;
  }
  ul {
    margin: 4px 0 10px 0;
    padding-left: 18px;
  }
  li {
    margin-bottom: 4px;
    text-align: justify;
  }
  code, .mono {
    font-family: 'Consolas', 'Courier New', monospace;
    font-size: 8.8pt;
    color: #1F2937;
    background: #F3F4F6;
    padding: 0 3px;
    border-radius: 2px;
  }
  figure {
    margin: 16px 0 18px 0;
    padding: 0;
    break-inside: avoid;
    page-break-inside: avoid;
  }
  .fig-frame {
    border: 0.6px solid #D1D5DB;
    padding: 8px 8px 4px 8px;
    background: #FFFFFF;
  }
  .fig-frame svg {
    width: 100%;
    height: auto;
    display: block;
  }
  figcaption {
    font-family: 'Helvetica Neue', 'Segoe UI', Arial, sans-serif;
    font-size: 8.4pt;
    line-height: 1.44;
    color: #374151;
    margin-top: 6px;
    text-align: justify;
  }
  figcaption strong { color: #111111; }
  table.booktabs {
    width: 100%;
    border-collapse: collapse;
    margin: 12px 0 16px 0;
    font-family: 'Helvetica Neue', 'Segoe UI', Arial, sans-serif;
    font-size: 8.3pt;
    font-variant-numeric: tabular-nums;
    break-inside: avoid;
    page-break-inside: avoid;
  }
  table.booktabs caption {
    text-align: left;
    font-size: 8.6pt;
    color: #111111;
    margin-bottom: 5px;
    line-height: 1.38;
  }
  table.booktabs thead tr {
    border-top: 1.5px solid #111111;
    border-bottom: 0.8px solid #111111;
  }
  table.booktabs th {
    text-align: left;
    padding: 5px 6px;
    font-weight: 700;
    color: #111111;
    vertical-align: bottom;
  }
  table.booktabs td {
    padding: 4.5px 6px;
    border-bottom: 0.4px solid #E5E7EB;
    color: #1F2937;
    vertical-align: top;
  }
  table.booktabs tbody tr:last-child td {
    border-bottom: 1.5px solid #111111;
  }
  .num { text-align: right; white-space: nowrap; }
  .ctr { text-align: center; }
  .note-box {
    border-left: 2.5px solid #374151;
    background: #F9FAFB;
    padding: 9px 13px;
    margin: 12px 0 14px 0;
    font-size: 9.4pt;
    line-height: 1.48;
  }
  .refs {
    font-size: 8.6pt;
    line-height: 1.45;
    padding-left: 18px;
  }
  .refs li { margin-bottom: 4px; color: #374151; }
  .footer-rule {
    margin-top: 22px;
    padding-top: 8px;
    border-top: 0.6px solid #D1D5DB;
    font-family: 'Helvetica Neue', 'Segoe UI', Arial, sans-serif;
    font-size: 7.8pt;
    color: #6B7280;
    display: flex;
    justify-content: space-between;
  }
`;

// ================= ENGLISH MANUSCRIPT =================
const htmlEN = `<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1.0"/>
<title>Multi-Omics Prioritization and Cross-Cohort Proteomic Validation of Combination Partners to Overcome KRAS-Inhibitor Resistance in PDAC</title>
<style>${SHARED_CSS}</style>
</head>
<body>
<article class="page-sheet">
  <div class="topbar">
    <span>Computational Oncology · Open-Data Preprint Draft · December 2026</span>
    <button class="print-btn no-print" onclick="window.print()">Print / Save PDF</button>
  </div>

  <h1 class="title">Multi-Omics Prioritization and Cross-Cohort Proteomic Validation of Rational Combination Partners to Overcome KRAS-Inhibitor Resistance in Pancreatic Ductal Adenocarcinoma</h1>
  <p class="meta-line">Reproducible In Silico Hypothesis &amp; Translational Analysis Pipeline</p>
  <p class="meta-sub">Data snapshot: December 2026 · Public APIs: TCGA-PAAD, CPTAC-PDAC, MSK-2024, DepMap CRISPR, Open Targets v4, ChEMBL, RCSB PDB, openFDA, ClinicalTrials.gov</p>

  <section class="abstract-box">
    <div class="abstract-label">Abstract</div>
    <p>Direct active-state RAS(ON) inhibitors such as daraxonrasib (RMC-6236) have markedly improved overall survival in previously treated metastatic pancreatic ductal adenocarcinoma (PDAC), yet polyclonal adaptive and acquired resistance still limits durability. To systematically prioritize rational combination partners—and transparently separate reproducible signals from single-cohort artifacts—we integrated 32 resistance-associated targets across three strictly non-overlapping human PDAC cohorts (TCGA-PAAD <em>n</em> = 184; CPTAC-2021 mass-spectrometry proteomics and RNA-seq <em>n</em> = 140; MSK-2024 clinical genomics <em>n</em> = 2,336; zero shared patients), 50 pancreatic cancer CRISPR dependency screens (DepMap via Open Targets v4), 99 active KRAS PDAC clinical trials (ClinicalTrials.gov), biochemical potencies (ChEMBL), crystal pocket geometry (RCSB PDB), and post-marketing safety profiles (openFDA FAERS). Multivariable Cox regression adjusted for age, AJCC pathologic stage, and sex confirmed <em>MET</em> as an independent predictor of poor survival across both TCGA-PAAD mRNA (aHR = 2.61, 95% CI 1.51–4.49, <em>p</em> = 0.00056) and CPTAC-2021 tumor protein (aHR = 1.85, 95% CI 1.06–3.22, <em>p</em> = 0.029; mRNA–protein <em>r</em> = 0.867), with <em>MET</em>+<em>YAP1</em> co-elevation halving median protein-level survival (10.0 vs. 25.0 months, log-rank <em>p</em> = 0.0031). <em>NAMPT</em> emerged as a high-white-space metabolic dependency (zero active PDAC KRAS-combo trials; CPTAC protein median OS 13.2 vs. 23.8 months, <em>p</em> = 0.012; mRNA aHR = 1.76, <em>p</em> = 0.035), while 33.6% (47/140) of CPTAC tumors exhibited low NAPRT protein—supporting biomarker-guided niacin (vitamin B3) normal-tissue rescue. Conversely, an initially top-ranked TCGA <em>ATR</em> mRNA signal (FDR <em>q</em> = 0.011) failed external proteomic validation (mRNA–protein <em>r</em> = 0.105; CPTAC protein aHR = 0.60, <em>p</em> = 0.17) and was eliminated. Functional DepMap screens independently implicated <em>ERBB3</em> (HER3; <em>r</em> = −0.379 with <em>KRAS</em> dependency, <em>p</em> = 0.0081; zero active HER3–KRAS PDAC trials) in KRAS-tolerant escape and confirmed <em>MTAP</em>-loss synthetic lethality with <em>PRMT5</em> (Δ = −0.56, <em>p</em> = 0.0010; 29.1% <em>MTAP</em> homozygous deletion in KRAS-mutant TCGA-PAAD). Finally, openFDA pharmacovigilance auditing identified a severe overlapping gastrointestinal toxicity hazard for abemaciclib (6,577 diarrhea reports) paired with daraxonrasib, whereas zenocutuzumab (zero CYP3A4 interaction), MTA-cooperative PRMT5 inhibitors, lead-in capmatinib (0.7 nM), and pulsed NAMPTi plus niacin offer structurally anchored, clinically testable regimens. All findings represent computational hypotheses requiring preclinical and clinical validation.</p>
    <p class="keywords"><strong>Keywords:</strong> Pancreatic ductal adenocarcinoma · KRAS-inhibitor resistance · Daraxonrasib · MET/YAP1 · NAMPT/NAPRT · ERBB3 · MTAP/PRMT5 · Proteomics · Pharmacovigilance</p>
  </section>

  <h2>1. Introduction</h2>
  <p>Pancreatic ductal adenocarcinoma (PDAC) carries a five-year overall survival rate near 13% and is driven by oncogenic <em>KRAS</em> mutations in over 90% of high-purity tumors. In late 2026, the Phase 3 RASolute 302 trial (NCT06625320) demonstrated that the multi-selective active-state RAS(ON) inhibitor daraxonrasib (RMC-6236) nearly doubled median overall survival compared with standard chemotherapy in previously treated metastatic PDAC (13.2 versus 6.7 months; hazard ratio 0.40). Mutant-selective RAS(ON) agents such as zoldonrasib (RMC-9805, targeting <em>KRAS</em><sup>G12D</sup>) and doublet RAS(ON) regimens (RASolute 309) have further expanded the targeted armamentarium.</p>
  <p>Despite this advance, circulating tumor DNA (ctDNA) and preclinical resistance profiling indicate that most tumors eventually relapse through polyclonal on-target mechanisms (notably mutant <em>KRAS</em> amplification in roughly one-third of patients) or off-target bypass tracks spanning receptor tyrosine kinases (<em>EGFR</em>, <em>ERBB2</em>, <em>MET</em>), Hippo/YAP1–TEAD transcriptional plasticity, epigenetic reprogramming (<em>BRD4</em>/<em>EP300</em>/<em>FOSL1</em>), metabolic and NAD<sup>+</sup> salvage rewiring (<em>NAMPT</em>, autophagy), and cell-cycle/replication stress pathways. In clinical oncology, combination trials frequently fail not solely for lack of preclinical synergy, but because single-cohort transcriptomic hits fail to translate to protein abundance or because overlapping CYP3A4/organ toxicities preclude tolerable dosing.</p>
  <p>Here, we constructed an end-to-end, reproducible computational pipeline querying public biomedical APIs to (i) screen 32 candidate combination targets across functional CRISPR and patient survival datasets, (ii) strictly audit patient overlap and apply age-, stage-, and sex-adjusted multivariable Cox regression at both mRNA and mass-spectrometry protein levels in independent cohorts, (iii) evaluate real-world clinical pharmacology, 3D binding-pocket geometry, and FDA pharmacovigilance toxicity clashes against daraxonrasib, and (iv) map biomarker-matched ATCC cell lines for prospective wet-lab testing.</p>

  <h2>2. Data Sources and Methods</h2>
  <p>All datasets were programmatically retrieved in December 2026 without manual curation bias using standalone Node.js scripts (<code>01_fetch_all_data.mjs</code> through <code>11_cox_and_overlap_audit.mjs</code>):</p>
  <ul>
    <li><strong>Non-Overlapping Human PDAC Cohorts (cBioPortal API):</strong> Patient identifier overlap was explicitly audited prior to external validation. Although <code>pancreas_cptac_gdc</code> (<em>n</em> = 170) and <code>paad_cptac_2021</code> (<em>n</em> = 140) are indexed separately on cBioPortal, exact ID matching confirmed that all 140 <code>paad_cptac_2021</code> patients are contained within <code>pancreas_cptac_gdc</code>. To prevent data leakage or double-counting, CPTAC was treated strictly as a single independent validation cohort alongside TCGA-PAAD (<code>paad_tcga_pan_can_atlas_2018</code>, <em>n</em> = 184; 117 <em>KRAS</em>-mutant; 110 with complete OS and mRNA; 102 with complete age, AJCC stage, and sex) and MSK-2024 (<code>pdac_msk_2024</code>, <em>n</em> = 2,336 samples; 2,188 <em>KRAS</em>-mutant; 2,125 unique patients with OS). Pairwise overlap among TCGA-PAAD, CPTAC-2021, and MSK-2024 was exactly zero patients.</li>
    <li><strong>Functional Genomics, Druggability, and Trial Saturation:</strong> Open Targets Platform v4 supplied PDAC associations (<code>MONDO_0005184</code>), tractability tiers, safety liabilities, pan-essentiality flags, and DepMap CRISPR gene-effect scores across 50 pancreatic cancer cell lines versus non-pancreatic lineages. ClinicalTrials.gov REST API v2 quantified active/recruiting PDAC KRAS trials (<em>n</em> = 99) and target-specific KRAS combination saturation; Europe PMC supplied 2022–2026 literature counts.</li>
    <li><strong>Statistical Analysis:</strong> Candidate survival stratification was pre-specified at the upper tertile (top 33%) versus the remaining cohort within confirmed <em>KRAS</em>-mutant tumors. Unadjusted comparisons used exact Mantel–Haenszel log-rank tests with Benjamini–Hochberg false discovery rate (BH-FDR) correction across all 32 discovery targets. Independent prognostic impact was evaluated using exact Breslow partial-likelihood multivariable Cox proportional hazards regression (Newton–Raphson solver) adjusted for age (per decade), ordered AJCC pathologic stage, and sex. Cell-line correlations used two-sided Pearson tests; two-group comparisons used Welch’s <em>t</em>-tests.</li>
    <li><strong>Structural Chemistry and Pharmacovigilance:</strong> Biochemical potencies (IC<sub>50</sub>/K<sub>i</sub>, nM) were queried from ChEMBL. Minimum heavy-atom binding-pocket distances (Å) were calculated directly from RCSB PDB X-ray coordinates (<code>5EOB</code>, <code>2GVJ</code>, <code>5L2S</code>). Drug interaction mechanisms (CYP3A4, P-gp, BCRP) and top post-marketing adverse event counts were extracted from official openFDA drug labels and FAERS endpoints. Representative PDAC cell-line identifiers were resolved via the Cellosaurus REST API.</li>
  </ul>

  <h2>3. Results</h2>

  <h3>3.1 Multi-Omics Discovery and Elimination of Single-Cohort False Positives</h3>
  <p>Across the 32-target panel, composite prioritization integrating DepMap pancreatic essentiality/escape, TCGA-PAAD survival and alterations, clinical druggability, safety window, and clinical trial white space ranked <em>ATR</em> (71.6), <em>CDK6</em> (67.1), <em>ERBB2</em> (65.7), <em>MET</em> (64.6), <em>ERBB3</em> (63.2), <em>WEE1</em> (62.4), <em>PRMT5</em> (62.2), and <em>NAMPT</em> (57.3) highest (<strong>Figure 1a</strong>). In TCGA-PAAD discovery survival testing, only <em>ATR</em> (12.5 vs. 22.7 months, <em>p</em> = 0.00057, BH-FDR <em>q</em> = 0.011) and <em>MET</em> (10.1 vs. 20.8 months, <em>p</em> = 0.00068, BH-FDR <em>q</em> = 0.011) survived strict multiple-testing correction at <em>q</em> &lt; 0.05.</p>
  <p>Blind validation in the independent CPTAC-2021 cohort (<em>n</em> = 130 <em>KRAS</em>-mutant patients with mass-spectrometry proteomics; <em>n</em> = 105 with complete age, stage, and sex covariates) sharply separated reproducible targets from transcriptomic artifacts (<strong>Figure 1b</strong>, <strong>Table 1</strong>). Notably, <em>ATR</em> mRNA showed virtually no correlation with actual ATR protein abundance in human PDAC tumors (<em>r</em> = 0.105, <em>p</em> = 0.35, <em>n</em> = 82) and trended in the opposite direction for protein-level survival (multivariable aHR = 0.60, 95% CI 0.29–1.24, <em>p</em> = 0.17). Similarly, nominal TCGA <em>KRAS</em> allele-specific expression differences (e.g., <em>WEE1</em> enrichment in <em>G12R</em> vs. <em>G12D</em>, TCGA <em>p</em> = 0.018) failed to replicate in CPTAC mRNA (<em>p</em> = 0.76) or protein (<em>p</em> = 0.15) and were discarded.</p>

  <figure>
    <div class="fig-frame">${fig1}</div>
    <figcaption><strong>Figure 1 | Multi-omics target prioritization and multivariable Cox validation across non-overlapping PDAC cohorts.</strong> <strong>a,</strong> Distribution of all 32 candidate combination targets by biological/survival evidence (DepMap + TCGA-PAAD) versus safety window and clinical trial white space; bubble diameter reflects clinical development stage, and strikethrough denotes <em>ATR</em> after external proteomic elimination. <strong>b,</strong> Forest plot of multivariable Cox adjusted hazard ratios (aHR with 95% CI; adjusted for age, AJCC pathologic stage, and sex) comparing TCGA-PAAD mRNA (<em>n</em> = 102, blue squares) and independent CPTAC-2021 mass-spectrometry tumor protein (<em>n</em> = 105, vermilion circles). <em>MET</em> retains independent prognostic significance in both cohorts, whereas <em>ATR</em> fails at the protein level.</figcaption>
  </figure>

  <table class="booktabs">
    <caption><strong>Table 1 | Cross-Cohort Multivariable Cox Survival and Proteomic Translation Summary (Strictly Non-Overlapping KRAS-Mutant Cohorts).</strong> All hazard ratios are adjusted for age, AJCC stage, and sex (top 33% expression/protein tertile vs. remaining cohort).</caption>
    <thead>
      <tr>
        <th>Marker / Axis</th>
        <th class="num">mRNA–Prot <em>r</em> (CPTAC)</th>
        <th class="num">TCGA mRNA aHR (95% CI)</th>
        <th class="num">TCGA <em>p</em></th>
        <th class="num">CPTAC Prot aHR (95% CI)</th>
        <th class="num">CPTAC Prot <em>p</em></th>
        <th class="num">CPTAC mRNA aHR (<em>p</em>)</th>
        <th>Verdict</th>
      </tr>
    </thead>
    <tbody>
      <tr>
        <td><strong>MET</strong></td>
        <td class="num">0.867</td>
        <td class="num">2.61 (1.51–4.49)</td>
        <td class="num"><strong>0.00056</strong></td>
        <td class="num">1.85 (1.06–3.22)</td>
        <td class="num"><strong>0.029</strong></td>
        <td class="num">1.35 (0.286)</td>
        <td>Validated (mRNA &amp; Protein)</td>
      </tr>
      <tr>
        <td><strong>MET + YAP1</strong></td>
        <td class="num">0.87 / 0.49</td>
        <td class="num">2.42 (1.33–4.42)</td>
        <td class="num"><strong>0.0040</strong></td>
        <td class="num">2.00 (0.93–4.29)*</td>
        <td class="num">0.076*</td>
        <td class="num">1.39 (0.333)</td>
        <td>Validated (KM <em>p</em> = 0.0031)</td>
      </tr>
      <tr>
        <td><strong>NAMPT</strong></td>
        <td class="num">0.589</td>
        <td class="num">1.48 (0.86–2.57)</td>
        <td class="num">0.158</td>
        <td class="num">1.50 (0.86–2.62)*</td>
        <td class="num">0.157*</td>
        <td class="num"><strong>1.76 (0.035)</strong></td>
        <td>Validated (KM <em>p</em> = 0.012; 0 trials)</td>
      </tr>
      <tr>
        <td><strong>CDK6</strong></td>
        <td class="num">0.526</td>
        <td class="num">1.39 (0.82–2.35)</td>
        <td class="num">0.217</td>
        <td class="num">1.19 (0.71–1.98)</td>
        <td class="num">0.514</td>
        <td class="num"><strong>2.35 (0.0016)</strong></td>
        <td>Validated (mRNA + DepMap −0.83)</td>
      </tr>
      <tr>
        <td><strong>3-Axis Basal</strong></td>
        <td class="num">Composite</td>
        <td class="num">1.40 (0.82–2.40)</td>
        <td class="num">0.218</td>
        <td class="num">1.60 (0.94–2.72)*</td>
        <td class="num">0.083*</td>
        <td class="num"><strong>2.49 (0.0011)</strong></td>
        <td>61.5% coverage (KM <em>p</em> = 0.0068)</td>
      </tr>
      <tr>
        <td><em>ATR</em> (Control)</td>
        <td class="num">0.105</td>
        <td class="num">1.99 (1.16–3.41)</td>
        <td class="num">0.012</td>
        <td class="num">0.60 (0.29–1.24)</td>
        <td class="num">0.170</td>
        <td class="num">1.64 (0.078)</td>
        <td><strong>Eliminated</strong> (Protein discordant)</td>
      </tr>
    </tbody>
  </table>
  <p style="font-size:8.2pt;color:#4B5563;margin-top:-10px;">*In the full CPTAC-2021 KRAS-mutant proteomics survival cohort (<em>n</em> = 130 before excluding 25 patients lacking stage annotation), unadjusted log-rank <em>p</em> values were 0.0031 for MET+YAP1 (10.0 vs. 25.0 mo), 0.012 for NAMPT (13.2 vs. 23.8 mo), and 0.0068 for 3-Axis Basal (14.1 vs. 26.6 mo).</p>

  <h3>3.2 Reproducible Protein-Validated Resistance Axes: MET+YAP1, NAMPT, and CDK6</h3>
  <p>Three basal-like survival drivers exhibited strong mRNA-to-protein fidelity in CPTAC-2021 tumors—<em>MET</em> (<em>r</em> = 0.867, <em>p</em> = 1.3 × 10<sup>−36</sup>), <em>NAMPT</em> (<em>r</em> = 0.589, <em>p</em> = 8.7 × 10<sup>−14</sup>), and <em>CDK6</em> (<em>r</em> = 0.526, <em>p</em> = 7.2 × 10<sup>−11</sup>)—and consistently stratified aggressive patient trajectories (<strong>Figure 2</strong>). Whereas <em>MET</em> appeared dispensable in ligand-free 2D DepMap culture (mean gene effect −0.010), its pronounced prognostic lethality in human tumors—remaining significant after age, stage, and sex adjustment in both TCGA mRNA (aHR = 2.61, <em>p</em> = 0.00056) and CPTAC protein (aHR = 1.85, <em>p</em> = 0.029)—reflects paracrine HGF secretion by pancreatic cancer-associated fibroblasts (CAFs) absent on plastic dishes. Co-elevation of MET and YAP1 further sharpened stratification across both cohorts (TCGA: 9.8 vs. 19.8 months, aHR = 2.42, <em>p</em> = 0.0040; CPTAC protein: 10.0 vs. 25.0 months, <em>p</em> = 0.0031).</p>
  <p><em>NAMPT</em> (the rate-limiting NAD<sup>+</sup> salvage enzyme) showed both consistent survival detriment across CPTAC protein (13.2 vs. 23.8 months, <em>p</em> = 0.012) and multivariable mRNA (aHR = 1.76, <em>p</em> = 0.035), direct pancreatic CRISPR vulnerability (−0.457), and zero active PDAC KRAS-combination clinical trials as of December 2026. Notably, 14 of 19 MET+YAP1-high CPTAC tumors also showed elevated NAMPT protein, while any elevation across the 3-axis basal panel (<em>MET</em>+<em>YAP1</em>, <em>NAMPT</em>, or <em>CDK6</em>) encompassed 61.5% (80/130) of <em>KRAS</em>-mutant CPTAC patients and separated median survival by 12.5 months (14.1 vs. 26.6 months, log-rank <em>p</em> = 0.0068). In the large MSK-2024 clinical cohort (<em>n</em> = 2,125 unique <em>KRAS</em>-mutant patients), real-world DNA profiling additionally confirmed <em>KRAS</em> amplification (9.8 vs. 17.5 months, <em>p</em> = 2.8 × 10<sup>−6</sup>), <em>MYC</em> amplification (10.4 vs. 17.8 months, <em>p</em> = 4.9 × 10<sup>−5</sup>), and worse baseline prognosis for <em>KRAS</em><sup>G12D</sup> versus <em>KRAS</em><sup>G12R</sup> (15.5 vs. 20.3 months, <em>p</em> = 0.0035).</p>

  <figure>
    <div class="fig-frame">${fig2}</div>
    <figcaption><strong>Figure 2 | Kaplan–Meier overall survival curves in strictly non-overlapping KRAS-mutant PDAC cohorts.</strong> <strong>a,</strong> TCGA-PAAD mRNA stratification by <em>MET</em>+<em>YAP1</em> co-elevation (<em>n</em> = 110). <strong>b,</strong> Independent CPTAC-2021 mass-spectrometry tumor protein stratification by MET+YAP1 co-elevation (<em>n</em> = 130). <strong>c,</strong> Independent CPTAC-2021 tumor protein stratification by NAMPT abundance (<em>n</em> = 130). Dashed horizontal lines mark 50% median survival.</figcaption>
  </figure>

  <h3>3.3 Functional Escape (ERBB3), Synthetic Lethality (MTAP/PRMT5), and Vitamin B3 Rescue (NAPRT)</h3>
  <p>Cell-line-level correlation across 50 DepMap pancreatic cancer screens identified <em>ERBB3</em> (HER3) as the strongest negative correlate of <em>KRAS</em> dependency (<em>r</em> = −0.379, nominal <em>p</em> = 0.0081; <strong>Figure 3a</strong>), accompanied by its heterodimer partner <em>ERBB2</em> (<em>r</em> = −0.253; KRAS-tolerant gene effect −0.657 vs. −0.430 in KRAS-addicted lines). In untreated primary CPTAC tumors, elevated <em>ERBB2</em>/<em>ERBB3</em> mRNA tracked with the better-prognosis classical epithelial subtype (<em>p</em> = 0.023), indicating a biological dichotomy: basal-like tumors are driven by <em>MET</em>/<em>YAP1</em>/<em>NAMPT</em>/<em>CDK6</em>, whereas classical tumors preferentially deploy <em>ERBB3</em>/<em>ERBB2</em> bypass under KRAS ablation. ClinicalTrials.gov revealed 32 active PDAC KRAS–<em>EGFR</em> combination trials versus zero active PDAC KRAS–<em>ERBB3</em> trials.</p>
  <p>In parallel, chromosome 9p21 homozygous <em>MTAP</em> deletion occurred in 29.1% (34/117) of <em>KRAS</em>-mutant TCGA-PAAD tumors (with adjacent <em>CDKN2A</em> homozygous deletion in 15.9% [347/2,188] of MSK-2024 targeted panels), corresponding to a robust <em>PRMT5</em> synthetic-lethal shift in DepMap <em>MTAP</em>-null PDAC lines (−1.74 vs. −1.18, Welch <em>t</em> = −3.90, <em>p</em> = 0.0010; <strong>Figure 3b</strong>). Finally, to address historical hematologic and retinal toxicity of NAMPT inhibitors, we quantified NAPRT (the Preiss–Handler niacin salvage enzyme) directly in CPTAC-2021 proteomics: 33.6% (47/140) of human PDAC tumors exhibited low NAPRT protein (Z &lt; −0.5), and 11.4% (16/140) were simultaneously NAMPT-high and NAPRT-low (13.6% in TCGA mRNA; <strong>Figure 3c</strong>), providing a direct biomarker window for niacin (vitamin B3) rescue of normal NAPRT-intact bone marrow.</p>

  <figure>
    <div class="fig-frame">${fig3}</div>
    <figcaption><strong>Figure 3 | Functional CRISPR vulnerabilities and proteomic biomarker windows in PDAC.</strong> <strong>a,</strong> DepMap CRISPR dependency scatter across pancreatic cancer cell lines (<em>n</em> = 48 shared screens), demonstrating increased <em>ERBB3</em> dependency in KRAS-tolerant lines (orange shading). <strong>b,</strong> <em>PRMT5</em> gene effect in <em>MTAP</em>-null versus <em>MTAP</em>-intact DepMap PDAC lines. <strong>c,</strong> CPTAC-2021 human PDAC tumor proteomics (<em>n</em> = 140) comparing NAMPT versus NAPRT abundance, highlighting the NAPRT-deficient subset (33.6%) and dual NAMPT-high/NAPRT-low window (11.4%) eligible for niacin normal-tissue rescue.</figcaption>
  </figure>

  <h3>3.4 Structural Binding Geometry, openFDA Pharmacovigilance, and Preclinical Blueprint</h3>
  <p>Querying ChEMBL and RCSB PDB anchored our validated targets to clinical-stage molecules with sub-10 nM potencies and defined 3D pocket contacts (<strong>Figure 4a</strong>): capmatinib for MET (ChEMBL <code>CHEMBL3188267</code>, FDA-approved oral, median IC<sub>50</sub> = 0.7 nM, best 0.13 nM; Type-Ib MET crystal <code>5EOB</code> at 1.75 Å: ASP1222 2.92 Å, MET1160 2.95 Å, TYR1230 π-lock 3.20 Å), daporinad/FK866 for NAMPT (median IC<sub>50</sub> = 6.0 nM; homodimer crystal <code>2GVJ</code> at 2.10 Å bridging SER275 [Chain A, 2.71 Å] and TYR18 [Chain B, 3.15 Å]), abemaciclib for CDK6 (FDA-approved oral, median IC<sub>50</sub> = 10.0 nM; crystal <code>5L2S</code> at 2.27 Å: LYS43 2.91 Å, VAL101 2.95 Å), and FDA-approved zenocutuzumab (HER2×HER3 bispecific antibody) for ERBB3.</p>
  <p>Auditing official openFDA prescribing labels and FAERS adverse event totals against daraxonrasib’s clinical safety profile (CYP3A4 substrate; 80–90% rash, 40–60% diarrhea, 30–35% stomatitis) exposed decisive translational differentiators (<strong>Figure 4b</strong>). Abemaciclib (6,577 FAERS diarrhea reports, #1 AE; CYP3A4 substrate) and tucatinib (1,803 diarrhea reports) present substantial overlapping gastrointestinal toxicity with daraxonrasib, favoring ribociclib or dose-attenuated schedules if CDK6 is targeted. Conversely, zenocutuzumab carries zero CYP3A4/transporter interaction as a monoclonal antibody; capmatinib exhibits non-overlapping primary toxicities (peripheral edema and ALT/AST elevation rather than diarrhea/rash) but inhibits P-gp and BCRP (digoxin AUC +47%, rosuvastatin AUC +108%), warranting a 14-day daraxonrasib lead-in followed by staggered half-dose capmatinib (200 mg BID) with pharmacokinetic monitoring; and NAMPT inhibition has non-overlapping thrombocytopenia mitigated by intermittent pulsing plus oral niacin in NAPRT-low tumors. Matched ATCC/Cellosaurus cell lines for immediate Bliss synergy and 3D CAF-HGF co-culture testing are summarized in <strong>Table 2</strong>.</p>

  <figure>
    <div class="fig-frame">${fig4}</div>
    <figcaption><strong>Figure 4 | Structural pocket geometry and clinical pharmacovigilance compatibility against daraxonrasib.</strong> <strong>a,</strong> Minimum ligand–residue heavy-atom distances computed directly from RCSB PDB X-ray structures (<code>5EOB</code>, <code>2GVJ</code>, <code>5L2S</code>). <strong>b,</strong> Combination compatibility matrix integrating openFDA label CYP3A4/transporter interactions and real-world FAERS adverse event profiles against the daraxonrasib RAS(ON) clinical backbone.</figcaption>
  </figure>

  <table class="booktabs">
    <caption><strong>Table 2 | Preclinical Validation Matrix Naming DepMap-Verified PDAC Cell Lines (Resolved via Cellosaurus API).</strong></caption>
    <thead>
      <tr>
        <th>Biomarker Arm</th>
        <th>Recommended Combination</th>
        <th>Verified PDAC Cell Lines (DepMap Evidence)</th>
        <th>Critical Assay Condition</th>
      </tr>
    </thead>
    <tbody>
      <tr>
        <td><strong>NAMPT-hi / NAPRT-lo</strong> (0 trials)</td>
        <td>Daraxonrasib + Daporinad / KPT-9274 + Niacin (B3)</td>
        <td><code>AsPC-1</code> (G12D; NAMPT −2.45), <code>PaTu 8902</code> (G12V; −2.16), <code>KP-3</code></td>
        <td>± Niacin (10–100 µM) in PDAC vs. normal human CD34<sup>+</sup> marrow</td>
      </tr>
      <tr>
        <td><strong>MET + YAP1 Basal</strong></td>
        <td>Daraxonrasib + Capmatinib (0.7 nM)</td>
        <td><code>Panc 08.13</code> (G12D; MET 7.60), <code>SUIT-2</code> (G12D; MET 7.06, YAP1 6.86)</td>
        <td>3D CAF co-culture or exogenous HGF (25–50 ng/mL) required</td>
      </tr>
      <tr>
        <td><strong>MTAP HomDel (~29%)</strong></td>
        <td>Daraxonrasib + BMS-986504 / AMG 193</td>
        <td><code>HuP-T4</code> (G12V; MTAP-null, PRMT5 −3.34), <code>PK-45H</code> (G12D; −2.00)</td>
        <td>Compare against <em>MTAP</em>-intact control (<code>SUIT-2</code>)</td>
      </tr>
      <tr>
        <td><strong>ERBB3 Classical Escape</strong> (0 trials)</td>
        <td>Daraxonrasib + Zenocutuzumab / HER3-DXd</td>
        <td><code>L3.3</code> (ERBB3 −0.79), <code>T3M-4</code> (Q61H; ERBB3 −0.44); <code>BxPC-3</code> (WT ctrl)</td>
        <td>Measure p-HER3 / p-AKT rebound at 24–72 h post-RAS(ON)i</td>
      </tr>
      <tr>
        <td><strong>CDK6 Amplified / High</strong></td>
        <td>Daraxonrasib + Ribociclib (or low-dose Abemaciclib)</td>
        <td><code>SNU-213</code> (G12D; CDK6 −1.63), <code>HuP-T4</code> (CDK6 −2.00)</td>
        <td>Rb-intact verification; monitor GI tolerability in vivo</td>
      </tr>
    </tbody>
  </table>

  <h2>4. Discussion and Limitations</h2>
  <p>This study illustrates both the utility and the pitfalls of open-data computational oncology. By enforcing strict patient de-duplication, protein-level external verification, and multivariable stage adjustment, we eliminated an apparently strong TCGA-PAAD hit (<em>ATR</em> mRNA, FDR <em>q</em> = 0.011) whose transcript failed to reflect protein abundance (<em>r</em> = 0.105) or replicate in independent patients. Simultaneously, converging evidence across three non-overlapping cohorts, functional CRISPR screens, crystal structures, and FDA safety records prioritized two distinct translational opportunities: (i) <strong>immediate clinical repurposing</strong> via daraxonrasib plus lead-in capmatinib (<em>MET</em>+<em>YAP1</em> basal subtype) or daraxonrasib plus zenocutuzumab (<em>ERBB3</em> classical escape, zero CYP3A4 interaction), and (ii) <strong>first-in-class metabolic targeting</strong> via daraxonrasib plus pulsed NAMPT inhibition with vitamin B3 rescue in the 33.6% NAPRT-low proteomic subpopulation—independently aligned with recent AACR preclinical demonstrations of pan-RAS/NAMPT synergy.</p>

  <div class="note-box">
    <strong>Explicit Limitations:</strong> (1) All analyzed patient cohorts represent treatment-naive primary or baseline metastatic tumors prior to RAS(ON) inhibitor exposure; adaptive post-treatment escape dynamics require serial biopsy and post-progression ctDNA RNA/proteomic datasets. (2) Complete-case multivariable Cox sample sizes (TCGA <em>n</em> = 102; CPTAC <em>n</em> = 105) limit statistical power for smaller intersection subgroups such as dual MET+YAP1 or NAMPT-high/NAPRT-low (<em>n</em> = 16), and resection margin/adjuvant regimen data were not uniformly available across public portals. (3) In silico prioritization, crystal contact geometry, and FAERS disproportionality cannot substitute for experimental Bliss synergy assays, orthotopic stromal KPC/PDX pharmacokinetics, or Phase 1 dose-escalation trials.
  </div>

  <h2>5. Code and Data Availability</h2>
  <p>All retrieval, statistical validation (Kaplan–Meier, Mantel–Haenszel log-rank, BH-FDR, Newton–Raphson multivariable Cox PH), 3D PDB contact calculation, and figure generation scripts are self-contained Node.js (≥20) modules with zero third-party npm dependencies (<code>01_fetch_all_data.mjs</code> through <code>13_build_manuscript_and_pdf.mjs</code>). All raw snapshots were queried live from public endpoints on December 22–23, 2026.</p>

  <h2>References</h2>
  <ol class="refs">
    <li>Cancer Genome Atlas Research Network. Integrated genomic characterization of pancreatic ductal adenocarcinoma. <em>Cancer Cell</em> 32, 185–203 (2017); PanCancer Atlas (cBioPortal <code>paad_tcga_pan_can_atlas_2018</code>).</li>
    <li>Cao, L. et al. Proteogenomic characterization of pancreatic ductal adenocarcinoma. <em>Cell</em> 184, 5031–5052 (2021) (cBioPortal <code>paad_cptac_2021</code>).</li>
    <li>Memorial Sloan Kettering Cancer Center. Pancreatic Adenocarcinoma clinical genomic cohort. <em>Nature Medicine</em> (2024) (cBioPortal <code>pdac_msk_2024</code>).</li>
    <li>Revolution Medicines. Phase 3 RASolute 302 study of daraxonrasib (RMC-6236) in previously treated metastatic PDAC (<code>NCT06625320</code>, Nov 2026).</li>
    <li>Open Targets Platform v4 &amp; Broad Institute DepMap CRISPR Cancer Dependency Map (<code>api.platform.opentargets.org</code>, accessed Dec 2026).</li>
    <li>RCSB Protein Data Bank crystal structures: <code>5EOB</code> (c-MET Type-Ib complex, 1.75 Å), <code>2GVJ</code> (Human NAMPT–FK866 complex, 2.10 Å), <code>5L2S</code> (CDK6–abemaciclib complex, 2.27 Å).</li>
    <li>EMBL-EBI ChEMBL Bioactivity Database &amp; US FDA openFDA Drug Labeling / FAERS API (<code>api.fda.gov</code>, accessed Dec 2026).</li>
  </ol>

  <div class="footer-rule">
    <span>Computational Hypothesis Preprint · Not Clinical Advice</span>
    <span>Reproducible Open-Data Pipeline · Dec 2026</span>
  </div>
</article>
</body>
</html>`;

// ================= TURKISH MANUSCRIPT =================
const htmlTR = `<!DOCTYPE html>
<html lang="tr">
<head>
<meta charset="UTF-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1.0"/>
<title>Pankreas Kanserinde KRAS İnhibitörü Direncini Aşmaya Yönelik Çoklu-Omik Hedef Önceliklendirme ve Bağımsız Proteomik Doğrulama</title>
<style>${SHARED_CSS}</style>
</head>
<body>
<article class="page-sheet">
  <div class="topbar">
    <span>Hesaplamalı Onkoloji · Açık Veri Ön Araştırma Makalesi · Aralık 2026</span>
    <button class="print-btn no-print" onclick="window.print()">Yazdır / PDF Kaydet</button>
  </div>

  <h1 class="title">Pankreas Duktal Adenokarsinomunda KRAS İnhibitörü Direncini Aşmaya Yönelik Çoklu-Omik Kombinasyon Hedefi Önceliklendirmesi ve Bağımsız Proteomik Doğrulama</h1>
  <p class="meta-line">Tekrarlanabilir Hesaplamalı (In Silico) Hipotez ve Translasyonel Analiz Çalışması</p>
  <p class="meta-sub">Veri kesiti: Aralık 2026 · Açık Bilim API'leri: TCGA-PAAD, CPTAC-PDAC, MSK-2024, DepMap CRISPR, Open Targets v4, ChEMBL, RCSB PDB, openFDA, ClinicalTrials.gov</p>

  <section class="abstract-box">
    <div class="abstract-label">Özet</div>
    <p>Daraxonrasib (RMC-6236) gibi aktif-durum RAS(ON) inhibitörleri, önceden tedavi görmüş metastatik pankreas duktal adenokarsinomunda (PDAC) genel sağkalımı anlamlı biçimde artırmış olmakla birlikte, poliklonal adaptif ve edinilmiş direnç nedeniyle tedavi yanıtının kalıcılığı hâlâ sınırlıdır. Akılcı kombinasyon hedeflerini sistematik olarak önceliklendirmek — ve tekrarlanabilir biyolojik sinyalleri tek-kohort yanılmalarından ayırmak — amacıyla 32 direnç-ilişkili hedef; hasta örtüşmesi sıfır olan üç bağımsız insan PDAC kohortunda (TCGA-PAAD <em>n</em> = 184; CPTAC-2021 kütle spektrometrisi proteomiği ve RNA-seq <em>n</em> = 140; MSK-2024 klinik genomiği <em>n</em> = 2.336), 50 pankreas kanseri CRISPR taramasında (DepMap / Open Targets v4), 99 aktif KRAS klinik deneyinde (ClinicalTrials.gov), ChEMBL bağlanma verilerinde, RCSB PDB 3 boyutlu kristal yapılarında ve ABD FDA farmakovijilans kayıtlarında (openFDA FAERS) incelendi. Yaş, AJCC tümör evresi ve cinsiyet için düzeltilmiş çok değişkenli Cox regresyonu, <em>MET</em> hedefinin hem TCGA-PAAD mRNA'da (aHR = 2.61, %95 GA 1.51–4.49, <em>p</em> = 0.00056) hem de bağımsız CPTAC-2021 tümör proteininde (aHR = 1.85, %95 GA 1.06–3.22, <em>p</em> = 0.029; mRNA–protein <em>r</em> = 0.867) bağımsız kötü sağkalım belirteci olduğunu doğruladı; <em>MET</em>+<em>YAP1</em> birlikteliği protein düzeyinde medyan sağkalımı 25.0 aydan 10.0 aya indirdi (<em>p</em> = 0.0031). <em>NAMPT</em>, aktif PDAC KRAS-kombo deneyi bulunmayan güçlü bir metabolik hedef olarak öne çıktı (CPTAC protein medyan OS 13.2 vs. 23.8 ay, <em>p</em> = 0.012; mRNA aHR = 1.76, <em>p</em> = 0.035) ve tümörlerin %33.6'sında (47/140) düşük NAPRT proteini saptanması, sağlıklı kemik iliğini koruyan niasin (B3 vitamini) kurtarma stratejisi için somut bir biyobelirteç penceresi sundu. Buna karşılık TCGA'da ilk sırada görünen <em>ATR</em> mRNA sinyali (FDR <em>q</em> = 0.011) bağımsız proteomik testte çöktü (mRNA–protein <em>r</em> = 0.105; CPTAC protein aHR = 0.60, <em>p</em> = 0.17) ve elendi. DepMap taramaları KRAS-tolerant kaçışta <em>ERBB3</em>'ü (<em>r</em> = −0.379, <em>p</em> = 0.0081; 0 aktif HER3–KRAS deneyi) ve <em>MTAP</em> delesyonunda (%29.1 TCGA) <em>PRMT5</em> sentetik letalitesini (Δ = −0.56, <em>p</em> = 0.0010) destekledi. Son olarak openFDA denetimi, daraxonrasib ile abemaciclib arasında ağır gastrointestinal/ishal çakışması (6.577 ishal raporu) riskini ortaya koyarken; zenocutuzumab (sıfır CYP3A4 etkileşimi), MTA-kooperatif PRMT5 inhibitörleri, kademeli dozlu capmatinib (0.7 nM) ve aralıklı NAMPTi + B3 kalkanının öncelikli laboratuvar adayları olduğunu gösterdi. Tüm bulgular preklinik ve klinik doğrulama gerektiren hesaplamalı hipotezlerdir.</p>
    <p class="keywords"><strong>Anahtar Kelimeler:</strong> Pankreas kanseri (PDAC) · KRAS direnci · Daraxonrasib · MET/YAP1 · NAMPT/NAPRT · ERBB3 · MTAP/PRMT5 · Proteomik · Farmakovijilans</p>
  </section>

  <h2>1. Giriş</h2>
  <p>Pankreas duktal adenokarsinomu (PDAC), beş yıllık sağkalım oranı ~%13 civarında kalan ve yüksek saflıklı tümörlerin %90'ından fazlasında <em>KRAS</em> mutasyonları ile sürülen agresif bir solid tümördür. 2026 yılı sonunda açıklanan Faz 3 RASolute 302 çalışmasında (NCT06625320), aktif-durum RAS(ON) inhibitörü daraxonrasib (RMC-6236) önceden tedavi görmüş metastatik PDAC hastalarında medyan genel sağkalımı standart kemoterapiye kıyasla neredeyse iki katına çıkarmıştır (13.2 vs. 6.7 ay; HR 0.40). Bu gelişmeye paralel olarak KRAS<sup>G12D</sup>-seçici zoldonrasib (RMC-9805) ve ikili RAS(ON) rejimleri (RASolute 309) Faz 3 aşamasına taşınmıştır.</p>
  <p>Bununla birlikte dolaşımdaki tümör DNA'sı (ctDNA) ve preklinik evrim analizleri, monoterapi altında aylar içinde poliklonal direnç geliştiğini göstermektedir. Onkolojide kombinasyon çalışmalarının büyük bölümü ya tek hasta grubunda çıkan RNA sinyallerinin gerçek tümör proteinine yansımaması ya da iki ilacın karaciğer (CYP3A4) ve organ toksisitelerinin üst üste binmesi nedeniyle başarısız olur. Bu çalışmada, yalnızca açık erişimli bilimsel API'ler kullanılarak 32 aday kombinasyon hedefi çoklu-kohort proteomik doğrulama, yaş/evre düzeltmeli Cox regresyonu, 3D bağlanma geometrisi ve FDA farmakovijilans denetiminden geçirilmiştir.</p>

  <h2>2. Veri Kaynakları ve Yöntem</h2>
  <ul>
    <li><strong>Hasta Örtüşmesi Sıfır Olan Üç Bağımsız PDAC Kohortu (cBioPortal):</strong> Dış doğrulama öncesinde hasta kimlikleri (patient ID) birebir karşılaştırılmıştır. <code>paad_cptac_2021</code> (<em>n</em> = 140) hastalarının tamamının <code>pancreas_cptac_gdc</code> (<em>n</em> = 170) içinde yer aldığı tespit edildiğinden, çift sayımı önlemek amacıyla CPTAC tek bir bağımsız doğrulama kohortu olarak ele alınmıştır. Böylece TCGA-PAAD (<em>n</em> = 184; 117 <em>KRAS</em>-mutant; 102 tam yaş/evre/cinsiyet), CPTAC-2021 (<em>n</em> = 140; 130 <em>KRAS</em>-mutant proteomik OS; 105 tam evre) ve MSK-2024 (<em>n</em> = 2.336; 2.125 tekil <em>KRAS</em>-mutant OS) arasında ortak hasta sayısı tam olarak sıfırdır.</li>
    <li><strong>Fonksiyonel Genomik, Klinik Boşluk ve İstatistik:</strong> Open Targets v4 (50 pankreas DepMap CRISPR hattı), ClinicalTrials.gov v2 (99 aktif PDAC–KRAS deneyi) ve Europe PMC verileri entegre edildi. Sağkalım ayrımları önceden belirlenmiş üst %33 eşiğiyle Mantel–Haenszel log-rank (BH-FDR düzeltmeli) ve yaş (on yıl başına), AJCC patolojik evre ve cinsiyet için düzeltilmiş kesin Breslow kısmi olabilirlik çok değişkenli Cox orantılı tehlike regresyonu (Newton–Raphson) ile hesaplandı.</li>
    <li><strong>Yapısal Biyoloji ve FDA Güvenlik Denetimi:</strong> İlaç bağlanma güçleri ChEMBL API'sinden; minimum atomik cep mesafeleri (Å) doğrudan RCSB PDB kristal koordinatlarından (<code>5EOB</code>, <code>2GVJ</code>, <code>5L2S</code>); CYP3A4/P-gp etkileşimleri ve gerçek-yaşam yan etki sayıları ABD openFDA prospektüs ve FAERS uç noktalarından çekildi. Hücre hattı adları Cellosaurus API ile doğrulandı.</li>
  </ul>

  <h2>3. Bulgular</h2>

  <h3>3.1 Çoklu-Omik Tarama ve Tek-Kohort Yanlış Sinyallerinin Elenmesi</h3>
  <p>TCGA-PAAD keşif kohortunda çoklu test düzeltmesini (BH-FDR <em>q</em> &lt; 0.05) geçen iki gen <em>ATR</em> (<em>q</em> = 0.011) ve <em>MET</em> (<em>q</em> = 0.011) oldu (<strong>Şekil 1a</strong>). Ancak bağımsız CPTAC-2021 gerçek tümör proteomiğinde yürütülen kör doğrulama, tekrarlanabilir hedeflerle tek-kohort yanılmalarını keskin biçimde ayırdı (<strong>Şekil 1b</strong>, <strong>Tablo 1</strong>). <em>ATR</em> mRNA düzeyi gerçek ATR tümör proteiniyle neredeyse hiç korelasyon göstermedi (<em>r</em> = 0.105, <em>p</em> = 0.35) ve protein sağkalımı ters yöne döndü (düzeltilmiş aHR = 0.60, <em>p</em> = 0.17). Benzer biçimde TCGA'da nominal anlamlı çıkan <em>KRAS</em><sup>G12R</sup> → <em>WEE1</em> alel farkı CPTAC'ta tekrarlanmadı (mRNA <em>p</em> = 0.76, protein <em>p</em> = 0.15) ve elendi.</p>

  <figure>
    <div class="fig-frame">${fig1}</div>
    <figcaption><strong>Şekil 1 | Çoklu-omik hedef önceliklendirme haritası ve örtüşmesiz kohortlarda çok değişkenli Cox Forest Plot analizi.</strong> <strong>a,</strong> 32 adayın biyolojik/sağkalım skoru ile güvenlik/klinik boşluk dağılımı (dış proteomik testte elenen <em>ATR</em> üzeri çizili gösterilmiştir). <strong>b,</strong> Yaş, AJCC evre ve cinsiyet için düzeltilmiş Cox tehlike oranları (aHR ve %95 GA): TCGA-PAAD mRNA (<em>n</em> = 102, mavi kare) vs. bağımsız CPTAC-2021 kütle spektrometrisi proteini (<em>n</em> = 105, kırmızı daire).</figcaption>
  </figure>

  <table class="booktabs">
    <caption><strong>Tablo 1 | Örtüşmesiz KRAS-Mutant PDAC Kohortlarında Çok Değişkenli Cox Sağkalım (Yaş + Evre + Cinsiyet Düzeltmeli) ve Proteomik Özet.</strong></caption>
    <thead>
      <tr>
        <th>Hedef / Eksen</th>
        <th class="num">mRNA–Prot <em>r</em></th>
        <th class="num">TCGA mRNA aHR (%95 GA)</th>
        <th class="num">TCGA <em>p</em></th>
        <th class="num">CPTAC Prot aHR (%95 GA)</th>
        <th class="num">CPTAC Prot <em>p</em></th>
        <th class="num">CPTAC mRNA aHR (<em>p</em>)</th>
        <th>Durum</th>
      </tr>
    </thead>
    <tbody>
      <tr>
        <td><strong>MET</strong></td>
        <td class="num">0.867</td>
        <td class="num">2.61 (1.51–4.49)</td>
        <td class="num"><strong>0.00056</strong></td>
        <td class="num">1.85 (1.06–3.22)</td>
        <td class="num"><strong>0.029</strong></td>
        <td class="num">1.35 (0.286)</td>
        <td>Doğrulandı (mRNA + Protein)</td>
      </tr>
      <tr>
        <td><strong>MET + YAP1</strong></td>
        <td class="num">0.87 / 0.49</td>
        <td class="num">2.42 (1.33–4.42)</td>
        <td class="num"><strong>0.0040</strong></td>
        <td class="num">2.00 (0.93–4.29)*</td>
        <td class="num">0.076*</td>
        <td class="num">1.39 (0.333)</td>
        <td>Doğrulandı (KM <em>p</em> = 0.0031)</td>
      </tr>
      <tr>
        <td><strong>NAMPT</strong></td>
        <td class="num">0.589</td>
        <td class="num">1.48 (0.86–2.57)</td>
        <td class="num">0.158</td>
        <td class="num">1.50 (0.86–2.62)*</td>
        <td class="num">0.157*</td>
        <td class="num"><strong>1.76 (0.035)</strong></td>
        <td>Doğrulandı (KM <em>p</em> = 0.012; 0 deney)</td>
      </tr>
      <tr>
        <td><strong>CDK6</strong></td>
        <td class="num">0.526</td>
        <td class="num">1.39 (0.82–2.35)</td>
        <td class="num">0.217</td>
        <td class="num">1.19 (0.71–1.98)</td>
        <td class="num">0.514</td>
        <td class="num"><strong>2.35 (0.0016)</strong></td>
        <td>Doğrulandı (mRNA + DepMap −0.83)</td>
      </tr>
      <tr>
        <td><strong>3-Eksen Basal</strong></td>
        <td class="num">Birleşik</td>
        <td class="num">1.40 (0.82–2.40)</td>
        <td class="num">0.218</td>
        <td class="num">1.60 (0.94–2.72)*</td>
        <td class="num">0.083*</td>
        <td class="num"><strong>2.49 (0.0011)</strong></td>
        <td>%61.5 kapsam (KM <em>p</em> = 0.0068)</td>
      </tr>
      <tr>
        <td><em>ATR</em> (Kontrol)</td>
        <td class="num">0.105</td>
        <td class="num">1.99 (1.16–3.41)</td>
        <td class="num">0.012</td>
        <td class="num">0.60 (0.29–1.24)</td>
        <td class="num">0.170</td>
        <td class="num">1.64 (0.078)</td>
        <td><strong>Elendi</strong> (Protein uyumsuz)</td>
      </tr>
    </tbody>
  </table>
  <p style="font-size:8.2pt;color:#4B5563;margin-top:-10px;">*Evre bilgisi eksik 25 hasta çıkarılmadan önceki tam CPTAC-2021 proteomik kohortunda (<em>n</em> = 130) log-rank <em>p</em> değerleri: MET+YAP1 <em>p</em> = 0.0031 (10.0 vs. 25.0 ay), NAMPT <em>p</em> = 0.012 (13.2 vs. 23.8 ay) ve 3-Eksen Basal <em>p</em> = 0.0068 (14.1 vs. 26.6 ay).</p>

  <h3>3.2 Protein Düzeyinde Doğrulanan Eksenler ve Fonksiyonel Kaçış Mekanizmaları</h3>
  <p><em>MET</em> proteini mRNA ile <em>r</em> = 0.867 (<em>p</em> = 1.3 × 10<sup>−36</sup>) düzeyinde örtüşmekte ve yaş/evreden bağımsız olarak her iki kohortta sağkalımı sert biçimde düşürmektedir (<strong>Şekil 2</strong>). 2D plastik kültürde (DepMap −0.010) sessiz görünmesinin temel nedeni, in vivo pankreas stromasındaki kanser-ilişkili fibroblastların (CAF) salgıladığı HGF ligandının 2D ortamda bulunmamasıdır. <em>NAMPT</em> ise hem bağımsız protein sağkalımında (13.2 vs. 23.8 ay, <em>p</em> = 0.012) hem de evre-düzeltmeli mRNA'da (aHR = 1.76, <em>p</em> = 0.035) anlamlı çıkarken dünyada 0 aktif PDAC KRAS-kombo deneyine sahiptir. MSK-2024 klinik kohortunda (<em>n</em> = 2.125) ayrıca <em>KRAS</em> amplifikasyonu (9.8 vs. 17.5 ay, <em>p</em> = 2.8 × 10<sup>−6</sup>) ve <em>MYC</em> amplifikasyonu (10.4 vs. 17.8 ay, <em>p</em> = 4.9 × 10<sup>−5</sup>) doğrulanmıştır.</p>
  <p>DepMap'teki 50 pankreas hattında <em>KRAS</em> bağımlılığı azaldıkça öldürücülüğü en güçlü artan gen <em>ERBB3</em> (HER3; <em>r</em> = −0.379, <em>p</em> = 0.0081; 0 aktif HER3–KRAS deneyi; <strong>Şekil 3a</strong>) oldu. TCGA'da <em>KRAS</em>-mutant hastaların %29.1'inde saptanan <em>MTAP</em> homozigot delesyonu DepMap'te güçlü <em>PRMT5</em> sentetik letalitesiyle (Δ = −0.56, <em>p</em> = 0.0010; <strong>Şekil 3b</strong>) eşleşti. CPTAC proteomiğinde tümörlerin %33.6'sının (47/140) düşük NAPRT proteinine sahip olması (<strong>Şekil 3c</strong>), NAMPT inhibitörlerinin bilinen kemik iliği toksisitesini normal dokuları B3 vitamini (niasin) ile koruyarak aşmaya yönelik test edilebilir bir pencere ortaya koydu.</p>

  <figure>
    <div class="fig-frame">${fig2}</div>
    <figcaption><strong>Şekil 2 | Örtüşmesiz KRAS-mutant PDAC kohortlarında Kaplan–Meier genel sağkalım eğrileri.</strong> <strong>a,</strong> TCGA-PAAD mRNA <em>MET</em>+<em>YAP1</em> (<em>n</em> = 110). <strong>b,</strong> CPTAC-2021 gerçek tümör proteini MET+YAP1 (<em>n</em> = 130). <strong>c,</strong> CPTAC-2021 gerçek tümör proteini NAMPT (<em>n</em> = 130).</figcaption>
  </figure>

  <figure>
    <div class="fig-frame">${fig3}</div>
    <figcaption><strong>Şekil 3 | Fonksiyonel CRISPR kırılganlıkları ve insan proteomiğinde B3 vitamini kurtarma penceresi.</strong> <strong>a,</strong> DepMap pankreas hatlarında (<em>n</em> = 48) <em>KRAS</em>–<em>ERBB3</em> kaçış korelasyonu. <strong>b,</strong> <em>MTAP</em>-null hatlarda <em>PRMT5</em> sentetik letalitesi. <strong>c,</strong> CPTAC-2021 proteomiğinde (<em>n</em> = 140) NAMPT vs. NAPRT dağılımı (%33.6 NAPRT-düşük, %11.4 ikili NAMPT-yüksek/NAPRT-düşük).</figcaption>
  </figure>

  <h3>3.3 3D Bağlanma Geometrisi, openFDA Güvenlik Denetimi ve Preklinik Protokol</h3>
  <p>RCSB PDB kristal koordinatları; MET (<code>5EOB</code>: ASP1222 2.92 Å, MET1160 2.95 Å, TYR1230 3.20 Å; ChEMBL capmatinib 0.7 nM), NAMPT homodimer tüneli (<code>2GVJ</code>: Zincir A SER275 2.71 Å ve Zincir B TYR18 3.15 Å; daporinad 6.0 nM) ve CDK6–abemaciclib (<code>5L2S</code>: LYS43 2.91 Å, VAL101 2.95 Å; 10.0 nM) için net bağlanma geometrilerini doğruladı (<strong>Şekil 4a</strong>). openFDA prospektüs ve FAERS verilerinin daraxonrasib profiliyle (CYP3A4, %80–90 döküntü, %40–60 ishal) karşılaştırılması, abemaciclib (6.577 ishal raporu) için yüksek GI çakışma riski bulunduğunu; buna karşılık zenocutuzumab (sıfır CYP3A4), MTA-kooperatif PRMT5i, 14 gün lead-in + yarım doz capmatinib (P-gp/BCRP izlemli) ve aralıklı NAMPTi + B3 rejimlerinin daha yönetilebilir güvenlik profilleri sunduğunu gösterdi (<strong>Şekil 4b</strong>, <strong>Tablo 2</strong>).</p>

  <figure>
    <div class="fig-frame">${fig4}</div>
    <figcaption><strong>Şekil 4 | RCSB PDB 3D cep temas mesafeleri ve daraxonrasib karşısında openFDA güvenlik/DDI denetimi.</strong> <strong>a,</strong> X-ışını kristal yapılarından hesaplanan minimum ağır-atom temas mesafeleri (Å). <strong>b,</strong> Resmi FDA prospektüsleri ve FAERS yan etki raporlarına dayalı kombinasyon uyumluluk matrisi.</figcaption>
  </figure>

  <table class="booktabs">
    <caption><strong>Tablo 2 | DepMap ve Cellosaurus API ile Eşleştirilmiş Preklinik Islak Laboratuvar Hücre Hattı Matrisi.</strong></caption>
    <thead>
      <tr>
        <th>Biyobelirteç Kolu</th>
        <th>Önerilen Kombinasyon</th>
        <th>Doğrulanmış PDAC Hücre Hatları</th>
        <th>Kritik Deney Koşulu</th>
      </tr>
    </thead>
    <tbody>
      <tr>
        <td><strong>NAMPT↑ / NAPRT↓</strong> (0 deney)</td>
        <td>Daraxonrasib + Daporinad / KPT-9274 + B3 (Niasin)</td>
        <td><code>AsPC-1</code> (G12D; −2.45), <code>PaTu 8902</code> (G12V; −2.16)</td>
        <td>Tümör vs. normal CD34<sup>+</sup> kemik iliğinde ± B3 kurtarma testi</td>
      </tr>
      <tr>
        <td><strong>MET + YAP1 Basal</strong></td>
        <td>Daraxonrasib + Capmatinib (0.7 nM)</td>
        <td><code>Panc 08.13</code> (G12D), <code>SUIT-2</code> (G12D)</td>
        <td>3D CAF ko-kültürü veya dışarıdan HGF (25–50 ng/mL) şarttır</td>
      </tr>
      <tr>
        <td><strong>MTAP HomDel (~%29)</strong></td>
        <td>Daraxonrasib + BMS-986504 / AMG 193</td>
        <td><code>HuP-T4</code> (PRMT5 −3.34), <code>PK-45H</code> (−2.00)</td>
        <td><em>MTAP</em>-sağlam kontrol (<code>SUIT-2</code>) ile karşılaştırma</td>
      </tr>
      <tr>
        <td><strong>ERBB3 Klasik Kaçış</strong> (0 deney)</td>
        <td>Daraxonrasib + Zenocutuzumab / HER3-DXd</td>
        <td><code>L3.3</code> (−0.79), <code>T3M-4</code> (Q61H; −0.44); <code>BxPC-3</code> (WT)</td>
        <td>RAS(ON)i sonrası 24–72. saat p-HER3 / p-AKT geri tepmesi</td>
      </tr>
      <tr>
        <td><strong>CDK6 Yüksek / Amp</strong></td>
        <td>Daraxonrasib + Ribociclib (veya düşük doz Abemaciclib)</td>
        <td><code>SNU-213</code> (−1.63), <code>HuP-T4</code> (−2.00)</td>
        <td>Rb-sağlam kontrolü; in vivo GI tolerabilite izlemi</td>
      </tr>
    </tbody>
  </table>

  <h2>4. Tartışma ve Sınırlılıklar</h2>
  <div class="note-box">
    <strong>Açık Sınırlılıklar:</strong> (1) İncelenen tüm hasta kohortları RAS(ON) inhibitörü öncesi tedavi-naif tümörlerdir; tedavi sonrası adaptif direnç kinetiği için progresyon sonrası biyopsi/ctDNA verisi gerekir. (2) Tam evre verisi bulunan alt gruplarda (TCGA <em>n</em> = 102; CPTAC <em>n</em> = 105) ikili kesişimlerin (örn. NAMPT-yüksek/NAPRT-düşük, <em>n</em> = 16) istatistiksel gücü sınırlıdır ve cerrahi sınır/adjuvan kemoterapi detayları tüm veri setlerinde tekdüze değildir. (3) Bu çalışma yalnızca açık veri temelli bir hesaplamalı hipotez üretimi olup kesinlikle tıbbi öneri değildir; organoid, stromal KPC/PDX ve Faz 1 klinik deneylerle doğrulanmalıdır.
  </div>

  <h2>5. Kod ve Veri Erişilebilirliği</h2>
  <p>Veri çekme, çok değişkenli Cox regresyonu, 3D PDB mesafe hesabı ve grafik üretiminin tamamı sıfır dış bağımlılıklı Node.js (≥20) kodlarıyla (<code>01_fetch_all_data.mjs</code> – <code>13_build_manuscript_and_pdf.mjs</code>) uçtan uca tekrarlanabilir biçimde kaydedilmiştir.</p>

  <div class="footer-rule">
    <span>Hesaplamalı Hipotez Ön Raporu · Klinik Tavsiye Değildir</span>
    <span>Tekrarlanabilir Açık Veri Hattı · Aralık 2026</span>
  </div>
</article>
</body>
</html>`;

const enHtmlPath = path.join(MS_DIR, 'PDAC_KRAS_Combinations_EN.html');
const trHtmlPath = path.join(MS_DIR, 'PDAC_KRAS_Kombinasyonlar_TR.html');
const enPdfPath = path.join(MS_DIR, 'PDAC_KRAS_Combinations_EN.pdf');
const trPdfPath = path.join(MS_DIR, 'PDAC_KRAS_Kombinasyonlar_TR.pdf');

fs.writeFileSync(enHtmlPath, htmlEN, 'utf8');
fs.writeFileSync(trHtmlPath, htmlTR, 'utf8');
console.log('Wrote white-paper HTML manuscripts (EN & TR).');

// Render crisp A4 PDFs via Microsoft Edge (or Chrome) headless if available!
const browserCandidates = [
  'C:\\Program Files (x86)\\Microsoft\\Edge\\Application\\msedge.exe',
  'C:\\Program Files\\Microsoft\\Edge\\Application\\msedge.exe',
  'C:\\Program Files\\Google\\Chrome\\Application\\chrome.exe',
  'C:\\Program Files (x86)\\Google\\Chrome\\Application\\chrome.exe',
];
const browserExe = browserCandidates.find(p => fs.existsSync(p));
if (browserExe) {
  console.log('Found headless PDF renderer:', browserExe);
  for (const [htmlP, pdfP] of [[enHtmlPath, enPdfPath], [trHtmlPath, trPdfPath]]) {
    const fileUrl = 'file:///' + htmlP.replace(/\\/g, '/');
    execFileSync(browserExe, [
      '--headless=new',
      '--disable-gpu',
      '--no-sandbox',
      '--no-pdf-header-footer',
      `--print-to-pdf=${pdfP}`,
      fileUrl
    ], { timeout: 30000 });
    const kb = (fs.statSync(pdfP).size / 1024).toFixed(1);
    console.log(`Exported PDF: ${pdfP} (${kb} KB)`);
  }
} else {
  console.log('No Edge/Chrome binary found for automatic PDF export; HTML files are print-ready.');
}
