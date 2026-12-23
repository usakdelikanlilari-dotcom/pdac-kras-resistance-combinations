// 02_analyze_and_score.mjs
// Rigorous multi-omics computational oncology analysis on live public datasets:
// - DepMap CRISPR (n=50 pancreas cell lines vs pan-cancer): essentiality, selectivity, KRAS-escape correlation
// - TCGA-PAAD (n=184 patients): KRAS allele distribution, driver co-alterations, MTAP co-deletion, amplification/overexpression,
//   and exact Kaplan-Meier + Log-Rank overall survival in KRAS-mutant patients
// - Open Targets v4: PDAC association, tractability, clinical drug pipeline, safety liabilities
// - ClinicalTrials.gov v2 + Europe PMC: 2026 clinical trial saturation & white-space index

import fs from 'node:fs';
import path from 'node:path';

const BASE_DIR = import.meta.dirname;
const DATA_DIR = path.join(BASE_DIR, 'data');
const OUT_DIR = path.join(BASE_DIR, 'results');
fs.mkdirSync(OUT_DIR, { recursive: true });

const panel = JSON.parse(fs.readFileSync(path.join(DATA_DIR, 'panel.json'), 'utf8'));
const otTargets = JSON.parse(fs.readFileSync(path.join(DATA_DIR, 'opentargets_targets.json'), 'utf8'));
const otAssoc = JSON.parse(fs.readFileSync(path.join(DATA_DIR, 'opentargets_assoc.json'), 'utf8'));
const tcga = JSON.parse(fs.readFileSync(path.join(DATA_DIR, 'tcga_paad.json'), 'utf8'));
const trials = JSON.parse(fs.readFileSync(path.join(DATA_DIR, 'clinical_trials.json'), 'utf8'));
const epmc = JSON.parse(fs.readFileSync(path.join(DATA_DIR, 'europe_pmc.json'), 'utf8'));

// ---------- Statistical helpers ----------
function mean(arr) {
  if (!arr.length) return null;
  return arr.reduce((a, b) => a + b, 0) / arr.length;
}

function std(arr) {
  if (arr.length < 2) return null;
  const m = mean(arr);
  return Math.sqrt(arr.reduce((s, x) => s + (x - m) ** 2, 0) / (arr.length - 1));
}

function quantile(arr, q) {
  if (!arr.length) return null;
  const s = [...arr].sort((a, b) => a - b);
  const pos = (s.length - 1) * q;
  const base = Math.floor(pos);
  const rest = pos - base;
  return s[base + 1] !== undefined ? s[base] + rest * (s[base + 1] - s[base]) : s[base];
}

// Regularized incomplete beta / normal approx for p-values
function erfc(x) {
  const z = Math.abs(x);
  const t = 1 / (1 + 0.5 * z);
  const ans = t * Math.exp(
    -z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 +
    t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 +
    t * (-0.82215223 + t * 0.17087277))))))))
  );
  return x >= 0 ? ans : 2 - ans;
}

function chi2Pval1df(chi2) {
  if (chi2 == null || !isFinite(chi2) || chi2 < 0) return 1;
  return erfc(Math.sqrt(chi2 / 2));
}

function pearson(xs, ys) {
  const n = xs.length;
  if (n < 5) return { r: null, p: null, n };
  const mx = mean(xs), my = mean(ys);
  let num = 0, dx2 = 0, dy2 = 0;
  for (let i = 0; i < n; i++) {
    const dx = xs[i] - mx, dy = ys[i] - my;
    num += dx * dy;
    dx2 += dx * dx;
    dy2 += dy * dy;
  }
  if (dx2 === 0 || dy2 === 0) return { r: 0, p: 1, n };
  const r = num / Math.sqrt(dx2 * dy2);
  // Fisher z approximation for two-sided p-value (good for n>=15)
  const clamped = Math.max(-0.9999, Math.min(0.9999, r));
  const tStat = Math.abs(clamped) * Math.sqrt((n - 2) / (1 - clamped * clamped));
  // Normal approx to Student-t for df >= 25 (conservative correction)
  const df = n - 2;
  const z = tStat * (1 - 1 / (4 * df)) / Math.sqrt(1 + (tStat * tStat) / (2 * df));
  const p = erfc(z / Math.SQRT2);
  return { r, p, n };
}

// Exact Kaplan-Meier median survival & Mantel-Haenszel Log-Rank Test
function kaplanMeierMedian(records) {
  // records: [{ time, event (1=dead, 0=censored) }]
  const sorted = [...records].sort((a, b) => a.time - b.time);
  const times = [...new Set(sorted.filter(r => r.event === 1).map(r => r.time))].sort((a, b) => a - b);
  let S = 1.0;
  let prevTime = 0;
  for (const t of times) {
    const atRisk = sorted.filter(r => r.time >= t).length;
    const deaths = sorted.filter(r => r.time === t && r.event === 1).length;
    if (atRisk > 0) S *= (1 - deaths / atRisk);
    if (S <= 0.5) return t;
    prevTime = t;
  }
  return null; // Not reached
}

function logRankTest(groupA, groupB) {
  // groupA = High expression, groupB = Low/Mid expression
  const all = [
    ...groupA.map(r => ({ ...r, g: 1 })),
    ...groupB.map(r => ({ ...r, g: 0 }))
  ];
  const eventTimes = [...new Set(all.filter(r => r.event === 1).map(r => r.time))].sort((a, b) => a - b);
  let O1 = 0, E1 = 0, V = 0;
  for (const t of eventTimes) {
    const n1 = groupA.filter(r => r.time >= t).length;
    const n0 = groupB.filter(r => r.time >= t).length;
    const n = n1 + n0;
    if (n <= 1) continue;
    const d1 = groupA.filter(r => r.time === t && r.event === 1).length;
    const d0 = groupB.filter(r => r.time === t && r.event === 1).length;
    const d = d1 + d0;
    const e1 = (n1 * d) / n;
    const v = (n1 * n0 * d * (n - d)) / (n * n * (n - 1));
    O1 += d1;
    E1 += e1;
    V += v;
  }
  if (V <= 0) return { chi2: 0, p: 1, oeRatio: 1, medA: kaplanMeierMedian(groupA), medB: kaplanMeierMedian(groupB) };
  const chi2 = ((O1 - E1) ** 2) / V;
  const p = chi2Pval1df(chi2);
  // Approximate hazard direction: O1/E1 > 1 means groupA (High expr) has MORE deaths than expected (worse OS)
  const oeRatio = O1 / E1;
  return {
    chi2, p, oeRatio, O1, E1,
    medHigh: kaplanMeierMedian(groupA),
    medLow: kaplanMeierMedian(groupB),
    nHigh: groupA.length,
    nLow: groupB.length
  };
}

// ---------- 1. Parse TCGA-PAAD Patient Cohort ----------
const sampleToPatient = {};
for (const s of tcga.samples) sampleToPatient[s.sampleId] = s.patientId;

const clinicalByPatient = {};
for (const row of tcga.clinicalPatient) {
  if (!clinicalByPatient[row.patientId]) clinicalByPatient[row.patientId] = {};
  clinicalByPatient[row.patientId][row.clinicalAttributeId] = row.value;
}

// Build gene alteration matrices by sampleId
const mutsByGeneSample = {};
const krasVariants = {};
for (const m of tcga.mutations) {
  const sym = tcga.entrezToSymbol[m.entrezGeneId];
  if (!sym) continue;
  if (!mutsByGeneSample[sym]) mutsByGeneSample[sym] = new Set();
  mutsByGeneSample[sym].add(m.sampleId);
  if (sym === 'KRAS') {
    const pc = m.proteinChange || 'Unknown';
    krasVariants[pc] = (krasVariants[pc] || 0) + 1;
  }
}

const cnaByGeneSample = {};
const cnaValuesObserved = new Set();
for (const c of tcga.cna) {
  const sym = tcga.entrezToSymbol[c.entrezGeneId];
  if (!sym) continue;
  const val = c.alteration ?? c.value;
  if (val == null) continue;
  if (!cnaByGeneSample[sym]) cnaByGeneSample[sym] = {};
  cnaByGeneSample[sym][c.sampleId] = val;
  cnaValuesObserved.add(val);
}

const mrnaByGeneSample = {};
const mrnaSamplesSet = new Set();
for (const r of tcga.mrnaZ) {
  const sym = tcga.entrezToSymbol[r.entrezGeneId];
  if (!sym || r.value == null || Number.isNaN(r.value)) continue;
  if (!mrnaByGeneSample[sym]) mrnaByGeneSample[sym] = {};
  mrnaByGeneSample[sym][r.sampleId] = r.value;
  mrnaSamplesSet.add(r.sampleId);
}

const allSampleIds = tcga.samples.map(s => s.sampleId);
const krasMutSamples = mutsByGeneSample['KRAS'] || new Set();
const tp53MutSamples = mutsByGeneSample['TP53'] || new Set();
const smad4MutSamples = mutsByGeneSample['SMAD4'] || new Set();
const cdkn2aAltSamples = new Set([
  ...(mutsByGeneSample['CDKN2A'] || []),
  ...Object.entries(cnaByGeneSample['CDKN2A'] || {}).filter(([, v]) => v === -2).map(([s]) => s)
]);
const mtapDelSamples = new Set(
  Object.entries(cnaByGeneSample['MTAP'] || {}).filter(([, v]) => v === -2).map(([s]) => s)
);

// Note: cBioPortal /discrete-copy-number/fetch returns ONLY non-zero or altered calls? Check!
const cnaDistinctSamples = new Set(tcga.cna.map(c => c.sampleId));
console.log('=== TCGA-PAAD COHORT SUMMARY ===');
console.log(`Total samples: ${allSampleIds.length} | mRNA profiled: ${mrnaSamplesSet.size} | CNA rows: ${tcga.cna.length} (values: ${[...cnaValuesObserved].sort().join(',')}, distinct samples w/ CNA rows: ${cnaDistinctSamples.size})`);
console.log(`KRAS mutated: ${krasMutSamples.size}/${allSampleIds.length} (${(100 * krasMutSamples.size / allSampleIds.length).toFixed(1)}%)`);
console.log(`KRAS alleles:`, Object.entries(krasVariants).sort((a, b) => b[1] - a[1]).map(([k, v]) => `${k}:${v}`).join(', '));
console.log(`TP53 mutated: ${tp53MutSamples.size} (${(100 * tp53MutSamples.size / allSampleIds.length).toFixed(1)}%)`);
console.log(`CDKN2A mut/homdel: ${cdkn2aAltSamples.size} (${(100 * cdkn2aAltSamples.size / allSampleIds.length).toFixed(1)}%)`);
console.log(`SMAD4 mutated: ${smad4MutSamples.size} (${(100 * smad4MutSamples.size / allSampleIds.length).toFixed(1)}%)`);
console.log(`MTAP homozygous deletion (-2): ${mtapDelSamples.size}/${allSampleIds.length} (${(100 * mtapDelSamples.size / allSampleIds.length).toFixed(1)}%)`);
const krasAndMtap = [...krasMutSamples].filter(s => mtapDelSamples.has(s)).length;
console.log(`KRAS-mut + MTAP-homdel co-occurrence: ${krasAndMtap}/${krasMutSamples.size} (${(100 * krasAndMtap / krasMutSamples.size).toFixed(1)}% of KRAS-mut PDAC!)`);

// Survival records for KRAS-mutant patients with mRNA data
const survivalBySample = {};
let osCount = 0;
for (const sId of allSampleIds) {
  const pId = sampleToPatient[sId];
  const clin = clinicalByPatient[pId];
  if (!clin) continue;
  const osMonths = parseFloat(clin.OS_MONTHS);
  const osStatus = clin.OS_STATUS; // e.g. "1:DECEASED" or "0:LIVING"
  if (!Number.isNaN(osMonths) && osMonths >= 0 && osStatus) {
    const event = osStatus.startsWith('1') ? 1 : 0;
    survivalBySample[sId] = { time: osMonths, event, stage: clin.AJCC_PATHOLOGIC_TUMOR_STAGE || 'NA' };
    osCount++;
  }
}
const krasOsSamples = [...krasMutSamples].filter(s => survivalBySample[s] && mrnaSamplesSet.has(s));
console.log(`Samples with valid OS: ${osCount} | KRAS-mutant with both OS + mRNA: ${krasOsSamples.length}`);
console.log(`Overall median OS of KRAS-mut TCGA-PAAD: ${kaplanMeierMedian(krasOsSamples.map(s => survivalBySample[s]))?.toFixed(1)} months\n`);

// ---------- 2. DepMap CRISPR KRAS Reference Vector (Pancreas Cell Lines) ----------
function getDepMapStats(symbol) {
  const t = otTargets[symbol];
  if (!t || !t.depMapEssentiality) return null;
  const pancTissue = t.depMapEssentiality.find(x => x.tissueName?.toLowerCase() === 'pancreas');
  const pancScreens = (pancTissue?.screens || []).filter(s => s.geneEffect != null);
  const pancMap = Object.fromEntries(pancScreens.map(s => [s.depmapId, s.geneEffect]));
  const pancEffects = pancScreens.map(s => s.geneEffect);

  const otherEffects = [];
  for (const tis of t.depMapEssentiality) {
    if (tis.tissueName?.toLowerCase() === 'pancreas') continue;
    for (const s of (tis.screens || [])) {
      if (s.geneEffect != null) otherEffects.push(s.geneEffect);
    }
  }
  const pancMean = mean(pancEffects);
  const otherMean = mean(otherEffects);
  const depFrac05 = pancEffects.length ? pancEffects.filter(e => e < -0.5).length / pancEffects.length : null;
  const depFrac10 = pancEffects.length ? pancEffects.filter(e => e < -1.0).length / pancEffects.length : null;
  // Selectivity: positive means MORE essential (more negative) in pancreas than other tissues
  const selectivity = (pancMean != null && otherMean != null) ? (otherMean - pancMean) : null;

  return {
    nPanc: pancEffects.length,
    nOther: otherEffects.length,
    pancMean,
    otherMean,
    selectivity,
    depFrac05,
    depFrac10,
    pancMap,
    isCommonEssential: Boolean(t.isEssential) || (otherMean != null && otherMean < -0.9)
  };
}

const krasDep = getDepMapStats('KRAS');
const krasPancIds = Object.keys(krasDep.pancMap);
const krasAddictedIds = krasPancIds.filter(id => krasDep.pancMap[id] <= -1.5);
const krasTolerantIds = krasPancIds.filter(id => krasDep.pancMap[id] > -1.0);
console.log(`=== DEPMAP CRISPR PANCREAS COHORT ===`);
console.log(`KRAS pancreas lines: n=${krasDep.nPanc} | mean=${krasDep.pancMean.toFixed(3)} | other tissues mean=${krasDep.otherMean.toFixed(3)} | selectivity=+${krasDep.selectivity.toFixed(3)}`);
console.log(`KRAS-Addicted lines (effect <= -1.5): n=${krasAddictedIds.length} | KRAS-Tolerant/Escape lines (effect > -1.0): n=${krasTolerantIds.length}\n`);

// Map Open Targets PDAC association scores
const otPdacMap = {};
for (const row of (otAssoc.pdac?.associatedTargets?.rows || [])) {
  otPdacMap[row.target.approvedSymbol] = {
    score: row.score,
    datatypes: Object.fromEntries(row.datatypeScores.map(d => [d.id, d.score]))
  };
}

// Helper for Open Targets stage ranking
const STAGE_RANK = {
  'APPROVAL': 4,
  'PHASE_3': 3,
  'PHASE_2_3': 2.5,
  'PHASE_2': 2,
  'PHASE_1_2': 1.5,
  'PHASE_1': 1,
  'EARLY_PHASE_1': 0.8,
  'PRECLINICAL': 0.4,
  'UNKNOWN': 0
};

// ---------- 3. Analyze Every Candidate Target (32 Targets) ----------
const targetRows = [];
for (const item of panel.filter(p => p.role === 'target')) {
  const sym = item.symbol;
  const ot = otTargets[sym] || {};
  const dep = getDepMapStats(sym);

  // A. DepMap KRAS correlation & escape differential across shared pancreas cell lines
  let krasCorr = { r: null, p: null, n: 0 };
  let krasEscapeShift = null; // mean(addicted) - mean(tolerant): POSITIVE means MORE essential in KRAS-tolerant escape lines!
  let meanInTolerant = null, meanInAddicted = null;
  if (dep) {
    const shared = krasPancIds.filter(id => dep.pancMap[id] != null);
    krasCorr = pearson(shared.map(id => dep.pancMap[id]), shared.map(id => krasDep.pancMap[id]));
    const tolVals = krasTolerantIds.map(id => dep.pancMap[id]).filter(v => v != null);
    const addVals = krasAddictedIds.map(id => dep.pancMap[id]).filter(v => v != null);
    meanInTolerant = mean(tolVals);
    meanInAddicted = mean(addVals);
    if (meanInTolerant != null && meanInAddicted != null) {
      krasEscapeShift = meanInAddicted - meanInTolerant;
    }
  }

  // B. TCGA-PAAD Patient Genomics & Survival (KRAS-mutant specific)
  const mutCountKras = [...krasMutSamples].filter(s => mutsByGeneSample[sym]?.has(s)).length;
  const ampCountKras = [...krasMutSamples].filter(s => cnaByGeneSample[sym]?.[s] === 2).length;
  const gainCountKras = [...krasMutSamples].filter(s => (cnaByGeneSample[sym]?.[s] ?? 0) >= 1).length;
  const mrnaMap = mrnaByGeneSample[sym] || {};
  const krasMutExpr = [...krasMutSamples].map(s => mrnaMap[s]).filter(v => v != null);
  const krasWtExpr = allSampleIds.filter(s => !krasMutSamples.has(s)).map(s => mrnaMap[s]).filter(v => v != null);
  const overexprCountKras = krasMutExpr.filter(v => v > 1.5).length;
  const meanExprKrasMut = mean(krasMutExpr);
  const meanExprKrasWt = mean(krasWtExpr);
  const exprShiftMutVsWt = (meanExprKrasMut != null && meanExprKrasWt != null) ? (meanExprKrasMut - meanExprKrasWt) : null;

  // Survival split in KRAS-mutant PDAC: Top Tertile (top 33%) vs Rest (bottom 67%)
  const osPairs = krasOsSamples.filter(s => mrnaMap[s] != null).map(s => ({
    s, z: mrnaMap[s], ...survivalBySample[s]
  }));
  let surv = null;
  if (osPairs.length >= 30) {
    const cutoff = quantile(osPairs.map(x => x.z), 0.67);
    const highGrp = osPairs.filter(x => x.z >= cutoff);
    const lowGrp = osPairs.filter(x => x.z < cutoff);
    surv = logRankTest(highGrp, lowGrp);
  }

  // Co-expression with YAP1 & FOSL1 (basal-like / KRAS-resistance transcriptional program) in KRAS-mut TCGA-PAAD
  const yapMap = mrnaByGeneSample['YAP1'] || {};
  const fosMap = mrnaByGeneSample['FOSL1'] || {};
  const sharedYap = [...krasMutSamples].filter(s => mrnaMap[s] != null && yapMap[s] != null);
  const yapExprCorr = pearson(sharedYap.map(s => mrnaMap[s]), sharedYap.map(s => yapMap[s]));
  const sharedFos = [...krasMutSamples].filter(s => mrnaMap[s] != null && fosMap[s] != null);
  const fosExprCorr = pearson(sharedFos.map(s => mrnaMap[s]), sharedFos.map(s => fosMap[s]));

  // C. Open Targets Druggability, Drugs & Safety
  const tract = ot.tractability || [];
  const hasSmClin = tract.some(t => t.modality === 'SM' && t.label === 'Approved Drug' && t.value) ||
                    tract.some(t => t.modality === 'SM' && t.label === 'Advanced Clinical' && t.value) ||
                    tract.some(t => t.modality === 'SM' && t.label === 'Phase 1 Clinical' && t.value);
  const hasSmPocket = tract.some(t => t.modality === 'SM' && (t.label === 'Structure with Ligand' || t.label === 'High-Quality Ligand' || t.label === 'Druggable Family') && t.value);
  const hasAbClin = tract.some(t => t.modality === 'AB' && (t.label === 'Approved Drug' || t.label === 'Advanced Clinical' || t.label === 'Phase 1 Clinical') && t.value);
  const hasProtac = tract.some(t => t.modality === 'PR' && t.value);

  const drugRows = ot.drugAndClinicalCandidates?.rows || [];
  let maxStageRank = 0;
  let maxStageLabel = 'NONE';
  const topDrugs = [];
  const seenDrug = new Set();
  for (const r of drugRows) {
    const rk = STAGE_RANK[r.maxClinicalStage] ?? 0;
    if (rk > maxStageRank) {
      maxStageRank = rk;
      maxStageLabel = r.maxClinicalStage;
    }
    const dName = r.drug?.name;
    if (dName && !seenDrug.has(dName)) {
      seenDrug.add(dName);
      topDrugs.push({ name: dName, stage: r.maxClinicalStage, rank: rk, type: r.drug?.drugType });
    }
  }
  topDrugs.sort((a, b) => b.rank - a.rank);

  const safetyCount = (ot.safetyLiabilities || []).length;
  const otPdacScore = otPdacMap[sym]?.score ?? 0;

  // D. ClinicalTrials.gov & Europe PMC
  const tr = trials.targetTrialCounts[sym] || {};
  const activePdacTrials = tr.activePdacTrials ?? 0;
  const activeKrasComboTrials = tr.activeKrasComboTrials ?? 0;
  const litHits = epmc[sym]?.hitCount2022_2026 ?? 0;

  // ---------- E. Transparent 5-Component Composite Priority Score (0-100) ----------
  // 1) Functional CRISPR & KRAS-Escape Score (0..1)
  //    Rewards: strong pancreas killing OR strong KRAS-tolerant escape enrichment OR pancreas selectivity
  const depStrength = dep?.pancMean != null ? Math.min(1, Math.max(0, (-dep.pancMean) / 1.2)) : 0;
  const depSelectivity = dep?.selectivity != null ? Math.min(1, Math.max(0, (dep.selectivity + 0.05) / 0.35)) : 0;
  const escapeBonus = (krasCorr.r != null && krasCorr.r < -0.15)
    ? Math.min(1, (-krasCorr.r) / 0.55)
    : (krasEscapeShift != null && krasEscapeShift > 0.05 ? Math.min(0.8, krasEscapeShift / 0.4) : 0);
  // Special precision note: PRMT5 / MAT2A dependency is biomarker-restricted to MTAP-deleted (~25% of PDAC),
  // which dilutes unselected pancreas mean! We still score strictly from observed data, and flag MTAP biomarker-stratified essentiality separately.
  const functionalScore = Math.min(1, 0.45 * depStrength + 0.25 * depSelectivity + 0.30 * escapeBonus);

  // 2) TCGA-PAAD Patient Genomics & Survival Impact (0..1)
  //    Rewards: worse survival when high (oeRatio > 1 & low p), overexpression/amp frequency, KRAS-mut upregulation, basal/YAP program link
  let survScore = 0;
  if (surv && surv.oeRatio > 1.0) {
    const negLogP = Math.min(3, -Math.log10(Math.max(1e-4, surv.p))); // p=0.05 -> 1.3, p=0.01 -> 2.0
    survScore = Math.min(1, negLogP / 2.2);
  }
  const altRate = (ampCountKras + overexprCountKras) / Math.max(1, krasMutSamples.size);
  const altScore = Math.min(1, altRate / 0.22);
  const mutEnrichScore = exprShiftMutVsWt != null ? Math.min(1, Math.max(0, (exprShiftMutVsWt + 0.1) / 0.8)) : 0;
  const patientScore = Math.min(1, 0.50 * survScore + 0.30 * altScore + 0.20 * mutEnrichScore);

  // 3) Druggability & Clinical Readiness (0..1)
  const stageScore = Math.min(1, maxStageRank / 4.0);
  const tractBonus = (hasSmClin || hasAbClin) ? 1.0 : (hasSmPocket || hasProtac ? 0.55 : 0.15);
  const drugScore = 0.65 * stageScore + 0.35 * tractBonus;

  // 4) Safety / Combo Tolerability Window (0..1)
  //    Critical for KRAS-inhibitor combinations: pan-essential genes & high safety liabilities get penalized!
  const essentialPenalty = dep?.isCommonEssential ? 0.55 : (dep?.otherMean != null && dep.otherMean < -0.5 ? 0.20 : 0.0);
  const liabilityPenalty = Math.min(0.45, safetyCount * 0.09);
  const safetyScore = Math.max(0.05, 1.0 - essentialPenalty - liabilityPenalty);

  // 5) Translational White-Space & 2022-2026 Momentum (0..1)
  //    High recent literature interest + NOT saturated with KRAS combo trials yet
  const litScore = Math.min(1, Math.log10(1 + litHits) / 2.2); // 150+ hits ~ 1.0
  const whiteSpaceFactor = activeKrasComboTrials === 0 ? 1.0 : (activeKrasComboTrials <= 2 ? 0.75 : (activeKrasComboTrials <= 5 ? 0.45 : 0.20));
  const whiteSpaceScore = 0.50 * litScore + 0.50 * whiteSpaceFactor;

  const compositeScore = 100 * (
    0.25 * functionalScore +
    0.25 * patientScore +
    0.20 * drugScore +
    0.15 * safetyScore +
    0.15 * whiteSpaceScore
  );

  targetRows.push({
    symbol: sym,
    axis: item.axis,
    compositeScore: Number(compositeScore.toFixed(1)),
    components: {
      functional: Number((functionalScore * 100).toFixed(1)),
      patientTcga: Number((patientScore * 100).toFixed(1)),
      druggability: Number((drugScore * 100).toFixed(1)),
      safetyWindow: Number((safetyScore * 100).toFixed(1)),
      whiteSpace: Number((whiteSpaceScore * 100).toFixed(1)),
    },
    depmap: dep ? {
      nPanc: dep.nPanc,
      pancMean: Number(dep.pancMean.toFixed(3)),
      otherMean: Number(dep.otherMean.toFixed(3)),
      selectivity: Number(dep.selectivity.toFixed(3)),
      depFrac05: Number((dep.depFrac05 * 100).toFixed(1)),
      isCommonEssential: dep.isCommonEssential,
      krasCorrR: krasCorr.r != null ? Number(krasCorr.r.toFixed(3)) : null,
      krasCorrP: krasCorr.p != null ? Number(krasCorr.p.toExponential(2)) : null,
      meanInAddicted: meanInAddicted != null ? Number(meanInAddicted.toFixed(3)) : null,
      meanInTolerant: meanInTolerant != null ? Number(meanInTolerant.toFixed(3)) : null,
      krasEscapeShift: krasEscapeShift != null ? Number(krasEscapeShift.toFixed(3)) : null,
    } : null,
    tcga: {
      mutKrasPct: Number((100 * mutCountKras / krasMutSamples.size).toFixed(1)),
      ampKrasPct: Number((100 * ampCountKras / krasMutSamples.size).toFixed(1)),
      gainKrasPct: Number((100 * gainCountKras / krasMutSamples.size).toFixed(1)),
      overexprKrasPct: Number((100 * overexprCountKras / Math.max(1, krasMutExpr.length)).toFixed(1)),
      exprShiftMutVsWt: exprShiftMutVsWt != null ? Number(exprShiftMutVsWt.toFixed(3)) : null,
      yapCorrR: yapExprCorr.r != null ? Number(yapExprCorr.r.toFixed(3)) : null,
      fosl1CorrR: fosExprCorr.r != null ? Number(fosExprCorr.r.toFixed(3)) : null,
      osLogRankP: surv ? Number(surv.p.toPrecision(3)) : null,
      osOeRatio: surv ? Number(surv.oeRatio.toFixed(2)) : null,
      osMedHighMonths: surv?.medHigh != null ? Number(surv.medHigh.toFixed(1)) : null,
      osMedLowMonths: surv?.medLow != null ? Number(surv.medLow.toFixed(1)) : null,
    },
    opentargets: {
      pdacScore: Number(otPdacScore.toFixed(3)),
      maxClinicalStage: maxStageLabel,
      uniqueDrugCount: ot.drugAndClinicalCandidates?.count ?? 0,
      topDrugs: topDrugs.slice(0, 4).map(d => `${d.name} (${d.stage})`),
      safetyLiabilities: safetyCount,
      hasSmClin, hasAbClin, hasProtac
    },
    clinicalLandscape: {
      activePdacTrials,
      activeKrasComboTrials,
      litHits2022_2026: litHits,
      sampleComboNcts: (tr.sampleComboNcts || []).slice(0, 3)
    }
  });
}

targetRows.sort((a, b) => b.compositeScore - a.compositeScore);

// ---------- 4. Special Precision Biomarker Check: MTAP-deleted vs MTAP-intact PDAC in DepMap & TCGA! ----------
// Check PRMT5 & MAT2A specifically in TCGA-PAAD MTAP-deleted subgroup and DepMap expression/dependency
const mtapDep = getDepMapStats('MTAP');
const prmt5Dep = getDepMapStats('PRMT5');
const mat2aDep = getDepMapStats('MAT2A');
let mtapPrmt5Info = {};
if (otTargets['MTAP']?.depMapEssentiality && prmt5Dep && mat2aDep) {
  const mtapPanc = otTargets['MTAP'].depMapEssentiality.find(x => x.tissueName?.toLowerCase() === 'pancreas')?.screens || [];
  // Low MTAP expression in DepMap pancreas lines proxies MTAP homozygous deletion!
  const mtapExprSorted = mtapPanc.filter(s => s.expression != null).sort((a, b) => a.expression - b.expression);
  const mtapNullLines = mtapExprSorted.filter(s => s.expression < 1.0); // near-zero log2(TPM+1) = homozygous deletion!
  const mtapIntactLines = mtapExprSorted.filter(s => s.expression >= 2.0);
  const prmt5InDel = mtapNullLines.map(s => prmt5Dep.pancMap[s.depmapId]).filter(v => v != null);
  const prmt5InIntact = mtapIntactLines.map(s => prmt5Dep.pancMap[s.depmapId]).filter(v => v != null);
  const mat2aInDel = mtapNullLines.map(s => mat2aDep.pancMap[s.depmapId]).filter(v => v != null);
  const mat2aInIntact = mtapIntactLines.map(s => mat2aDep.pancMap[s.depmapId]).filter(v => v != null);
  mtapPrmt5Info = {
    nMtapNullLines: mtapNullLines.length,
    nMtapIntactLines: mtapIntactLines.length,
    prmt5MeanInMtapNull: mean(prmt5InDel)?.toFixed(3),
    prmt5MeanInMtapIntact: mean(prmt5InIntact)?.toFixed(3),
    mat2aMeanInMtapNull: mean(mat2aInDel)?.toFixed(3),
    mat2aMeanInMtapIntact: mean(mat2aInIntact)?.toFixed(3),
    tcgaKrasMtapHomDelPct: Number((100 * krasAndMtap / krasMutSamples.size).toFixed(1)),
  };
}
console.log('=== PRECISION SYNTHETIC LETHALITY CHECK: MTAP-DELETED PDAC (chr9p21) ===');
console.log(JSON.stringify(mtapPrmt5Info, null, 2));

// ---------- 5. Print Ranked Summary Tables ----------
console.log('\n=== TOP 18 RATIONAL KRAS-COMBINATION TARGETS IN PDAC ===');
console.log(
  'Rank | Gene     | Axis                 | Score | DepMap(Panc) | Sel.   | r(KRAS) | EscShift | TCGA OS(Hi vs Lo) | LogRank p | MaxStage  | Safe | KRAS-Tr | Lit22-26'
);
console.log('-'.repeat(156));
targetRows.slice(0, 18).forEach((r, idx) => {
  const osStr = r.tcga.osMedHighMonths != null && r.tcga.osMedLowMonths != null
    ? `${r.tcga.osMedHighMonths} vs ${r.tcga.osMedLowMonths}m`
    : `${r.tcga.osMedHighMonths ?? 'NR'} vs ${r.tcga.osMedLowMonths ?? 'NR'}m`;
  const flag = r.depmap?.isCommonEssential ? '*' : ' ';
  console.log(
    `${String(idx + 1).padStart(4)} | ${(r.symbol + flag).padEnd(8)} | ${r.axis.padEnd(20)} | ${String(r.compositeScore).padStart(5)} | ` +
    `${String(r.depmap?.pancMean ?? 'NA').padStart(12)} | ${String(r.depmap?.selectivity ?? 'NA').padStart(6)} | ` +
    `${String(r.depmap?.krasCorrR ?? 'NA').padStart(7)} | ${String(r.depmap?.krasEscapeShift ?? 'NA').padStart(8)} | ` +
    `${osStr.padStart(17)} | ${String(r.tcga.osLogRankP ?? 'NA').padStart(9)} | ` +
    `${r.opentargets.maxClinicalStage.padEnd(9)} | ${String(r.components.safetyWindow).padStart(4)} | ` +
    `${String(r.clinicalLandscape.activeKrasComboTrials).padStart(7)} | ${String(r.clinicalLandscape.litHits2022_2026).padStart(8)}`
  );
});

console.log('\n=== STRONGEST KRAS-INDEPENDENT ESCAPE DRIVERS IN DEPMAP (Negative r with KRAS dependency!) ===');
const byEscape = [...targetRows]
  .filter(r => r.depmap?.krasCorrR != null)
  .sort((a, b) => a.depmap.krasCorrR - b.depmap.krasCorrR)
  .slice(0, 10);
for (const r of byEscape) {
  console.log(`  ${r.symbol.padEnd(8)} (${r.axis.padEnd(20)}): r=${r.depmap.krasCorrR} (p=${r.depmap.krasCorrP}) | Tolerant=${r.depmap.meanInTolerant} vs Addicted=${r.depmap.meanInAddicted} (shift=${r.depmap.krasEscapeShift > 0 ? '+' : ''}${r.depmap.krasEscapeShift})`);
}

console.log('\n=== STRONGEST WORSE-SURVIVAL DRIVERS IN KRAS-MUTANT TCGA-PAAD PATIENTS (Log-Rank p < 0.15) ===');
const bySurv = [...targetRows]
  .filter(r => r.tcga.osLogRankP != null && r.tcga.osOeRatio > 1.0 && r.tcga.osLogRankP < 0.15)
  .sort((a, b) => a.tcga.osLogRankP - b.tcga.osLogRankP);
for (const r of bySurv) {
  console.log(`  ${r.symbol.padEnd(8)} (${r.axis.padEnd(20)}): High=${r.tcga.osMedHighMonths}m vs Low=${r.tcga.osMedLowMonths}m | O/E=${r.tcga.osOeRatio} | log-rank p=${r.tcga.osLogRankP} | YAP1 r=${r.tcga.yapCorrR}, FOSL1 r=${r.tcga.fosl1CorrR}`);
}

// Map each KRAS-mutant sample to its primary KRAS allele (G12D, G12V, G12R, Q61, Other)
const sampleKrasAllele = {};
for (const m of tcga.mutations) {
  const sym = tcga.entrezToSymbol[m.entrezGeneId];
  if (sym !== 'KRAS') continue;
  const pc = m.proteinChange || 'Other';
  if (!sampleKrasAllele[m.sampleId]) sampleKrasAllele[m.sampleId] = pc;
}

// Compute allele-specific expression differences (G12D vs G12V vs G12R) across key targets
const alleleGroups = { G12D: [], G12V: [], G12R: [], Q61: [] };
for (const s of krasMutSamples) {
  const al = sampleKrasAllele[s] || '';
  if (al === 'G12D') alleleGroups.G12D.push(s);
  else if (al === 'G12V') alleleGroups.G12V.push(s);
  else if (al === 'G12R') alleleGroups.G12R.push(s);
  else if (al.startsWith('Q61')) alleleGroups.Q61.push(s);
}

const alleleProfile = {};
for (const sym of ['ATR','MET','ERBB2','ERBB3','CDK6','PRMT5','YAP1','PTPN11','PIK3CA','PIK3CG','ULK1','PIK3C3','NAMPT','WEE1']) {
  const m = mrnaByGeneSample[sym] || {};
  alleleProfile[sym] = {
    G12D: Number((mean(alleleGroups.G12D.map(s => m[s]).filter(v => v != null)) ?? 0).toFixed(3)),
    G12V: Number((mean(alleleGroups.G12V.map(s => m[s]).filter(v => v != null)) ?? 0).toFixed(3)),
    G12R: Number((mean(alleleGroups.G12R.map(s => m[s]).filter(v => v != null)) ?? 0).toFixed(3)),
    Q61:  Number((mean(alleleGroups.Q61.map(s => m[s]).filter(v => v != null)) ?? 0).toFixed(3)),
  };
}

// Biomarker-Driven Precision Combination Umbrella Coverage across KRAS-mut TCGA-PAAD (n=110 with OS+mRNA)
const cutoffs = {};
for (const g of ['ATR','MET','YAP1','ERBB2','ERBB3','CDK6','PTPN11','PIK3C3','WEE1']) {
  const vals = krasOsSamples.map(s => mrnaByGeneSample[g]?.[s]).filter(v => v != null);
  cutoffs[g] = quantile(vals, 0.67);
}
const umbrella = {
  totalKrasOs: krasOsSamples.length,
  arms: {
    'Arm1_MTAP_del_PRMT5': [],
    'Arm2_MET_YAP1_Basal': [],
    'Arm3_ATR_RepStress': [],
    'Arm4_ERBB2_ERBB3_RTK': [],
    'Arm5_CDK6_CellCycle': [],
  },
  overlapCounts: { zero: 0, one: 0, twoPlus: 0 }
};
const patientArmMap = {};
for (const s of krasOsSamples) {
  const matched = [];
  if (mtapDelSamples.has(s)) { umbrella.arms.Arm1_MTAP_del_PRMT5.push(s); matched.push('MTAP/PRMT5'); }
  const metHi = (mrnaByGeneSample['MET']?.[s] ?? -9) >= cutoffs['MET'] || cnaByGeneSample['MET']?.[s] === 2;
  const yapHi = (mrnaByGeneSample['YAP1']?.[s] ?? -9) >= cutoffs['YAP1'] || cnaByGeneSample['YAP1']?.[s] === 2;
  if (metHi && yapHi) { umbrella.arms.Arm2_MET_YAP1_Basal.push(s); matched.push('MET+YAP1'); }
  const atrHi = (mrnaByGeneSample['ATR']?.[s] ?? -9) >= cutoffs['ATR'] || cnaByGeneSample['ATR']?.[s] === 2;
  if (atrHi) { umbrella.arms.Arm3_ATR_RepStress.push(s); matched.push('ATR'); }
  const herAmpOrHi = cnaByGeneSample['ERBB2']?.[s] === 2 || cnaByGeneSample['ERBB3']?.[s] === 2 ||
                     (mrnaByGeneSample['ERBB2']?.[s] ?? -9) >= cutoffs['ERBB2'] ||
                     (mrnaByGeneSample['ERBB3']?.[s] ?? -9) >= cutoffs['ERBB3'];
  if (herAmpOrHi) { umbrella.arms.Arm4_ERBB2_ERBB3_RTK.push(s); matched.push('HER2/3'); }
  const cdk6Hi = (mrnaByGeneSample['CDK6']?.[s] ?? -9) >= cutoffs['CDK6'] || cnaByGeneSample['CDK6']?.[s] === 2;
  if (cdk6Hi) { umbrella.arms.Arm5_CDK6_CellCycle.push(s); matched.push('CDK6'); }

  patientArmMap[s] = matched;
  if (matched.length === 0) umbrella.overlapCounts.zero++;
  else if (matched.length === 1) umbrella.overlapCounts.one++;
  else umbrella.overlapCounts.twoPlus++;
}

// Compute survival of each umbrella arm vs non-arm KRAS-mutant patients!
const umbrellaStats = {};
for (const [arm, ids] of Object.entries(umbrella.arms)) {
  const idSet = new Set(ids);
  const inArm = ids.map(s => survivalBySample[s]);
  const outArm = krasOsSamples.filter(s => !idSet.has(s)).map(s => survivalBySample[s]);
  const lr = (inArm.length >= 8 && outArm.length >= 8) ? logRankTest(inArm, outArm) : null;
  umbrellaStats[arm] = {
    n: ids.length,
    pct: Number((100 * ids.length / krasOsSamples.length).toFixed(1)),
    medianOsMonths: lr?.medHigh != null ? Number(lr.medHigh.toFixed(1)) : null,
    otherMedianOsMonths: lr?.medLow != null ? Number(lr.medLow.toFixed(1)) : null,
    oeRatio: lr ? Number(lr.oeRatio.toFixed(2)) : null,
    logRankP: lr ? Number(lr.p.toPrecision(3)) : null
  };
}

// Compare high-risk resistance-primed (ATR-hi OR MET+YAP1-hi) vs baseline KRAS-mutant PDAC!
const highRiskIds = new Set([...umbrella.arms.Arm2_MET_YAP1_Basal, ...umbrella.arms.Arm3_ATR_RepStress]);
const highRiskSurv = logRankTest(
  [...highRiskIds].map(s => survivalBySample[s]),
  krasOsSamples.filter(s => !highRiskIds.has(s)).map(s => survivalBySample[s])
);
console.log('\n=== PRECISION UMBRELLA TRIAL STRATIFICATION (TCGA-PAAD KRAS-mut, n=' + krasOsSamples.length + ') ===');
console.log('Coverage: 0 arms =', umbrella.overlapCounts.zero, '| 1 arm =', umbrella.overlapCounts.one, '| >=2 arms (polyclonal risk) =', umbrella.overlapCounts.twoPlus,
  `(${(100 * (umbrella.overlapCounts.one + umbrella.overlapCounts.twoPlus) / krasOsSamples.length).toFixed(1)}% matched to >=1 arm!)`);
for (const [arm, st] of Object.entries(umbrellaStats)) {
  console.log(`  ${arm.padEnd(24)}: n=${String(st.n).padStart(2)} (${String(st.pct).padStart(4)}%) | Med OS = ${st.medianOsMonths ?? 'NR'}m vs ${st.otherMedianOsMonths ?? 'NR'}m | O/E=${st.oeRatio} | p=${st.logRankP}`);
}
console.log(`  >> COMPOSITE HIGH-RISK (ATR-hi OR MET+YAP1-hi, n=${highRiskIds.size}/${krasOsSamples.length}): Med OS = ${highRiskSurv.medHigh?.toFixed(1)}m vs ${highRiskSurv.medLow?.toFixed(1)}m | O/E=${highRiskSurv.oeRatio.toFixed(2)} | p=${highRiskSurv.p.toExponential(2)}`);

console.log('\n=== KRAS ALLELE-SPECIFIC EXPRESSION (Mean mRNA Z-score in TCGA-PAAD) ===');
console.log(`Allele counts: G12D=${alleleGroups.G12D.length}, G12V=${alleleGroups.G12V.length}, G12R=${alleleGroups.G12R.length}, Q61=${alleleGroups.Q61.length}`);
for (const [sym, vals] of Object.entries(alleleProfile)) {
  console.log(`  ${sym.padEnd(8)}: G12D=${String(vals.G12D).padStart(6)} | G12V=${String(vals.G12V).padStart(6)} | G12R=${String(vals.G12R).padStart(6)} | Q61=${String(vals.Q61).padStart(6)}`);
}

// Save structured outputs (JSON + CSV)
const summary = {
  generatedAt: new Date().toISOString(),
  cohort: {
    tcgaTotalSamples: allSampleIds.length,
    tcgaKrasMutCount: krasMutSamples.size,
    tcgaKrasMutPct: Number((100 * krasMutSamples.size / allSampleIds.length).toFixed(1)),
    krasAlleles: krasVariants,
    tp53MutCount: tp53MutSamples.size,
    cdkn2aAltCount: cdkn2aAltSamples.size,
    smad4MutCount: smad4MutSamples.size,
    mtapHomDelCount: mtapDelSamples.size,
    krasMtapCoOccurCount: krasAndMtap,
    krasOsMrnaCount: krasOsSamples.length,
    krasMedianOsMonths: Number(kaplanMeierMedian(krasOsSamples.map(s => survivalBySample[s])).toFixed(1)),
    depmapPancreasLines: krasDep.nPanc,
    depmapKrasAddictedLines: krasAddictedIds.length,
    depmapKrasTolerantLines: krasTolerantIds.length,
    activePdacKrasTrialsTotal: trials.krasTotalActive
  },
  mtapPrecisionSubgroup: mtapPrmt5Info,
  umbrellaStratification: {
    totalKrasOs: krasOsSamples.length,
    overlapCounts: umbrella.overlapCounts,
    arms: umbrellaStats,
    compositeHighRiskAtrOrMetYap: {
      n: highRiskIds.size,
      pct: Number((100 * highRiskIds.size / krasOsSamples.length).toFixed(1)),
      medHighMonths: Number(highRiskSurv.medHigh?.toFixed(1)),
      medLowMonths: Number(highRiskSurv.medLow?.toFixed(1)),
      oeRatio: Number(highRiskSurv.oeRatio.toFixed(2)),
      logRankP: Number(highRiskSurv.p.toExponential(3))
    }
  },
  alleleProfile,
  rankedTargets: targetRows
};

fs.writeFileSync(path.join(OUT_DIR, 'pdac_combination_analysis.json'), JSON.stringify(summary, null, 2));

const csvHeader = [
  'Rank','Symbol','Axis','CompositeScore','FunctionalScore','TCGAScore','DruggabilityScore','SafetyScore','WhiteSpaceScore',
  'DepMap_PancMean','DepMap_OtherMean','DepMap_Selectivity','DepMap_CommonEssential','DepMap_KRAS_CorrR','DepMap_KRAS_EscapeShift',
  'TCGA_AmpPct','TCGA_OverexprPct','TCGA_OS_MedHigh_mo','TCGA_OS_MedLow_mo','TCGA_OS_OERatio','TCGA_OS_LogRankP',
  'TCGA_YAP1_CorrR','TCGA_FOSL1_CorrR','OT_PDAC_Score','OT_MaxStage','OT_SafetyLiabilities','Active_PDAC_Trials','Active_KRAS_Combo_Trials','Lit_2022_2026'
].join(',');
const csvRows = targetRows.map((r, i) => [
  i + 1, r.symbol, `"${r.axis}"`, r.compositeScore, r.components.functional, r.components.patientTcga,
  r.components.druggability, r.components.safetyWindow, r.components.whiteSpace,
  r.depmap?.pancMean ?? '', r.depmap?.otherMean ?? '', r.depmap?.selectivity ?? '', r.depmap?.isCommonEssential ?? '',
  r.depmap?.krasCorrR ?? '', r.depmap?.krasEscapeShift ?? '',
  r.tcga.ampKrasPct, r.tcga.overexprKrasPct, r.tcga.osMedHighMonths ?? '', r.tcga.osMedLowMonths ?? '',
  r.tcga.osOeRatio ?? '', r.tcga.osLogRankP ?? '', r.tcga.yapCorrR ?? '', r.tcga.fosl1CorrR ?? '',
  r.opentargets.pdacScore, r.opentargets.maxClinicalStage, r.opentargets.safetyLiabilities,
  r.clinicalLandscape.activePdacTrials, r.clinicalLandscape.activeKrasComboTrials, r.clinicalLandscape.litHits2022_2026
].join(','));
fs.writeFileSync(path.join(OUT_DIR, 'pdac_ranked_targets.csv'), [csvHeader, ...csvRows].join('\n'));
console.log(`\nSaved JSON & CSV outputs to ${OUT_DIR}`);
