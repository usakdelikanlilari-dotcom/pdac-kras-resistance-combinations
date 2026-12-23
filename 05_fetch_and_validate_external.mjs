// 05_fetch_and_validate_external.mjs
// Blind external validation of Phase 1 PDAC KRAS-resistance findings across 4 INDEPENDENT human cohorts (>2,900 patients!):
//   1) pancreas_cptac_gdc (n=183, CPTAC GDC 2025) - mRNA + Mutations + CNA + OS
//   2) paad_cptac_2021    (n=140, CPTAC Cell 2021) - MASS-SPEC PROTEOMICS + mRNA + Mutations + Survival
//   3) paad_qcmg_uq_2016  (n=456, QCMG Nature 2016) - mRNA + Mutations + Survival
//   4) pdac_msk_2024      (n=2,336, MSK Nat Med 2024) - Large-scale clinical DNA + CNA + OS

import fs from 'node:fs';
import path from 'node:path';

const BASE_DIR = import.meta.dirname;
const DATA_DIR = path.join(BASE_DIR, 'data');
const OUT_DIR = path.join(BASE_DIR, 'results');
const API = 'https://www.cbioportal.org/api';

const KEY_GENES = [
  'KRAS', 'TP53', 'CDKN2A', 'SMAD4', 'MTAP',
  'ATR', 'MET', 'YAP1', 'WWTR1', 'TEAD1',
  'ERBB2', 'ERBB3', 'EGFR', 'PTPN11',
  'CDK6', 'CDK4', 'WEE1', 'PRMT5', 'MAT2A',
  'NAMPT', 'PIK3C3', 'ULK1', 'FOSL1', 'MYC', 'BRD4'
];

async function fetchJson(url, opts = {}, retries = 2) {
  for (let i = 0; i <= retries; i++) {
    try {
      const r = await fetch(url, { ...opts, signal: AbortSignal.timeout(30000) });
      if (!r.ok) throw new Error(`HTTP ${r.status}: ${(await r.text()).slice(0, 180)}`);
      return await r.json();
    } catch (e) {
      if (i === retries) throw e;
      await new Promise(res => setTimeout(res, 900 * (i + 1)));
    }
  }
}

// Statistical utilities
function mean(a) { return a.length ? a.reduce((s, x) => s + x, 0) / a.length : null; }
function variance(a) {
  if (a.length < 2) return 0;
  const m = mean(a);
  return a.reduce((s, x) => s + (x - m) ** 2, 0) / (a.length - 1);
}
function quantile(arr, q) {
  const s = [...arr].sort((a, b) => a - b);
  const pos = (s.length - 1) * q;
  const b = Math.floor(pos);
  return s[b + 1] !== undefined ? s[b] + (pos - b) * (s[b + 1] - s[b]) : s[b];
}
function erfc(x) {
  const z = Math.abs(x), t = 1 / (1 + 0.5 * z);
  const ans = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 +
    t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 +
    t * (-0.82215223 + t * 0.17087277)))))))));
  return x >= 0 ? ans : 2 - ans;
}
function pearson(xs, ys) {
  const n = xs.length;
  if (n < 8) return { r: null, p: null, n };
  const mx = mean(xs), my = mean(ys);
  let num = 0, dx2 = 0, dy2 = 0;
  for (let i = 0; i < n; i++) {
    const dx = xs[i] - mx, dy = ys[i] - my;
    num += dx * dy; dx2 += dx * dx; dy2 += dy * dy;
  }
  if (!dx2 || !dy2) return { r: 0, p: 1, n };
  const r = num / Math.sqrt(dx2 * dy2);
  const c = Math.max(-0.9999, Math.min(0.9999, r));
  const t = Math.abs(c) * Math.sqrt((n - 2) / (1 - c * c));
  const df = n - 2;
  const z = t * (1 - 1 / (4 * df)) / Math.sqrt(1 + (t * t) / (2 * df));
  return { r: Number(r.toFixed(3)), p: Number(erfc(z / Math.SQRT2).toPrecision(3)), n };
}
function welch(a, b) {
  if (a.length < 4 || b.length < 4) return { diff: null, t: null, p: null };
  const ma = mean(a), mb = mean(b), va = variance(a), vb = variance(b);
  const se = Math.sqrt(va / a.length + vb / b.length);
  if (!se) return { diff: 0, t: 0, p: 1 };
  const t = (ma - mb) / se;
  const df = ((va / a.length + vb / b.length) ** 2) /
    (((va / a.length) ** 2) / (a.length - 1) + ((vb / b.length) ** 2) / (b.length - 1));
  const z = Math.abs(t) * (1 - 1 / (4 * df)) / Math.sqrt(1 + (t * t) / (2 * df));
  return { diff: Number((ma - mb).toFixed(3)), t: Number(t.toFixed(2)), p: Number(erfc(z / Math.SQRT2).toPrecision(3)) };
}
function kmMedian(recs) {
  const sorted = [...recs].sort((a, b) => a.time - b.time);
  const times = [...new Set(sorted.filter(r => r.event === 1).map(r => r.time))].sort((a, b) => a - b);
  let S = 1.0;
  for (const t of times) {
    const atRisk = sorted.filter(r => r.time >= t).length;
    const d = sorted.filter(r => r.time === t && r.event === 1).length;
    if (atRisk > 0) S *= (1 - d / atRisk);
    if (S <= 0.5) return Number(t.toFixed(1));
  }
  return null;
}
function logRank(A, B) {
  const all = [...A, ...B];
  const times = [...new Set(all.filter(r => r.event === 1).map(r => r.time))].sort((a, b) => a - b);
  let O1 = 0, E1 = 0, V = 0;
  for (const t of times) {
    const n1 = A.filter(r => r.time >= t).length, n0 = B.filter(r => r.time >= t).length;
    const n = n1 + n0;
    if (n <= 1) continue;
    const d1 = A.filter(r => r.time === t && r.event === 1).length;
    const d0 = B.filter(r => r.time === t && r.event === 1).length;
    const d = d1 + d0;
    O1 += d1; E1 += (n1 * d) / n;
    V += (n1 * n0 * d * (n - d)) / (n * n * (n - 1));
  }
  const chi2 = V > 0 ? ((O1 - E1) ** 2) / V : 0;
  return {
    nHigh: A.length, nLow: B.length,
    medHigh: kmMedian(A), medLow: kmMedian(B),
    oe: E1 > 0 ? Number((O1 / E1).toFixed(2)) : 1,
    p: Number(erfc(Math.sqrt(chi2 / 2)).toPrecision(3))
  };
}

// Extract OS from diverse cBioPortal clinical schemas
function extractSurvival(clinByPatient) {
  const out = {};
  for (const [pid, c] of Object.entries(clinByPatient)) {
    // 1. Standard OS_MONTHS / OS_STATUS
    if (c.OS_MONTHS != null && c.OS_STATUS) {
      const m = parseFloat(c.OS_MONTHS);
      if (!Number.isNaN(m) && m >= 0) {
        const ev = (/^1|DECEASED|DEAD/i.test(c.OS_STATUS)) ? 1 : 0;
        out[pid] = { time: m, event: ev };
        continue;
      }
    }
    // 2. CPTAC 2021 style: FOLLOW_UP_DAYS / VITAL_STATUS or DAYS_TO_DEATH / DAYS_TO_LAST_FOLLOWUP
    const vital = c.VITAL_STATUS || c.PATIENT_VITAL_STATUS || c.STATUS || '';
    const dDeath = parseFloat(c.DAYS_TO_DEATH ?? c.SURVIVAL_DAYS ?? c.FOLLOW_UP_DAYS ?? c.OS_DAYS ?? '');
    const dFup = parseFloat(c.DAYS_TO_LAST_FOLLOWUP ?? c.FOLLOW_UP_DAYS ?? c.LAST_FOLLOW_UP_DAYS ?? '');
    if (/DEAD|DECEASED/i.test(vital) && !Number.isNaN(dDeath) && dDeath >= 0) {
      out[pid] = { time: dDeath / 30.4375, event: 1 };
    } else if (/ALIVE|LIVING/i.test(vital) && !Number.isNaN(dFup) && dFup >= 0) {
      out[pid] = { time: dFup / 30.4375, event: 0 };
    }
  }
  return out;
}

async function pullCohort(studyId, entrezIds, entrezToSym, opts) {
  const [samples, clinRows, clinAttrs] = await Promise.all([
    fetchJson(`${API}/studies/${studyId}/samples?projection=SUMMARY`),
    fetchJson(`${API}/studies/${studyId}/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY`),
    fetchJson(`${API}/studies/${studyId}/clinical-attributes`)
  ]);
  const sampleIds = samples.map(s => s.sampleId);
  const sampleToPatient = Object.fromEntries(samples.map(s => [s.sampleId, s.patientId]));
  const clinByPatient = {};
  for (const r of clinRows) {
    if (!clinByPatient[r.patientId]) clinByPatient[r.patientId] = {};
    clinByPatient[r.patientId][r.clinicalAttributeId] = r.value;
  }

  // Batch sampleIds for large cohorts like MSK 2336
  async function fetchBatched(url, extra = {}) {
    const all = [];
    const CHUNK = 600;
    for (let i = 0; i < sampleIds.length; i += CHUNK) {
      const batch = sampleIds.slice(i, i + CHUNK);
      const res = await fetchJson(url, {
        method: 'POST',
        headers: { 'content-type': 'application/json' },
        body: JSON.stringify({ sampleIds: batch, entrezGeneIds: entrezIds, ...extra })
      });
      all.push(...res);
    }
    return all;
  }

  const tasks = {};
  if (opts.mutProfile) tasks.muts = fetchBatched(`${API}/molecular-profiles/${opts.mutProfile}/mutations/fetch?projection=SUMMARY`);
  if (opts.cnaProfile) tasks.cna = fetchBatched(`${API}/molecular-profiles/${opts.cnaProfile}/discrete-copy-number/fetch?projection=SUMMARY`);
  if (opts.mrnaProfile) tasks.mrna = fetchBatched(`${API}/molecular-profiles/${opts.mrnaProfile}/molecular-data/fetch?projection=SUMMARY`);
  if (opts.protProfile) tasks.prot = fetchBatched(`${API}/molecular-profiles/${opts.protProfile}/molecular-data/fetch?projection=SUMMARY`);

  const entries = Object.entries(tasks);
  const resolved = await Promise.all(entries.map(([, p]) => p));
  const data = Object.fromEntries(entries.map(([k], i) => [k, resolved[i]]));

  // Organize maps
  const krasAllele = {};
  const mutsByGene = {};
  for (const m of (data.muts || [])) {
    const sym = entrezToSym[m.entrezGeneId];
    if (!sym) continue;
    if (!mutsByGene[sym]) mutsByGene[sym] = new Set();
    mutsByGene[sym].add(m.sampleId);
    if (sym === 'KRAS' && !krasAllele[m.sampleId]) krasAllele[m.sampleId] = m.proteinChange || 'Other';
  }
  const cnaByGene = {};
  for (const c of (data.cna || [])) {
    const sym = entrezToSym[c.entrezGeneId];
    const v = c.alteration ?? c.value;
    if (!sym || v == null) continue;
    if (!cnaByGene[sym]) cnaByGene[sym] = {};
    cnaByGene[sym][c.sampleId] = v;
  }
  const mrnaByGene = {};
  for (const r of (data.mrna || [])) {
    const sym = entrezToSym[r.entrezGeneId];
    if (!sym || r.value == null || Number.isNaN(r.value)) continue;
    if (!mrnaByGene[sym]) mrnaByGene[sym] = {};
    mrnaByGene[sym][r.sampleId] = r.value;
  }
  const protByGene = {};
  for (const r of (data.prot || [])) {
    const sym = entrezToSym[r.entrezGeneId];
    if (!sym || r.value == null || Number.isNaN(r.value)) continue;
    if (!protByGene[sym]) protByGene[sym] = {};
    protByGene[sym][r.sampleId] = r.value;
  }

  const survByPat = extractSurvival(clinByPatient);
  const osAttrs = clinAttrs.filter(a => /OS|SURV|VITAL|DEATH|FOLLOW/i.test(a.clinicalAttributeId)).map(a => a.clinicalAttributeId);

  return { studyId, sampleIds, sampleToPatient, clinByPatient, survByPat, osAttrs, krasAllele, mutsByGene, cnaByGene, mrnaByGene, protByGene };
}

function runBlindSurvivalPanel(name, cohort, exprMap, krasOnly = true) {
  const candidateSamples = krasOnly ? Object.keys(cohort.krasAllele) : cohort.sampleIds;
  // Deduplicate by patientId (important for MSK where a patient may have >1 sample)
  const seenPat = new Set();
  const valid = [];
  for (const s of candidateSamples) {
    const pid = cohort.sampleToPatient[s];
    if (seenPat.has(pid)) continue;
    const sv = cohort.survByPat[pid];
    if (!sv) continue;
    seenPat.add(pid);
    valid.push({ s, pid, ...sv });
  }
  const results = { name, nPatients: valid.length, medianOs: kmMedian(valid), genes: {}, composites: {} };
  const targets = ['ATR', 'MET', 'YAP1', 'PTPN11', 'CDK6', 'WEE1', 'PRMT5', 'ERBB2', 'ERBB3', 'NAMPT', 'PIK3C3'];
  for (const g of targets) {
    const map = exprMap[g] || {};
    const sub = valid.filter(x => map[x.s] != null);
    if (sub.length < 24) continue;
    const cut = quantile(sub.map(x => map[x.s]), 0.67);
    const hi = sub.filter(x => map[x.s] >= cut);
    const lo = sub.filter(x => map[x.s] < cut);
    results.genes[g] = logRank(hi, lo);
  }
  // MET+YAP1 composite & ATR-or-MET+YAP1 composite
  const subAll = valid.filter(x => exprMap['ATR']?.[x.s] != null && exprMap['MET']?.[x.s] != null && exprMap['YAP1']?.[x.s] != null);
  if (subAll.length >= 24) {
    const cAtr = quantile(subAll.map(x => exprMap['ATR'][x.s]), 0.67);
    const cMet = quantile(subAll.map(x => exprMap['MET'][x.s]), 0.67);
    const cYap = quantile(subAll.map(x => exprMap['YAP1'][x.s]), 0.67);
    const metYapHi = subAll.filter(x => exprMap['MET'][x.s] >= cMet && exprMap['YAP1'][x.s] >= cYap);
    const metYapLo = subAll.filter(x => !(exprMap['MET'][x.s] >= cMet && exprMap['YAP1'][x.s] >= cYap));
    if (metYapHi.length >= 6) results.composites['MET+YAP1'] = logRank(metYapHi, metYapLo);

    const anyHi = subAll.filter(x => exprMap['ATR'][x.s] >= cAtr || (exprMap['MET'][x.s] >= cMet && exprMap['YAP1'][x.s] >= cYap));
    const anyLo = subAll.filter(x => !(exprMap['ATR'][x.s] >= cAtr || (exprMap['MET'][x.s] >= cMet && exprMap['YAP1'][x.s] >= cYap)));
    if (anyHi.length >= 8) results.composites['ATR_OR_MET+YAP1'] = logRank(anyHi, anyLo);
  }
  return results;
}

async function main() {
  const t0 = Date.now();
  const genesResp = await fetchJson(`${API}/genes/fetch?geneIdType=HUGO_GENE_SYMBOL`, {
    method: 'POST', headers: { 'content-type': 'application/json' }, body: JSON.stringify(KEY_GENES)
  });
  const entrezIds = genesResp.map(g => g.entrezGeneId);
  const entrezToSym = Object.fromEntries(genesResp.map(g => [g.entrezGeneId, g.hugoGeneSymbol]));

  console.log('Pulling 4 independent PDAC cohorts in parallel...');
  const [cptacGdc, cptac2021, qcmg, msk2024] = await Promise.all([
    pullCohort('pancreas_cptac_gdc', entrezIds, entrezToSym, {
      mutProfile: 'pancreas_cptac_gdc_mutations',
      cnaProfile: 'pancreas_cptac_gdc_cna',
      mrnaProfile: 'pancreas_cptac_gdc_mrna_seq_tpm_Zscores'
    }),
    pullCohort('paad_cptac_2021', entrezIds, entrezToSym, {
      mutProfile: 'paad_cptac_2021_mutations',
      mrnaProfile: 'paad_cptac_2021_rna_seq_v2_mrna_median_all_sample_Zscores',
      protProfile: 'paad_cptac_2021_protein_quantification_zscores'
    }),
    pullCohort('paad_qcmg_uq_2016', entrezIds, entrezToSym, {
      mutProfile: 'paad_qcmg_uq_2016_mutations',
      mrnaProfile: 'paad_qcmg_uq_2016_rna_seq_v2_mrna_median_all_sample_Zscores'
    }),
    pullCohort('pdac_msk_2024', entrezIds, entrezToSym, {
      mutProfile: 'pdac_msk_2024_mutations',
      cnaProfile: 'pdac_msk_2024_cna'
    })
  ]);

  console.log(`Fetched all 4 cohorts in ${((Date.now() - t0)/1000).toFixed(1)}s!\n`);
  for (const c of [cptacGdc, cptac2021, qcmg, msk2024]) {
    const nKras = Object.keys(c.krasAllele).length;
    console.log(`[${c.studyId}] samples=${c.sampleIds.length} | KRAS-mut=${nKras} (${(100*nKras/c.sampleIds.length).toFixed(1)}%) | OS patients=${Object.keys(c.survByPat).length} | osAttrs=${c.osAttrs.slice(0,6).join(',')}`);
  }

  // ---- TEST 1: BLIND SURVIVAL VALIDATION (mRNA in CPTAC GDC + QCMG, PROTEIN in CPTAC 2021!) ----
  const survCptacMrna = runBlindSurvivalPanel('CPTAC-2025 mRNA (KRAS-mut)', cptacGdc, cptacGdc.mrnaByGene, true);
  const survCptacProt = runBlindSurvivalPanel('CPTAC-2021 PROTEIN (KRAS-mut)', cptac2021, cptac2021.protByGene, true);
  const survCptac21Mrna = runBlindSurvivalPanel('CPTAC-2021 mRNA (KRAS-mut)', cptac2021, cptac2021.mrnaByGene, true);
  const survQcmgMrna = runBlindSurvivalPanel('QCMG-2016 mRNA (KRAS-mut)', qcmg, qcmg.mrnaByGene, true);

  console.log('\n=== BLIND EXTERNAL SURVIVAL VALIDATION (Pre-specified Top 33% Tertile) ===');
  for (const res of [survCptacMrna, survCptacProt, survCptac21Mrna, survQcmgMrna]) {
    console.log(`\n>> ${res.name} (n=${res.nPatients}, cohort Med OS=${res.medianOs}m)`);
    for (const [g, st] of Object.entries(res.genes)) {
      const dir = st.oe > 1.05 ? 'WORSE' : (st.oe < 0.95 ? 'better' : 'flat');
      console.log(`   ${g.padEnd(8)}: High=${String(st.medHigh ?? 'NR').padStart(5)}m vs Low=${String(st.medLow ?? 'NR').padStart(5)}m | O/E=${String(st.oe).padStart(4)} (${dir.padEnd(6)}) | p=${st.p}`);
    }
    for (const [comp, st] of Object.entries(res.composites)) {
      console.log(`   [COMP] ${comp.padEnd(16)}: High=${st.medHigh ?? 'NR'}m vs Low=${st.medLow ?? 'NR'}m | O/E=${st.oe} | p=${st.p}`);
    }
  }

  // ---- TEST 2: PROTEIN-LEVEL CORROBORATION IN CPTAC-2021 (mRNA <-> Protein & MET/PTPN11 <-> YAP1 Protein!) ----
  console.log('\n=== CPTAC-2021 MASS-SPEC PROTEOMICS: mRNA-to-Protein & YAP1-Protein Axis Proof ===');
  const krasC21 = Object.keys(cptac2021.krasAllele);
  const protValidation = {};
  for (const g of ['MET', 'YAP1', 'ATR', 'ERBB2', 'ERBB3', 'CDK6', 'PRMT5', 'PTPN11', 'WEE1', 'NAMPT', 'PIK3C3']) {
    const pm = cptac2021.protByGene[g] || {};
    const rm = cptac2021.mrnaByGene[g] || {};
    const yapP = cptac2021.protByGene['YAP1'] || {};
    const shMR = krasC21.filter(s => pm[s] != null && rm[s] != null);
    const shYAP = krasC21.filter(s => pm[s] != null && yapP[s] != null);
    const mrCorr = pearson(shMR.map(s => rm[s]), shMR.map(s => pm[s]));
    const yapCorr = pearson(shYAP.map(s => pm[s]), shYAP.map(s => yapP[s]));
    protValidation[g] = { nProt: shMR.length, mrnaProtR: mrCorr.r, mrnaProtP: mrCorr.p, yapProtR: yapCorr.r, yapProtP: yapCorr.p };
    console.log(`  ${g.padEnd(8)}: n=${String(shMR.length).padStart(3)} | mRNA<->Protein r=${String(mrCorr.r).padStart(6)} (p=${mrCorr.p}) | Protein<->YAP1-Protein r=${String(yapCorr.r).padStart(6)} (p=${yapCorr.p})`);
  }

  // ---- TEST 3: MASSIVE REAL-WORLD GENOMICS & SURVIVAL IN MSK-2024 (n=2,336 PATIENTS!) ----
  console.log('\n=== MSK-2024 REAL-WORLD CLINICAL COHORT (n=' + msk2024.sampleIds.length + ' PDAC Samples) ===');
  const mskKrasSamps = Object.keys(msk2024.krasAllele);
  const mskAlleles = {};
  for (const s of mskKrasSamps) {
    const al = msk2024.krasAllele[s];
    mskAlleles[al] = (mskAlleles[al] || 0) + 1;
  }
  const mskMtapDel = mskKrasSamps.filter(s => msk2024.cnaByGene['MTAP']?.[s] === -2);
  const mskCdkn2aDel = mskKrasSamps.filter(s => msk2024.cnaByGene['CDKN2A']?.[s] === -2);
  const mskErbb2Amp = mskKrasSamps.filter(s => msk2024.cnaByGene['ERBB2']?.[s] === 2);
  const mskMetAmp = mskKrasSamps.filter(s => msk2024.cnaByGene['MET']?.[s] === 2);
  const mskCdk6Amp = mskKrasSamps.filter(s => msk2024.cnaByGene['CDK6']?.[s] === 2);
  const mskKrasAmp = mskKrasSamps.filter(s => msk2024.cnaByGene['KRAS']?.[s] === 2);
  const mskMycAmp = mskKrasSamps.filter(s => msk2024.cnaByGene['MYC']?.[s] === 2);

  console.log(`KRAS-mut samples: ${mskKrasSamps.length}/${msk2024.sampleIds.length} (${(100*mskKrasSamps.length/msk2024.sampleIds.length).toFixed(1)}%)`);
  console.log('Top KRAS alleles:', Object.entries(mskAlleles).sort((a,b)=>b[1]-a[1]).slice(0,8).map(([k,v])=>`${k}:${v} (${(100*v/mskKrasSamps.length).toFixed(1)}%)`).join(', '));
  console.log(`MTAP HomDel (-2) in KRAS-mut: ${mskMtapDel.length}/${mskKrasSamps.length} (${(100*mskMtapDel.length/mskKrasSamps.length).toFixed(1)}%) | CDKN2A HomDel: ${mskCdkn2aDel.length} (${(100*mskCdkn2aDel.length/mskKrasSamps.length).toFixed(1)}%)`);
  console.log(`Amplifications (+2) in KRAS-mut: KRAS=${mskKrasAmp.length} (${(100*mskKrasAmp.length/mskKrasSamps.length).toFixed(1)}%), MYC=${mskMycAmp.length} (${(100*mskMycAmp.length/mskKrasSamps.length).toFixed(1)}%), ERBB2=${mskErbb2Amp.length} (${(100*mskErbb2Amp.length/mskKrasSamps.length).toFixed(1)}%), CDK6=${mskCdk6Amp.length} (${(100*mskCdk6Amp.length/mskKrasSamps.length).toFixed(1)}%), MET=${mskMetAmp.length} (${(100*mskMetAmp.length/mskKrasSamps.length).toFixed(1)}%)`);

  // MSK-2024 Real-world survival tests (unique patients): MTAP-del, KRAS-amp, KRAS alleles (G12D vs G12R vs G12V), ERBB2-amp
  const mskPatMap = new Map();
  for (const s of mskKrasSamps) {
    const pid = msk2024.sampleToPatient[s];
    if (mskPatMap.has(pid) || !msk2024.survByPat[pid]) continue;
    mskPatMap.set(pid, {
      s, pid, ...msk2024.survByPat[pid],
      allele: msk2024.krasAllele[s],
      mtapDel: msk2024.cnaByGene['MTAP']?.[s] === -2,
      krasAmp: msk2024.cnaByGene['KRAS']?.[s] === 2,
      mycAmp: msk2024.cnaByGene['MYC']?.[s] === 2,
      erbb2Amp: msk2024.cnaByGene['ERBB2']?.[s] === 2,
      cdk6Amp: msk2024.cnaByGene['CDK6']?.[s] === 2,
    });
  }
  const mskPats = [...mskPatMap.values()];
  const mskSurv = {
    nUniqueKrasPatients: mskPats.length,
    mtapDel: logRank(mskPats.filter(x => x.mtapDel), mskPats.filter(x => !x.mtapDel)),
    krasAmp: logRank(mskPats.filter(x => x.krasAmp), mskPats.filter(x => !x.krasAmp)),
    mycAmp: logRank(mskPats.filter(x => x.mycAmp), mskPats.filter(x => !x.mycAmp)),
    erbb2Amp: logRank(mskPats.filter(x => x.erbb2Amp), mskPats.filter(x => !x.erbb2Amp)),
    g12dVsG12r: logRank(mskPats.filter(x => x.allele === 'G12D'), mskPats.filter(x => x.allele === 'G12R')),
  };
  console.log(`\nMSK-2024 Clinical Survival (n=${mskPats.length} unique KRAS-mut patients):`);
  for (const [k, st] of Object.entries(mskSurv)) {
    if (typeof st !== 'object') continue;
    console.log(`  ${k.padEnd(12)}: Group1(n=${st.nHigh})=${st.medHigh}m vs Group2(n=${st.nLow})=${st.medLow}m | O/E=${st.oe} | p=${st.p}`);
  }

  // ---- TEST 4: ALLELE REPLICATION IN CPTAC-2025 & CPTAC-2021 (Does G12R->WEE1 or G12D->CDK6/PRMT5 replicate?) ----
  console.log('\n=== KRAS ALLELE REPLICATION CHECK (CPTAC-2025 mRNA & CPTAC-2021 Protein) ===');
  function checkAlleles(label, cohort, map) {
    const samps = Object.keys(cohort.krasAllele);
    const g12d = samps.filter(s => cohort.krasAllele[s] === 'G12D');
    const g12v = samps.filter(s => cohort.krasAllele[s] === 'G12V');
    const g12r = samps.filter(s => cohort.krasAllele[s] === 'G12R');
    const vals = (g, arr) => arr.map(s => map[g]?.[s]).filter(v => v != null);
    const tests = {
      'WEE1 (G12R vs G12D)': welch(vals('WEE1', g12r), vals('WEE1', g12d)),
      'CDK6 (G12D vs G12R)': welch(vals('CDK6', g12d), vals('CDK6', g12r)),
      'PRMT5 (G12D vs G12R)': welch(vals('PRMT5', g12d), vals('PRMT5', g12r)),
      'PTPN11 (G12V vs G12D)': welch(vals('PTPN11', g12v), vals('PTPN11', g12d)),
      'MET (G12D vs G12V)': welch(vals('MET', g12d), vals('MET', g12v)),
    };
    console.log(`  [${label}] (G12D=${g12d.length}, G12V=${g12v.length}, G12R=${g12r.length})`);
    for (const [k, r] of Object.entries(tests)) {
      console.log(`    ${k.padEnd(23)}: diff=${r.diff != null ? (r.diff > 0 ? '+' : '') + r.diff : 'NA'}, t=${r.t}, p=${r.p}`);
    }
    return tests;
  }
  const alleleCptacMrna = checkAlleles('CPTAC-2025 mRNA', cptacGdc, cptacGdc.mrnaByGene);
  const alleleCptacProt = checkAlleles('CPTAC-2021 Protein', cptac2021, cptac2021.protByGene);

  // Save full external validation output
  const out = {
    generatedAt: new Date().toISOString(),
    cohortsSummary: {
      cptacGdc: { nSamples: cptacGdc.sampleIds.length, nKras: Object.keys(cptacGdc.krasAllele).length, nOs: Object.keys(cptacGdc.survByPat).length },
      cptac2021: { nSamples: cptac2021.sampleIds.length, nKras: Object.keys(cptac2021.krasAllele).length, nOs: Object.keys(cptac2021.survByPat).length },
      qcmg: { nSamples: qcmg.sampleIds.length, nKras: Object.keys(qcmg.krasAllele).length, nOs: Object.keys(qcmg.survByPat).length },
      msk2024: {
        nSamples: msk2024.sampleIds.length, nKras: mskKrasSamps.length, nUniqueKrasOs: mskPats.length,
        mtapDelPct: Number((100 * mskMtapDel.length / mskKrasSamps.length).toFixed(1)),
        krasAmpPct: Number((100 * mskKrasAmp.length / mskKrasSamps.length).toFixed(1)),
        mycAmpPct: Number((100 * mskMycAmp.length / mskKrasSamps.length).toFixed(1)),
        erbb2AmpPct: Number((100 * mskErbb2Amp.length / mskKrasSamps.length).toFixed(1)),
        cdk6AmpPct: Number((100 * mskCdk6Amp.length / mskKrasSamps.length).toFixed(1)),
        metAmpPct: Number((100 * mskMetAmp.length / mskKrasSamps.length).toFixed(1)),
        alleles: mskAlleles
      }
    },
    survival: { survCptacMrna, survCptacProt, survCptac21Mrna, survQcmgMrna, mskSurv },
    proteomicsValidation: protValidation,
    alleleReplication: { alleleCptacMrna, alleleCptacProt }
  };
  fs.writeFileSync(path.join(OUT_DIR, 'external_validation.json'), JSON.stringify(out, null, 2));
  console.log(`\nSaved external validation to ${path.join(OUT_DIR, 'external_validation.json')}`);
}

main().catch(e => { console.error('FATAL:', e); process.exit(1); });
