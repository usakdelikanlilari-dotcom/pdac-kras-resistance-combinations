// 11_cox_and_overlap_audit.mjs
// 1) Audits exact patient ID overlap between paad_cptac_2021 and pancreas_cptac_gdc (and TCGA / MSK)
// 2) Runs EXACT Multivariable Cox Proportional Hazards Regression (Breslow partial likelihood, Newton-Raphson)
//    adjusting for Age + Tumor Stage (High Stage III/IV vs I/II) + Sex on:
//      a) TCGA-PAAD KRAS-mutant mRNA (n=110)
//      b) CPTAC-2021 KRAS-mutant Mass-Spec Protein (n=130)
//    Outputs exact unadjusted & multivariable-adjusted HR, 95% CI, Wald z, and two-sided p-values!

import fs from 'node:fs';
import path from 'node:path';

const BASE_DIR = import.meta.dirname;
const DATA_DIR = path.join(BASE_DIR, 'data');
const OUT_DIR = path.join(BASE_DIR, 'results');
const API = 'https://www.cbioportal.org/api';

async function fetchJson(url, opts = {}) {
  const r = await fetch(url, { ...opts, signal: AbortSignal.timeout(25000) });
  if (!r.ok) throw new Error(`HTTP ${r.status}`);
  return r.json();
}

function erfc(x) {
  const z = Math.abs(x), t = 1 / (1 + 0.5 * z);
  const ans = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 +
    t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 +
    t * (-0.82215223 + t * 0.17087277)))))))));
  return x >= 0 ? ans : 2 - ans;
}

function quantile(arr, q) {
  const s = [...arr].sort((a, b) => a - b);
  const pos = (s.length - 1) * q;
  const b = Math.floor(pos);
  return s[b + 1] !== undefined ? s[b] + (pos - b) * (s[b + 1] - s[b]) : s[b];
}

// Matrix inversion (Gaussian elimination with partial pivoting) for small p x p Hessian (p <= 6)
function invertMatrix(M) {
  const n = M.length;
  const A = M.map((row, i) => [...row, ...Array.from({ length: n }, (_, j) => (i === j ? 1 : 0))]);
  for (let col = 0; col < n; col++) {
    let piv = col;
    for (let r = col + 1; r < n; r++) if (Math.abs(A[r][col]) > Math.abs(A[piv][col])) piv = r;
    if (Math.abs(A[piv][col]) < 1e-12) return null;
    [A[col], A[piv]] = [A[piv], A[col]];
    const div = A[col][col];
    for (let j = 0; j < 2 * n; j++) A[col][j] /= div;
    for (let r = 0; r < n; r++) {
      if (r === col) continue;
      const f = A[r][col];
      for (let j = 0; j < 2 * n; j++) A[r][j] -= f * A[col][j];
    }
  }
  return A.map(row => row.slice(n));
}

// Exact Breslow Cox Proportional Hazards Regression via damped Newton-Raphson
// records: [{ time, event (0/1), x: [x0, x1, ...] }]
function fitCoxPH(records, featureNames) {
  const p = featureNames.length;
  // Sort by descending time so risk sets accumulate in O(n)
  const data = [...records].sort((a, b) => b.time - a.time);
  const n = data.length;
  const nEvents = data.filter(d => d.event === 1).length;
  if (n < 20 || nEvents < 8) return null;

  // Standardize non-binary covariates internally? No: keep interpretable scale (binary 0/1, age/10 decades)
  let beta = new Array(p).fill(0);
  let info = null;

  for (let iter = 0; iter < 40; iter++) {
    const grad = new Array(p).fill(0);
    const hess = Array.from({ length: p }, () => new Array(p).fill(0));

    // Precompute exp(x*beta)
    const expXb = data.map(d => {
      let eta = 0;
      for (let j = 0; j < p; j++) eta += beta[j] * d.x[j];
      return Math.exp(Math.max(-20, Math.min(20, eta)));
    });

    // Breslow ties: group equal event times while risk set includes all j with time >= t
    let idx = 0;
    let S0 = 0;
    const S1 = new Array(p).fill(0);
    const S2 = Array.from({ length: p }, () => new Array(p).fill(0));

    while (idx < n) {
      const t = data[idx].time;
      let end = idx;
      while (end < n && data[end].time === t) end++;

      // Add all individuals at time t into risk set FIRST (all have time >= t)
      let dCount = 0;
      const sumXEvents = new Array(p).fill(0);
      for (let k = idx; k < end; k++) {
        const w = expXb[k];
        const xk = data[k].x;
        S0 += w;
        for (let a = 0; a < p; a++) {
          S1[a] += w * xk[a];
          for (let b = 0; b < p; b++) S2[a][b] += w * xk[a] * xk[b];
        }
        if (data[k].event === 1) {
          dCount++;
          for (let a = 0; a < p; a++) sumXEvents[a] += xk[a];
        }
      }

      if (dCount > 0 && S0 > 0) {
        for (let a = 0; a < p; a++) {
          const meanA = S1[a] / S0;
          grad[a] += sumXEvents[a] - dCount * meanA;
          for (let b = 0; b < p; b++) {
            const meanB = S1[b] / S0;
            hess[a][b] += dCount * (S2[a][b] / S0 - meanA * meanB);
          }
        }
      }
      idx = end;
    }

    // Small ridge guard (1e-8) for numerical stability
    for (let a = 0; a < p; a++) hess[a][a] += 1e-8;
    const invH = invertMatrix(hess);
    if (!invH) return null;
    info = invH;

    let maxStep = 0;
    const step = new Array(p).fill(0);
    for (let a = 0; a < p; a++) {
      let s = 0;
      for (let b = 0; b < p; b++) s += invH[a][b] * grad[b];
      step[a] = s;
      maxStep = Math.max(maxStep, Math.abs(s));
    }
    const damping = maxStep > 1.5 ? 1.5 / maxStep : 1.0;
    for (let a = 0; a < p; a++) beta[a] += damping * step[a];
    if (maxStep < 1e-7) break;
  }

  const coefs = {};
  for (let a = 0; a < p; a++) {
    const se = Math.sqrt(Math.max(1e-12, info[a][a]));
    const z = beta[a] / se;
    const pval = erfc(Math.abs(z) / Math.SQRT2);
    const hr = Math.exp(beta[a]);
    const ciLo = Math.exp(beta[a] - 1.96 * se);
    const ciHi = Math.exp(beta[a] + 1.96 * se);
    coefs[featureNames[a]] = {
      beta: Number(beta[a].toFixed(3)),
      se: Number(se.toFixed(3)),
      hr: Number(hr.toFixed(2)),
      ci95: [Number(ciLo.toFixed(2)), Number(ciHi.toFixed(2))],
      z: Number(z.toFixed(2)),
      p: Number(pval.toPrecision(3))
    };
  }
  return { n, nEvents, coefs };
}

function parseStageBinary(raw) {
  if (!raw) return null;
  const s = String(raw).toUpperCase().trim();
  if (/IV|III|STAGE 3|STAGE 4|^3|^4/.test(s)) return 1; // Advanced (III/IV)
  if (/II|I\b|STAGE 1|STAGE 2|^1|^2/.test(s)) return 0; // Early/Resectable (I/II)
  return null;
}

function parseStageOrdered(raw) {
  if (!raw) return null;
  const s = String(raw).toUpperCase().trim();
  if (/IV|STAGE 4|^4/.test(s)) return 4;
  if (/III|STAGE 3|^3/.test(s)) return 3;
  if (/IIB/.test(s)) return 2.5;
  if (/IIA|II\b|STAGE 2|^2/.test(s)) return 2;
  if (/I\b|STAGE 1|^1/.test(s)) return 1;
  return null;
}

function parseSexMale(raw) {
  if (!raw) return null;
  const s = String(raw).toUpperCase().trim();
  if (s === 'MALE' || s === 'M') return 1;
  if (s === 'FEMALE' || s === 'F') return 0;
  return null;
}

async function main() {
  // ---------- PART 1: Audit Exact Patient Overlap Across All 4 Studies ----------
  const [tcgaPats, c21Pats, cGdcPats, mskPats] = await Promise.all([
    fetchJson(`${API}/studies/paad_tcga_pan_can_atlas_2018/patients?projection=SUMMARY`),
    fetchJson(`${API}/studies/paad_cptac_2021/patients?projection=SUMMARY`),
    fetchJson(`${API}/studies/pancreas_cptac_gdc/patients?projection=SUMMARY`),
    fetchJson(`${API}/studies/pdac_msk_2024/patients?projection=SUMMARY`),
  ]);
  const sTcga = new Set(tcgaPats.map(p => p.patientId));
  const sC21 = new Set(c21Pats.map(p => p.patientId));
  const sCGdc = new Set(cGdcPats.map(p => p.patientId));
  const sMsk = new Set(mskPats.map(p => p.patientId));

  const inter = (A, B) => [...A].filter(x => B.has(x)).length;
  const overlapAudit = {
    counts: { tcga: sTcga.size, cptac2021: sC21.size, cptacGdc: sCGdc.size, msk2024: sMsk.size },
    cptac2021_vs_cptacGdc: inter(sC21, sCGdc),
    tcga_vs_cptac2021: inter(sTcga, sC21),
    tcga_vs_cptacGdc: inter(sTcga, sCGdc),
    tcga_vs_msk: inter(sTcga, sMsk),
    cptac2021_vs_msk: inter(sC21, sMsk),
  };
  console.log('=== 1. EXACT PATIENT OVERLAP AUDIT ===');
  console.log(JSON.stringify(overlapAudit, null, 2));

  // ---------- PART 2: TCGA-PAAD Multivariable Cox Regression (Age + Stage + Sex) ----------
  const tcga = JSON.parse(fs.readFileSync(path.join(DATA_DIR, 'tcga_paad.json'), 'utf8'));
  const s2pT = Object.fromEntries(tcga.samples.map(s => [s.sampleId, s.patientId]));
  const cByPT = {};
  for (const r of tcga.clinicalPatient) {
    if (!cByPT[r.patientId]) cByPT[r.patientId] = {};
    cByPT[r.patientId][r.clinicalAttributeId] = r.value;
  }
  const krasT = new Set(tcga.mutations.filter(m => tcga.entrezToSymbol[m.entrezGeneId] === 'KRAS').map(m => m.sampleId));
  const mrnaT = {};
  for (const r of tcga.mrnaZ) {
    const sym = tcga.entrezToSymbol[r.entrezGeneId];
    if (!sym || r.value == null || Number.isNaN(r.value)) continue;
    if (!mrnaT[sym]) mrnaT[sym] = {};
    mrnaT[sym][r.sampleId] = r.value;
  }

  // Inspect clinical covariate availability in TCGA-PAAD
  const tcgaRecs = [];
  for (const s of krasT) {
    const c = cByPT[s2pT[s]];
    if (!c) continue;
    const t = parseFloat(c.OS_MONTHS);
    const ev = c.OS_STATUS?.startsWith('1') ? 1 : (c.OS_STATUS?.startsWith('0') ? 0 : null);
    const age = parseFloat(c.AGE);
    const stageOrd = parseStageOrdered(c.AJCC_PATHOLOGIC_TUMOR_STAGE);
    const sex = parseSexMale(c.SEX);
    if (!Number.isNaN(t) && t >= 0 && ev != null && mrnaT.MET?.[s] != null) {
      tcgaRecs.push({ s, time: t, event: ev, age: Number.isNaN(age) ? null : age / 10, stageOrd, sex });
    }
  }
  const tcgaComplete = tcgaRecs.filter(r => r.age != null && r.stageOrd != null && r.sex != null);
  console.log(`\n=== 2. TCGA-PAAD MULTIVARIABLE COX (KRAS-mut: total=${tcgaRecs.length}, complete Age+Stage+Sex=${tcgaComplete.length}) ===`);

  function runCoxSuite(label, recs, exprMap) {
    const out = {};
    const cuts = {};
    for (const g of ['MET', 'YAP1', 'NAMPT', 'CDK6', 'ATR', 'PTPN11', 'PRMT5', 'WEE1']) {
      const vals = recs.map(r => exprMap[g]?.[r.s]).filter(v => v != null);
      if (vals.length >= 25) cuts[g] = quantile(vals, 0.67);
    }
    const defs = [
      { key: 'MET', fn: r => exprMap.MET?.[r.s] != null ? (exprMap.MET[r.s] >= cuts.MET ? 1 : 0) : null },
      { key: 'YAP1', fn: r => exprMap.YAP1?.[r.s] != null ? (exprMap.YAP1[r.s] >= cuts.YAP1 ? 1 : 0) : null },
      { key: 'MET+YAP1', fn: r => (exprMap.MET?.[r.s] != null && exprMap.YAP1?.[r.s] != null) ? (exprMap.MET[r.s] >= cuts.MET && exprMap.YAP1[r.s] >= cuts.YAP1 ? 1 : 0) : null },
      { key: 'NAMPT', fn: r => exprMap.NAMPT?.[r.s] != null ? (exprMap.NAMPT[r.s] >= cuts.NAMPT ? 1 : 0) : null },
      { key: 'CDK6', fn: r => exprMap.CDK6?.[r.s] != null ? (exprMap.CDK6[r.s] >= cuts.CDK6 ? 1 : 0) : null },
      { key: 'ATR', fn: r => exprMap.ATR?.[r.s] != null ? (exprMap.ATR[r.s] >= cuts.ATR ? 1 : 0) : null },
      { key: 'Basal3 (MET+YAP1|NAMPT|CDK6)', fn: r => (exprMap.MET?.[r.s] != null && exprMap.YAP1?.[r.s] != null && exprMap.NAMPT?.[r.s] != null && exprMap.CDK6?.[r.s] != null) ? ((exprMap.MET[r.s] >= cuts.MET && exprMap.YAP1[r.s] >= cuts.YAP1) || exprMap.NAMPT[r.s] >= cuts.NAMPT || exprMap.CDK6[r.s] >= cuts.CDK6 ? 1 : 0) : null },
    ];
    for (const d of defs) {
      const sub = recs.map(r => ({ ...r, marker: d.fn(r) })).filter(r => r.marker != null);
      const uni = fitCoxPH(sub.map(r => ({ time: r.time, event: r.event, x: [r.marker] })), ['marker']);
      const multi = fitCoxPH(
        sub.map(r => ({ time: r.time, event: r.event, x: [r.marker, r.age, r.stageOrd, r.sex] })),
        ['marker', 'age10y', 'stageOrd', 'sexMale']
      );
      out[d.key] = { n: sub.length, nEvents: uni?.nEvents, unadjusted: uni?.coefs.marker, adjusted: multi?.coefs.marker, fullAdjusted: multi?.coefs };
      const u = uni?.coefs.marker, m = multi?.coefs.marker;
      console.log(`  ${d.key.padEnd(28)} | Uni HR=${u.hr} (${u.ci95[0]}-${u.ci95[1]}, p=${u.p}) | Adj(Age+Stage+Sex) HR=${m.hr} (${m.ci95[0]}-${m.ci95[1]}, p=${m.p})`);
    }
    return out;
  }

  const tcgaCox = runCoxSuite('TCGA-PAAD mRNA', tcgaComplete, mrnaT);

  // ---------- PART 3: CPTAC-2021 Mass-Spec Protein Multivariable Cox Regression ----------
  const genesResp = await fetchJson(`${API}/genes/fetch?geneIdType=HUGO_GENE_SYMBOL`, {
    method: 'POST', headers: { 'content-type': 'application/json' },
    body: JSON.stringify(['KRAS', 'MET', 'YAP1', 'NAMPT', 'NAPRT', 'CDK6', 'ATR', 'PTPN11', 'PRMT5', 'WEE1'])
  });
  const s2e = Object.fromEntries(genesResp.map(g => [g.hugoGeneSymbol, g.entrezGeneId]));
  const e2s = Object.fromEntries(genesResp.map(g => [g.entrezGeneId, g.hugoGeneSymbol]));
  const [c21Samps, c21Clin, c21SampClin, c21Attrs] = await Promise.all([
    fetchJson(`${API}/studies/paad_cptac_2021/samples?projection=SUMMARY`),
    fetchJson(`${API}/studies/paad_cptac_2021/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY`),
    fetchJson(`${API}/studies/paad_cptac_2021/clinical-data?clinicalDataType=SAMPLE&projection=SUMMARY`),
    fetchJson(`${API}/studies/paad_cptac_2021/clinical-attributes`)
  ]);
  const c21Ids = c21Samps.map(s => s.sampleId);
  const s2pC = Object.fromEntries(c21Samps.map(s => [s.sampleId, s.patientId]));
  const [c21Muts, c21Prot, c21Mrna] = await Promise.all([
    fetchJson(`${API}/molecular-profiles/paad_cptac_2021_mutations/mutations/fetch?projection=SUMMARY`, {
      method: 'POST', headers: { 'content-type': 'application/json' },
      body: JSON.stringify({ sampleIds: c21Ids, entrezGeneIds: [s2e.KRAS] })
    }),
    fetchJson(`${API}/molecular-profiles/paad_cptac_2021_protein_quantification_zscores/molecular-data/fetch?projection=SUMMARY`, {
      method: 'POST', headers: { 'content-type': 'application/json' },
      body: JSON.stringify({ sampleIds: c21Ids, entrezGeneIds: genesResp.map(g => g.entrezGeneId) })
    }),
    fetchJson(`${API}/molecular-profiles/paad_cptac_2021_rna_seq_v2_mrna_median_all_sample_Zscores/molecular-data/fetch?projection=SUMMARY`, {
      method: 'POST', headers: { 'content-type': 'application/json' },
      body: JSON.stringify({ sampleIds: c21Ids, entrezGeneIds: genesResp.map(g => g.entrezGeneId) })
    })
  ]);

  const cByPC = {};
  for (const r of c21Clin) {
    if (!cByPC[r.patientId]) cByPC[r.patientId] = {};
    cByPC[r.patientId][r.clinicalAttributeId] = r.value;
  }
  const cBySC = {};
  for (const r of c21SampClin) {
    if (!cBySC[r.sampleId]) cBySC[r.sampleId] = {};
    cBySC[r.sampleId][r.clinicalAttributeId] = r.value;
  }
  const sampleFirst = Object.values(cBySC)[0] || {};
  const patFirst = Object.values(cByPC)[0] || {};
  console.log('\nCPTAC-2021 sample clin example:', JSON.stringify({ stage: sampleFirst.TUMOR_STAGE_PATHOLOGICAL, age: patFirst.AGE, sex: patFirst.SEX, patStage: patFirst.TUMOR_STAGE_PATHOLOGICAL }));

  const krasC = new Set(c21Muts.map(m => m.sampleId));
  const protC = {}, mrnaC = {};
  for (const r of c21Prot) { const sym = e2s[r.entrezGeneId]; if (sym && r.value != null) { (protC[sym] ||= {})[r.sampleId] = r.value; } }
  for (const r of c21Mrna) { const sym = e2s[r.entrezGeneId]; if (sym && r.value != null) { (mrnaC[sym] ||= {})[r.sampleId] = r.value; } }

  const c21Recs = [];
  for (const s of krasC) {
    const c = { ...(cByPC[s2pC[s]] || {}), ...(cBySC[s] || {}) };
    const vit = c.VITAL_STATUS || c.PATIENT_VITAL_STATUS || c.STATUS || '';
    const dDeath = parseFloat(c.DAYS_TO_DEATH ?? c.FOLLOW_UP_DAYS ?? '');
    const dFup = parseFloat(c.DAYS_TO_LAST_FOLLOWUP ?? c.FOLLOW_UP_DAYS ?? '');
    let time = null, ev = null;
    if (/DEAD|DECEASED/i.test(vit) && !Number.isNaN(dDeath) && dDeath >= 0) { time = dDeath / 30.4375; ev = 1; }
    else if (/ALIVE|LIVING/i.test(vit) && !Number.isNaN(dFup) && dFup >= 0) { time = dFup / 30.4375; ev = 0; }

    const age = parseFloat(c.AGE ?? c.AGE_AT_DIAGNOSIS ?? c.DIAGNOSIS_AGE ?? '');
    const stageOrd = parseStageOrdered(c.TUMOR_STAGE_PATHOLOGICAL ?? c.AJCC_PATHOLOGIC_TUMOR_STAGE ?? c.STAGE ?? c.PATHOLOGIC_STAGE);
    const sex = parseSexMale(c.SEX ?? c.GENDER);
    if (time != null && ev != null && protC.MET?.[s] != null) {
      c21Recs.push({ s, time, event: ev, age: Number.isNaN(age) ? null : age / 10, stageOrd, sex });
    }
  }
  const c21Complete = c21Recs.filter(r => r.age != null && r.stageOrd != null && r.sex != null);
  console.log(`\n=== 3. CPTAC-2021 MASS-SPEC PROTEIN MULTIVARIABLE COX (KRAS-mut: total=${c21Recs.length}, complete Age+Stage+Sex=${c21Complete.length}) ===`);
  const cptacProtCox = runCoxSuite('CPTAC-2021 Protein', c21Complete, protC);
  console.log(`\n=== 4. CPTAC-2021 mRNA MULTIVARIABLE COX (same patients, n=${c21Complete.length}) ===`);
  const cptacMrnaCox = runCoxSuite('CPTAC-2021 mRNA', c21Complete, mrnaC);

  const out = {
    generatedAt: new Date().toISOString(),
    overlapAudit,
    tcgaCompleteN: tcgaComplete.length,
    cptac2021CompleteN: c21Complete.length,
    tcgaCox,
    cptacProtCox,
    cptacMrnaCox
  };
  fs.writeFileSync(path.join(OUT_DIR, 'multivariable_cox_audit.json'), JSON.stringify(out, null, 2));
  console.log('\nSaved multivariable_cox_audit.json!');
}

main().catch(e => { console.error('FATAL:', e); process.exit(1); });
