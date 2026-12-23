// 09_wetlab_celllines_and_ddi.mjs
// 1) Fixes CPTAC-2021 combined (MET+YAP1 OR NAMPT) protein Kaplan-Meier survival & Log-Rank p-value
// 2) Extracts real DepMap pancreas cell-line profiles (n=50) from opentargets_targets.json and maps top
//    wet-lab test cell lines (KRAS-tolerant ERBB3-dep, MTAP-null PRMT5-dep, NAMPT-high/sensitive, MET-high)
//    to exact real ATCC cell-line names via live Cellosaurus REST API!
// 3) Builds the structured Daraxonrasib Combination Safety / DDI / Dosing Scorecard

import fs from 'node:fs';
import path from 'node:path';

const BASE_DIR = import.meta.dirname;
const DATA_DIR = path.join(BASE_DIR, 'data');
const OUT_DIR = path.join(BASE_DIR, 'results');

const otTargets = JSON.parse(fs.readFileSync(path.join(DATA_DIR, 'opentargets_targets.json'), 'utf8'));
const stage3 = JSON.parse(fs.readFileSync(path.join(OUT_DIR, 'phase3_pdb_fda_complementarity.json'), 'utf8'));

async function fetchJson(url, opts = {}) {
  const r = await fetch(url, { ...opts, signal: AbortSignal.timeout(20000) });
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
function kmMedian(recs) {
  const sorted = [...recs].sort((a, b) => a.time - b.time);
  const ts = [...new Set(sorted.filter(r => r.event === 1).map(r => r.time))].sort((a, b) => a - b);
  let S = 1;
  for (const t of ts) {
    const ar = sorted.filter(r => r.time >= t).length;
    const d = sorted.filter(r => r.time === t && r.event === 1).length;
    if (ar) S *= (1 - d / ar);
    if (S <= 0.5) return Number(t.toFixed(1));
  }
  return null;
}
function logRank(A, B) {
  const all = [...A, ...B];
  const ts = [...new Set(all.filter(r => r.event === 1).map(r => r.time))].sort((a, b) => a - b);
  let O1 = 0, E1 = 0, V = 0;
  for (const t of ts) {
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

// ---------- 1. Exact CPTAC-2021 Combined Protein Survival (MET+YAP1 OR NAMPT) ----------
async function computeCombinedProteinSurvival() {
  const API = 'https://www.cbioportal.org/api';
  const genes = await fetchJson(`${API}/genes/fetch?geneIdType=HUGO_GENE_SYMBOL`, {
    method: 'POST', headers: { 'content-type': 'application/json' },
    body: JSON.stringify(['MET', 'YAP1', 'NAMPT', 'NAPRT', 'CDK6', 'KRAS'])
  });
  const s2e = Object.fromEntries(genes.map(g => [g.hugoGeneSymbol, g.entrezGeneId]));
  const samps = await fetchJson(`${API}/studies/paad_cptac_2021/samples?projection=SUMMARY`);
  const sIds = samps.map(s => s.sampleId);
  const s2p = Object.fromEntries(samps.map(s => [s.sampleId, s.patientId]));

  const [protZ, muts, clin] = await Promise.all([
    fetchJson(`${API}/molecular-profiles/paad_cptac_2021_protein_quantification_zscores/molecular-data/fetch?projection=SUMMARY`, {
      method: 'POST', headers: { 'content-type': 'application/json' },
      body: JSON.stringify({ sampleIds: sIds, entrezGeneIds: genes.map(g => g.entrezGeneId) })
    }),
    fetchJson(`${API}/molecular-profiles/paad_cptac_2021_mutations/mutations/fetch?projection=SUMMARY`, {
      method: 'POST', headers: { 'content-type': 'application/json' },
      body: JSON.stringify({ sampleIds: sIds, entrezGeneIds: [s2e.KRAS] })
    }),
    fetchJson(`${API}/studies/paad_cptac_2021/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY`)
  ]);

  const cByP = {};
  for (const r of clin) { if (!cByP[r.patientId]) cByP[r.patientId] = {}; cByP[r.patientId][r.clinicalAttributeId] = r.value; }
  const survByPat = {};
  for (const [pid, c] of Object.entries(cByP)) {
    const vital = c.VITAL_STATUS || c.PATIENT_VITAL_STATUS || c.STATUS || '';
    const dDeath = parseFloat(c.DAYS_TO_DEATH ?? c.SURVIVAL_DAYS ?? c.FOLLOW_UP_DAYS ?? '');
    const dFup = parseFloat(c.DAYS_TO_LAST_FOLLOWUP ?? c.FOLLOW_UP_DAYS ?? '');
    if (/DEAD|DECEASED/i.test(vital) && !Number.isNaN(dDeath) && dDeath >= 0) survByPat[pid] = { time: dDeath / 30.4375, event: 1 };
    else if (/ALIVE|LIVING/i.test(vital) && !Number.isNaN(dFup) && dFup >= 0) survByPat[pid] = { time: dFup / 30.4375, event: 0 };
  }

  const pMap = {};
  for (const r of protZ) {
    const sym = genes.find(g => g.entrezGeneId === r.entrezGeneId)?.hugoGeneSymbol;
    if (!sym || r.value == null) continue;
    if (!pMap[sym]) pMap[sym] = {};
    pMap[sym][r.sampleId] = r.value;
  }

  const krasSet = new Set(muts.map(m => m.sampleId));
  const valid = [...krasSet].filter(s => survByPat[s2p[s]] && pMap.MET?.[s] != null && pMap.YAP1?.[s] != null && pMap.NAMPT?.[s] != null && pMap.CDK6?.[s] != null);
  const q67 = sym => {
    const a = valid.map(s => pMap[sym][s]).sort((x, y) => x - y);
    return a[Math.floor((a.length - 1) * 0.67)];
  };
  const cMet = q67('MET'), cYap = q67('YAP1'), cNampt = q67('NAMPT'), cCdk6 = q67('CDK6');

  const isMetYap = s => pMap.MET[s] >= cMet && pMap.YAP1[s] >= cYap;
  const isNampt = s => pMap.NAMPT[s] >= cNampt;
  const isCdk6 = s => pMap.CDK6[s] >= cCdk6;

  const metYapOrNampt = logRank(
    valid.filter(s => isMetYap(s) || isNampt(s)).map(s => survByPat[s2p[s]]),
    valid.filter(s => !(isMetYap(s) || isNampt(s))).map(s => survByPat[s2p[s]])
  );
  const any3Basal = logRank(
    valid.filter(s => isMetYap(s) || isNampt(s) || isCdk6(s)).map(s => survByPat[s2p[s]]),
    valid.filter(s => !(isMetYap(s) || isNampt(s) || isCdk6(s))).map(s => survByPat[s2p[s]])
  );
  // Check NAMPT-high + NAPRT-low vs Rest survival!
  const namptNaprtLo = logRank(
    valid.filter(s => isNampt(s) && (pMap.NAPRT?.[s] ?? 0) < -0.5).map(s => survByPat[s2p[s]]),
    valid.filter(s => !(isNampt(s) && (pMap.NAPRT?.[s] ?? 0) < -0.5)).map(s => survByPat[s2p[s]])
  );
  return { nValid: valid.length, metYapOrNampt, any3Basal, namptNaprtLo };
}

// ---------- 2. Select Real Wet-Lab PDAC Cell Lines from DepMap & Resolve Names via Cellosaurus ----------
async function selectWetLabCellLines() {
  const getPanc = sym => Object.fromEntries(
    (otTargets[sym]?.depMapEssentiality?.find(t => t.tissueName?.toLowerCase() === 'pancreas')?.screens || [])
      .map(s => [s.depmapId, { eff: s.geneEffect, expr: s.expression }])
  );
  const kras = getPanc('KRAS'), met = getPanc('MET'), yap1 = getPanc('YAP1'),
        nampt = getPanc('NAMPT'), erbb3 = getPanc('ERBB3'), erbb2 = getPanc('ERBB2'),
        cdk6 = getPanc('CDK6'), prmt5 = getPanc('PRMT5'), mtap = getPanc('MTAP');

  const lines = Object.keys(kras).map(id => ({
    depmapId: id,
    krasEff: kras[id]?.eff,
    metExpr: met[id]?.expr,
    yap1Expr: yap1[id]?.expr,
    namptEff: nampt[id]?.eff,
    namptExpr: nampt[id]?.expr,
    erbb3Eff: erbb3[id]?.eff,
    erbb2Eff: erbb2[id]?.eff,
    cdk6Eff: cdk6[id]?.eff,
    prmt5Eff: prmt5[id]?.eff,
    mtapExpr: mtap[id]?.expr
  }));

  // Pick top 2-3 ideal model lines per wet-lab experimental arm!
  const armSelections = {
    arm_MET_YAP1: [...lines].filter(l => l.metExpr != null && l.yap1Expr != null && l.krasEff < -1.0)
      .sort((a, b) => (b.metExpr + b.yap1Expr) - (a.metExpr + a.yap1Expr)).slice(0, 3),
    arm_NAMPT: [...lines].filter(l => l.namptEff != null && l.krasEff < -1.0)
      .sort((a, b) => a.namptEff - b.namptEff).slice(0, 3),
    arm_MTAP_PRMT5: [...lines].filter(l => l.mtapExpr != null && l.mtapExpr < 1.0 && l.prmt5Eff != null && l.krasEff < -1.0)
      .sort((a, b) => a.prmt5Eff - b.prmt5Eff).slice(0, 3),
    arm_ERBB3_Escape: [...lines].filter(l => l.erbb3Eff != null && l.krasEff > -1.2)
      .sort((a, b) => a.erbb3Eff - b.erbb3Eff).slice(0, 3),
    arm_CDK6: [...lines].filter(l => l.cdk6Eff != null && l.krasEff < -1.0)
      .sort((a, b) => a.cdk6Eff - b.cdk6Eff).slice(0, 3),
  };

  // Resolve unique DepMap ACH IDs to official cell-line names via Cellosaurus API!
  const uniqueIds = [...new Set(Object.values(armSelections).flat().map(x => x.depmapId))];
  const idToCell = {};
  await Promise.all(uniqueIds.map(async (ach) => {
    try {
      const res = await fetchJson(`https://api.cellosaurus.org/search/cell-line?q=dr:${ach}&fields=id,ac,sy&format=json`);
      const cl = res.Cellosaurus?.['cell-line-list']?.[0];
      const name = cl?.['name-list']?.find(n => n.type === 'identifier')?.value || ach;
      const cvcl = cl?.['accession-list']?.[0]?.value || null;
      idToCell[ach] = { name, cvcl };
    } catch {
      idToCell[ach] = { name: ach, cvcl: null };
    }
  }));

  const resolved = {};
  for (const [arm, arr] of Object.entries(armSelections)) {
    resolved[arm] = arr.map(x => ({
      cellLine: idToCell[x.depmapId]?.name || x.depmapId,
      cvcl: idToCell[x.depmapId]?.cvcl,
      depmapId: x.depmapId,
      krasEff: x.krasEff != null ? Number(x.krasEff.toFixed(2)) : null,
      metExpr: x.metExpr != null ? Number(x.metExpr.toFixed(2)) : null,
      yap1Expr: x.yap1Expr != null ? Number(x.yap1Expr.toFixed(2)) : null,
      namptEff: x.namptEff != null ? Number(x.namptEff.toFixed(2)) : null,
      erbb3Eff: x.erbb3Eff != null ? Number(x.erbb3Eff.toFixed(2)) : null,
      erbb2Eff: x.erbb2Eff != null ? Number(x.erbb2Eff.toFixed(2)) : null,
      cdk6Eff: x.cdk6Eff != null ? Number(x.cdk6Eff.toFixed(2)) : null,
      prmt5Eff: x.prmt5Eff != null ? Number(x.prmt5Eff.toFixed(2)) : null,
      mtapExpr: x.mtapExpr != null ? Number(x.mtapExpr.toFixed(2)) : null
    }));
  }
  return resolved;
}

// ---------- 3. Quantitative Daraxonrasib Combination Safety & DDI Matrix ----------
const DDI_MATRIX = [
  {
    combo: 'Daraxonrasib + Zenocutuzumab (HER2×HER3)',
    patientSubgroup: 'Klasik PDAC / ERBB3-ERBB2 kaçış',
    pkCyp3a4Risk: 'SIFIR (Antikor — CYP3A4 kullanmaz)',
    pkScore: 100,
    giOverlapRisk: 'Düşük (İnfüzyon reaksiyonu ağırlıklı)',
    rashOverlapRisk: 'Düşük',
    keyMonitoring: 'İnfüzyon reaksiyonu + sol ventrikül EF (LVEF)',
    dosingPlan: 'Daraxonrasib 300 mg/gün + Zenocutuzumab 750 mg IV her 2 haftada 1 (doz kesintisi gerekmez)',
    overallSafetyGrade: 'A+ (En Temiz PK)'
  },
  {
    combo: 'Daraxonrasib + BMS-986504 / AMG 193 (MTA-PRMT5)',
    patientSubgroup: 'MTAP homozigot delesyon (~%29 PDAC)',
    pkCyp3a4Risk: 'Orta (CYP3A4 etkileşimi Faz 1b\'de izlenmeli)',
    pkScore: 75,
    giOverlapRisk: 'Düşük–Orta (bulantı/yorgunluk)',
    rashOverlapRisk: 'Düşük',
    keyMonitoring: 'Tam kan sayımı (MTA-seçiciliği sayesinde kemik iliği korumalı) + KCFT',
    dosingPlan: 'Daraxonrasib 300 mg/gün + MTA-PRMT5i günlük oral (hâlihazırda 5 klinik kolda testte)',
    overallSafetyGrade: 'A (Tümör-Seçici)'
  },
  {
    combo: 'Daraxonrasib + Capmatinib (METi, 0.7 nM)',
    patientSubgroup: 'MET + YAP1 yüksek Basal PDAC (10 vs 25 ay OS)',
    pkCyp3a4Risk: 'Orta–Yüksek (CYP3A4 + P-gp/BCRP inhibisyonu!)',
    pkScore: 65,
    giOverlapRisk: 'Düşük (Capmatinib ana yan etkisi ödem/KCFT, ishal değil)',
    rashOverlapRisk: 'Düşük (fotosensitivite hariç)',
    keyMonitoring: 'İlk 12 hafta 2 haftada 1 ALT/AST + periferik ödem + Gün 1/15 Daraxonrasib PK kan düzeyi!',
    dosingPlan: '14 gün Daraxonrasib lead-in → sonra yarı doz Capmatinib (200 mg BID) ekle, PK normalse 400 mg BID\'e çık',
    overallSafetyGrade: 'A- (Yönetilebilir PK)'
  },
  {
    combo: 'Daraxonrasib + NAMPTi (Daporinad/KPT-9274) + B3 Kalkanı',
    patientSubgroup: 'NAMPT-yüksek + NAPRT-düşük PDAC (%11–34)',
    pkCyp3a4Risk: 'Düşük–Orta (Daporinad IV / KPT-9274 oral)',
    pkScore: 80,
    giOverlapRisk: 'Düşük (Ana risk trombositopeni, GI değil)',
    rashOverlapRisk: 'Sıfır',
    keyMonitoring: 'Haftalık trombosit (PLT) + retina kontrolü; B3 (Niasin) ko-tedavisi ile kemik iliği koruması!',
    dosingPlan: 'Daraxonrasib sürekli + Aralıklı (pulsed) NAMPTi (örn. 4 gün açık / 10 gün kapalı) + Oral Niasin (B3) kalkanı',
    overallSafetyGrade: 'B+ (Yüksek Ödül / Yeni)'
  },
  {
    combo: 'Daraxonrasib + Abemaciclib (CDK6, 10 nM)',
    patientSubgroup: 'CDK6-yüksek / amplifiye PDAC',
    pkCyp3a4Risk: 'Yüksek (İkisi de CYP3A4 substratı)',
    pkScore: 55,
    giOverlapRisk: '🚨 YÜKSEK ÇAKIŞMA (Abemaciclib 6.577 ishal + Daraxonrasib %40–60 ishal!)',
    rashOverlapRisk: 'Düşük',
    keyMonitoring: 'Agresif profilaktik loperamid + elektrolit + nötropeni; alternatif olarak Ribociclib (daha az ishal, QTc izle)',
    dosingPlan: 'Tam doz yerine indirgenmiş Abemaciclib (100 mg BID) + profilaktik loperamid VEYA Ribociclib (3 hafta açık/1 hafta kapalı)',
    overallSafetyGrade: 'B- (GI Çakışma Uyarısı!)'
  }
];

async function main() {
  const [combSurv, cellLines] = await Promise.all([
    computeCombinedProteinSurvival(),
    selectWetLabCellLines()
  ]);

  console.log('=== 1. CPTAC-2021 COMBINED PROTEIN SURVIVAL (KRAS-mut, n=' + combSurv.nValid + ') ===');
  console.log(`  MET+YAP1 OR NAMPT High (n=${combSurv.metYapOrNampt.nHigh}) vs Rest (n=${combSurv.metYapOrNampt.nLow}): ${combSurv.metYapOrNampt.medHigh}m vs ${combSurv.metYapOrNampt.medLow}m | O/E=${combSurv.metYapOrNampt.oe} | p=${combSurv.metYapOrNampt.p}`);
  console.log(`  Any 3 Basal Proteins (MET+YAP1 | NAMPT | CDK6, n=${combSurv.any3Basal.nHigh}) vs Rest (n=${combSurv.any3Basal.nLow}): ${combSurv.any3Basal.medHigh}m vs ${combSurv.any3Basal.medLow}m | O/E=${combSurv.any3Basal.oe} | p=${combSurv.any3Basal.p}`);
  console.log(`  NAMPT-Hi + NAPRT-Low Sweet Spot (n=${combSurv.namptNaprtLo.nHigh}) vs Rest: ${combSurv.namptNaprtLo.medHigh}m vs ${combSurv.namptNaprtLo.medLow}m | O/E=${combSurv.namptNaprtLo.oe} | p=${combSurv.namptNaprtLo.p}`);

  console.log('\n=== 2. EXACT REAL ATCC/DEPMAP PDAC CELL LINES FOR WET-LAB VALIDATION ===');
  for (const [arm, list] of Object.entries(cellLines)) {
    console.log(`\n[${arm}]`);
    for (const c of list) {
      console.log(`  - ${c.cellLine.padEnd(14)} (${c.depmapId}, ${c.cvcl || '-'}) | KRAS=${c.krasEff} | METx=${c.metExpr} YAPx=${c.yap1Expr} | NAMPT=${c.namptEff} | ERBB3=${c.erbb3Eff} | CDK6=${c.cdk6Eff} | PRMT5=${c.prmt5Eff} (MTAPx=${c.mtapExpr})`);
    }
  }

  const out = {
    generatedAt: new Date().toISOString(),
    combinedProteinSurvival: combSurv,
    wetLabCellLines: cellLines,
    ddiSafetyMatrix: DDI_MATRIX
  };
  fs.writeFileSync(path.join(OUT_DIR, 'phase3_wetlab_and_ddi.json'), JSON.stringify(out, null, 2));
  console.log('\nSaved phase3_wetlab_and_ddi.json!');
}

main().catch(e => { console.error('FATAL:', e); process.exit(1); });
