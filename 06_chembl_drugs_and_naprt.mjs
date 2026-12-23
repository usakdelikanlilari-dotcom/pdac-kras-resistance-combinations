// 06_chembl_drugs_and_naprt.mjs
// 1) Tests the NAMPT / NAPRT ("Vitamin B3 / Niacin rescue") synthetic-lethal biomarker hypothesis
//    in real CPTAC-2021 human PDAC tumor proteomics (n=135) & TCGA-PAAD (n=110)
// 2) Queries live ChEMBL REST API for real clinical & FDA-approved molecules targeting our
//    cross-cohort validated winners (MET, CDK6, NAMPT, PRMT5, ERBB2/ERBB3) including real nM IC50/Ki potencies & oral drug-likeness

import fs from 'node:fs';
import path from 'node:path';

const BASE_DIR = import.meta.dirname;
const OUT_DIR = path.join(BASE_DIR, 'results');

async function fetchJson(url, opts = {}, retries = 2) {
  for (let i = 0; i <= retries; i++) {
    try {
      const r = await fetch(url, { ...opts, signal: AbortSignal.timeout(25000) });
      if (!r.ok) throw new Error(`HTTP ${r.status}: ${(await r.text()).slice(0, 180)}`);
      return await r.json();
    } catch (e) {
      if (i === retries) throw e;
      await new Promise(res => setTimeout(res, 900 * (i + 1)));
    }
  }
}

function mean(a) { return a.length ? a.reduce((s, x) => s + x, 0) / a.length : null; }
function pearson(xs, ys) {
  const n = xs.length;
  if (n < 8) return { r: null, n };
  const mx = mean(xs), my = mean(ys);
  let num = 0, dx2 = 0, dy2 = 0;
  for (let i = 0; i < n; i++) {
    const dx = xs[i] - mx, dy = ys[i] - my;
    num += dx * dy; dx2 += dx * dx; dy2 += dy * dy;
  }
  return { r: dx2 && dy2 ? Number((num / Math.sqrt(dx2 * dy2)).toFixed(3)) : 0, n };
}

// ---------- PART 1: Test NAMPT + NAPRT Vitamin-B3 Rescue Biomarker in CPTAC-2021 Proteomics + TCGA-PAAD ----------
async function testNaprtRescue() {
  const API = 'https://www.cbioportal.org/api';
  const genes = await fetchJson(`${API}/genes/fetch?geneIdType=HUGO_GENE_SYMBOL`, {
    method: 'POST', headers: { 'content-type': 'application/json' },
    body: JSON.stringify(['NAMPT', 'NAPRT', 'NMRK1', 'CD38', 'KRAS'])
  });
  const symToEntrez = Object.fromEntries(genes.map(g => [g.hugoGeneSymbol, g.entrezGeneId]));
  const entrezIds = genes.map(g => g.entrezGeneId);

  const [c21Samps, c21Muts, tcgaSamps] = await Promise.all([
    fetchJson(`${API}/studies/paad_cptac_2021/samples?projection=SUMMARY`),
    fetchJson(`${API}/studies/paad_cptac_2021/molecular-profiles/paad_cptac_2021_mutations/mutations/fetch?projection=SUMMARY`, {
      method: 'POST', headers: { 'content-type': 'application/json' },
      body: JSON.stringify({ sampleListId: 'paad_cptac_2021_sequenced', entrezGeneIds: [symToEntrez.KRAS] })
    }).catch(() => []),
    fetchJson(`${API}/studies/paad_tcga_pan_can_atlas_2018/samples?projection=SUMMARY`)
  ]);

  const c21Ids = c21Samps.map(s => s.sampleId);
  const tcgaIds = tcgaSamps.map(s => s.sampleId);

  const [c21ProtRaw, c21ProtZ, c21MrnaZ, tcgaMrnaZ] = await Promise.all([
    fetchJson(`${API}/molecular-profiles/paad_cptac_2021_protein_quantification/molecular-data/fetch?projection=SUMMARY`, {
      method: 'POST', headers: { 'content-type': 'application/json' },
      body: JSON.stringify({ sampleIds: c21Ids, entrezGeneIds: entrezIds })
    }),
    fetchJson(`${API}/molecular-profiles/paad_cptac_2021_protein_quantification_zscores/molecular-data/fetch?projection=SUMMARY`, {
      method: 'POST', headers: { 'content-type': 'application/json' },
      body: JSON.stringify({ sampleIds: c21Ids, entrezGeneIds: entrezIds })
    }),
    fetchJson(`${API}/molecular-profiles/paad_cptac_2021_rna_seq_v2_mrna_median_all_sample_Zscores/molecular-data/fetch?projection=SUMMARY`, {
      method: 'POST', headers: { 'content-type': 'application/json' },
      body: JSON.stringify({ sampleIds: c21Ids, entrezGeneIds: entrezIds })
    }),
    fetchJson(`${API}/molecular-profiles/paad_tcga_pan_can_atlas_2018_rna_seq_v2_mrna_median_all_sample_Zscores/molecular-data/fetch?projection=SUMMARY`, {
      method: 'POST', headers: { 'content-type': 'application/json' },
      body: JSON.stringify({ sampleIds: tcgaIds, entrezGeneIds: entrezIds })
    })
  ]);

  const toMap = (rows, eid) => Object.fromEntries(rows.filter(r => r.entrezGeneId === eid && r.value != null).map(r => [r.sampleId, r.value]));
  const namptP = toMap(c21ProtZ, symToEntrez.NAMPT);
  const naprtP = toMap(c21ProtZ, symToEntrez.NAPRT);
  const namptR = toMap(c21MrnaZ, symToEntrez.NAMPT);
  const naprtR = toMap(c21MrnaZ, symToEntrez.NAPRT);
  const tcgaNampt = toMap(tcgaMrnaZ, symToEntrez.NAMPT);
  const tcgaNaprt = toMap(tcgaMrnaZ, symToEntrez.NAPRT);

  const shP = c21Ids.filter(s => namptP[s] != null && naprtP[s] != null);
  const shR = c21Ids.filter(s => namptR[s] != null && naprtR[s] != null);
  const shT = tcgaIds.filter(s => tcgaNampt[s] != null && tcgaNaprt[s] != null);

  // Sweet-spot patients for NAMPTi + Vitamin B3 (Niacin) rescue:
  // NAMPT-high (Z > 0.3) AND NAPRT-low (Z < -0.5) => tumor depends on NAMPT and CANNOT use Vitamin B3 rescue, while healthy bone marrow/retina (NAPRT+) CAN!
  const sweetProt = shP.filter(s => namptP[s] > 0.3 && naprtP[s] < -0.5);
  const naprtLowProt = shP.filter(s => naprtP[s] < -0.5);
  const sweetTcga = shT.filter(s => tcgaNampt[s] > 0.3 && tcgaNaprt[s] < -0.5);

  const result = {
    cptac2021Protein: {
      nMeasured: shP.length,
      namptVsNaprtCorrR: pearson(shP.map(s => namptP[s]), shP.map(s => naprtP[s])).r,
      naprtLowCount: naprtLowProt.length,
      naprtLowPct: Number((100 * naprtLowProt.length / Math.max(1, shP.length)).toFixed(1)),
      namptHiNaprtLoCount: sweetProt.length,
      namptHiNaprtLoPct: Number((100 * sweetProt.length / Math.max(1, shP.length)).toFixed(1)),
    },
    cptac2021Mrna: {
      nMeasured: shR.length,
      namptVsNaprtCorrR: pearson(shR.map(s => namptR[s]), shR.map(s => naprtR[s])).r,
    },
    tcgaMrna: {
      nMeasured: shT.length,
      namptVsNaprtCorrR: pearson(shT.map(s => tcgaNampt[s]), shT.map(s => tcgaNaprt[s])).r,
      namptHiNaprtLoCount: sweetTcga.length,
      namptHiNaprtLoPct: Number((100 * sweetTcga.length / Math.max(1, shT.length)).toFixed(1)),
    }
  };
  console.log('=== NAMPT / NAPRT (VITAMIN B3 RESCUE) BIOMARKER PROOF ===');
  console.log(JSON.stringify(result, null, 2));
  return result;
}

// ---------- PART 2: Live ChEMBL Drug & Potency Extraction ----------
const DRUG_CURATION = [
  // Winning validated targets + best concrete clinical/approved drugs
  { target: 'MET',   chemblTarget: 'CHEMBL3717', drugs: ['CAPMATINIB', 'TEPOTINIB', 'SAVOLITINIB', 'CABOZANTINIB'] },
  { target: 'CDK6',  chemblTarget: 'CHEMBL2508', drugs: ['ABEMACICLIB', 'RIBOCICLIB', 'PALBOCICLIB'] },
  { target: 'NAMPT', chemblTarget: 'CHEMBL1744525', drugs: ['DAPORINAD', 'KPT-9274', 'OT-82', 'TEGLARINAD'] },
  { target: 'PRMT5', chemblTarget: 'CHEMBL1795116', drugs: ['AMG-193', 'TNG908', 'BMS-986504', 'ONAMETASTAT'] },
  { target: 'ERBB2', chemblTarget: 'CHEMBL1824', drugs: ['TUCATINIB', 'NERATINIB', 'TRASTUZUMAB DERUXTECAN'] },
  { target: 'ERBB3', chemblTarget: 'CHEMBL5838', drugs: ['PATRITUMAB DERUXTECAN', 'ZENOCUTUZUMAB'] },
];

async function queryChEMBL() {
  const base = 'https://www.ebi.ac.uk/chembl/api/data';
  const results = {};

  for (const group of DRUG_CURATION) {
    // 1. Verify target pref_name and fetch top clinical mechanisms + potent activities for that target
    let targetInfo = null;
    try {
      targetInfo = await fetchJson(`${base}/target/${group.chemblTarget}.json`);
    } catch {
      const s = await fetchJson(`${base}/target/search.json?q=${group.target}&limit=5`);
      targetInfo = (s.targets || []).find(t => t.organism === 'Homo sapiens' && t.target_type === 'SINGLE PROTEIN') || s.targets?.[0];
    }
    const tid = targetInfo?.target_chembl_id || group.chemblTarget;

    // Fetch mechanisms (approved & clinical drugs directly mapped to this human target!)
    const mechResp = await fetchJson(`${base}/mechanism.json?target_chembl_id=${tid}&limit=40`).catch(() => ({ mechanisms: [] }));
    const mechMols = new Map();
    for (const m of (mechResp.mechanisms || [])) {
      if (m.molecule_chembl_id && !mechMols.has(m.molecule_chembl_id)) {
        mechMols.set(m.molecule_chembl_id, m.mechanism_of_action);
      }
    }

    // Also search by curated clinical drug names in case newer 2024-2026 drugs are in ChEMBL molecule table
    for (const name of group.drugs) {
      const mRes = await fetchJson(`${base}/molecule.json?pref_name__iexact=${encodeURIComponent(name)}&limit=2`).catch(() => ({ molecules: [] }));
      for (const mol of (mRes.molecules || [])) {
        if (!mechMols.has(mol.molecule_chembl_id)) mechMols.set(mol.molecule_chembl_id, 'Curated clinical candidate');
      }
    }

    const molIds = [...mechMols.keys()].slice(0, 15);
    const enriched = [];
    if (molIds.length > 0) {
      const molBatch = await fetchJson(`${base}/molecule.json?molecule_chembl_id__in=${molIds.join(',')}&limit=20`).catch(() => ({ molecules: [] }));
      // Fetch measured IC50 / Ki bioactivities on this exact target for those molecules!
      const actResp = await fetchJson(
        `${base}/activity.json?target_chembl_id=${tid}&molecule_chembl_id__in=${molIds.join(',')}&standard_type__in=IC50,Ki,Kd&pchembl_value__isnull=false&limit=200`
      ).catch(() => ({ activities: [] }));

      const actsByMol = {};
      for (const a of (actResp.activities || [])) {
        const id = a.molecule_chembl_id;
        const valNm = parseFloat(a.standard_value);
        const pCh = parseFloat(a.pchembl_value);
        if (!Number.isNaN(valNm) && a.standard_units === 'nM') {
          if (!actsByMol[id]) actsByMol[id] = [];
          actsByMol[id].push({ type: a.standard_type, nM: valNm, pCh });
        }
      }

      for (const mol of (molBatch.molecules || [])) {
        const id = mol.molecule_chembl_id;
        const acts = actsByMol[id] || [];
        acts.sort((a, b) => a.nM - b.nM);
        const medNm = acts.length ? acts[Math.floor(acts.length / 2)].nM : null;
        const bestNm = acts.length ? acts[0].nM : null;
        const bestPch = acts.length ? Math.max(...acts.map(x => x.pCh)) : null;
        const props = mol.molecule_properties || {};
        enriched.push({
          chemblId: id,
          name: mol.pref_name || id,
          type: mol.molecule_type,
          maxPhase: mol.max_phase != null ? Number(mol.max_phase) : null,
          oral: Boolean(mol.oral),
          firstApproval: mol.first_approval || null,
          mechanism: mechMols.get(id),
          mw: props.full_mwt ? Number(Number(props.full_mwt).toFixed(1)) : null,
          alogp: props.alogp ? Number(Number(props.alogp).toFixed(2)) : null,
          ro5Violations: props.num_ro5_violations ?? null,
          nAssays: acts.length,
          medianPotencyNm: medNm != null ? Number(medNm.toFixed(2)) : null,
          bestPotencyNm: bestNm != null ? Number(bestNm.toFixed(2)) : null,
          maxPChEMBL: bestPch != null ? Number(bestPch.toFixed(2)) : null
        });
      }
      enriched.sort((a, b) => (b.maxPhase ?? 0) - (a.maxPhase ?? 0) || (b.maxPChEMBL ?? 0) - (a.maxPChEMBL ?? 0));
    }

    results[group.target] = {
      targetChEMBL: tid,
      targetName: targetInfo?.pref_name || group.target,
      drugs: enriched.slice(0, 8)
    };
  }

  console.log('\n=== LIVE ChEMBL PHARMACOLOGY FOR CROSS-COHORT VALIDATED TARGETS ===');
  for (const [sym, info] of Object.entries(results)) {
    console.log(`\n[${sym}] (${info.targetChEMBL} - ${info.targetName})`);
    for (const d of info.drugs.slice(0, 5)) {
      const pot = d.medianPotencyNm != null ? `med=${d.medianPotencyNm} nM (best=${d.bestPotencyNm} nM, pCh=${d.maxPChEMBL}, n=${d.nAssays})` : 'no nM assay / biologic';
      console.log(`  - ${(d.name || '').padEnd(24)} | Phase=${String(d.maxPhase ?? 'NA').padEnd(3)} | Oral=${String(d.oral).padEnd(5)} | MW=${String(d.mw ?? '-').padEnd(6)} | ${pot}`);
    }
  }
  return results;
}

async function main() {
  const [naprt, chembl] = await Promise.all([testNaprtRescue(), queryChEMBL()]);
  const payload = { generatedAt: new Date().toISOString(), naprtRescue: naprt, chemblPharmacology: chembl };
  fs.writeFileSync(path.join(OUT_DIR, 'phase2_pharmacology_and_naprt.json'), JSON.stringify(payload, null, 2));
  console.log(`\nSaved Phase 2 pharmacology & NAPRT proof to ${path.join(OUT_DIR, 'phase2_pharmacology_and_naprt.json')}`);
}

main().catch(e => { console.error('FATAL:', e); process.exit(1); });
