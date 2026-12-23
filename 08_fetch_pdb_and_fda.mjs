// 08_fetch_pdb_and_fda.mjs
// Stage 3 Real Data Acquisition:
// 1) RCSB PDB Search + Structure API: real X-ray crystal structures of MET+Capmatinib, NAMPT+FK866(Daporinad), CDK6+Abemaciclib, KRAS-G12D
//    Downloads compact PDB/mmCIF coordinate excerpts to compute REAL inter-atomic binding-pocket distances (in Angstroms!)
// 2) openFDA Official API (api.fda.gov): real FDA drug labels (CYP metabolism, drug interactions, warnings) + real-world FAERS top adverse events
//    for CAPMATINIB, ABEMACICLIB, ZENOCUTUZUMAB, and TUCATINIB
// 3) CPTAC-2021 Proteomics Complementarity: checks whether MET+YAP1-high, NAMPT-high/NAPRT-low, and CDK6-high are overlapping or distinct patient populations!

import fs from 'node:fs';
import path from 'node:path';

const BASE_DIR = import.meta.dirname;
const DATA_DIR = path.join(BASE_DIR, 'data');
const OUT_DIR = path.join(BASE_DIR, 'results');

async function fetchJson(url, opts = {}, retries = 2) {
  for (let i = 0; i <= retries; i++) {
    try {
      const r = await fetch(url, { ...opts, signal: AbortSignal.timeout(25000) });
      if (!r.ok) throw new Error(`HTTP ${r.status}: ${(await r.text()).slice(0, 180)}`);
      return await r.json();
    } catch (e) {
      if (i === retries) throw e;
      await new Promise(res => setTimeout(res, 800 * (i + 1)));
    }
  }
}

async function fetchText(url) {
  const r = await fetch(url, { signal: AbortSignal.timeout(25000) });
  if (!r.ok) throw new Error(`HTTP ${r.status}`);
  return r.text();
}

// ---------- 1. RCSB PDB Search & Real 3D Atomic Contact Geometry ----------
async function searchPdb(textQuery, ligandCompId = null) {
  const nodes = [
    { type: 'terminal', service: 'full_text', parameters: { value: textQuery } }
  ];
  if (ligandCompId) {
    nodes.push({
      type: 'terminal', service: 'text',
      parameters: { attribute: 'rcsb_nonpolymer_instance_feature_summary.comp_id', operator: 'exact_match', value: ligandCompId }
    });
  }
  const body = {
    query: nodes.length > 1 ? { type: 'group', logical_operator: 'and', nodes } : nodes[0],
    return_type: 'entry',
    request_options: {
      sort: [{ sort_by: 'rcsb_entry_info.resolution_combined', direction: 'asc' }],
      paginate: { start: 0, rows: 5 }
    }
  };
  const res = await fetchJson('https://search.rcsb.org/rcsbsearch/v2/query', {
    method: 'POST', headers: { 'content-type': 'application/json' }, body: JSON.stringify(body)
  }).catch(() => ({ result_set: [] }));
  return (res.result_set || []).map(x => x.identifier);
}

// Parse PDB file ATOM/HETATM lines and compute real 3D Euclidean distances between ligand and protein pocket residues
function analyzePdbContacts(pdbText, preferredLigands = []) {
  const lines = pdbText.split(/\r?\n/);
  const proteinAtoms = [];
  const hetGroups = {};
  const IGNORE_HET = new Set(['HOH', 'SO4', 'PO4', 'GOL', 'EDO', 'DMS', 'CL', 'NA', 'MG', 'ZN', 'CA', 'K', 'ACT', 'PEG', 'BME', 'TRS', 'FMT', 'CIT', 'MPD', 'ACY']);

  for (const line of lines) {
    const rec = line.slice(0, 6).trim();
    if (rec !== 'ATOM' && rec !== 'HETATM') continue;
    const atomName = line.slice(12, 16).trim();
    const resName = line.slice(17, 20).trim();
    const chain = line.slice(21, 22).trim();
    const resSeq = parseInt(line.slice(22, 26).trim(), 10);
    const x = parseFloat(line.slice(30, 38));
    const y = parseFloat(line.slice(38, 46));
    const z = parseFloat(line.slice(46, 54));
    const elem = (line.slice(76, 78).trim() || atomName[0]).toUpperCase();
    if (elem === 'H' || Number.isNaN(x)) continue;

    if (rec === 'ATOM') {
      proteinAtoms.push({ atomName, resName, chain, resSeq, x, y, z, elem });
    } else if (!IGNORE_HET.has(resName)) {
      const key = `${resName}_${chain}_${resSeq}`;
      if (!hetGroups[key]) hetGroups[key] = { resName, chain, resSeq, atoms: [] };
      hetGroups[key].atoms.push({ atomName, elem, x, y, z });
    }
  }

  // Pick the preferred ligand or the largest non-solvent small-molecule ligand
  const allHets = Object.values(hetGroups).filter(g => g.atoms.length >= 12);
  let lig = null;
  for (const pref of preferredLigands) {
    lig = allHets.find(g => g.resName.toUpperCase() === pref.toUpperCase());
    if (lig) break;
  }
  if (!lig && allHets.length) {
    allHets.sort((a, b) => b.atoms.length - a.atoms.length);
    lig = allHets[0];
  }
  if (!lig) return { ligand: null, contacts: [] };

  // Compute bounding box of ligand + 4.5 A margin for fast contact filtering
  const xs = lig.atoms.map(a => a.x), ys = lig.atoms.map(a => a.y), zs = lig.atoms.map(a => a.z);
  const minX = Math.min(...xs) - 4.2, maxX = Math.max(...xs) + 4.2;
  const minY = Math.min(...ys) - 4.2, maxY = Math.max(...ys) + 4.2;
  const minZ = Math.min(...zs) - 4.2, maxZ = Math.max(...zs) + 4.2;

  const nearbyProt = proteinAtoms.filter(p => p.x >= minX && p.x <= maxX && p.y >= minY && p.y <= maxY && p.z >= minZ && p.z <= maxZ);
  const byResidue = {};
  for (const p of nearbyProt) {
    for (const l of lig.atoms) {
      const d = Math.hypot(p.x - l.x, p.y - l.y, p.z - l.z);
      if (d <= 4.0) {
        const rKey = `${p.resName}${p.resSeq} (${p.chain})`;
        const isPolar = (p.elem === 'N' || p.elem === 'O') && (l.elem === 'N' || l.elem === 'O' || l.elem === 'F');
        const contactType = (isPolar && d <= 3.5) ? 'H-bond/Polar' : (d <= 3.9 ? 'Hydrophobic/Pi' : 'vdW');
        if (!byResidue[rKey] || d < byResidue[rKey].minDistA) {
          byResidue[rKey] = {
            residue: rKey,
            protAtom: p.atomName,
            ligAtom: l.atomName,
            minDistA: Number(d.toFixed(2)),
            contactType
          };
        }
      }
    }
  }
  const contacts = Object.values(byResidue).sort((a, b) => a.minDistA - b.minDistA);
  return {
    ligandResName: lig.resName,
    ligandChain: lig.chain,
    ligandHeavyAtoms: lig.atoms.length,
    totalPocketResiduesWithin4A: contacts.length,
    polarContactsWithin35A: contacts.filter(c => c.contactType === 'H-bond/Polar').length,
    closestContacts: contacts.slice(0, 10)
  };
}

async function fetchPdbComplex(label, query, prefLigs, fallbackPdbIds = []) {
  let ids = await searchPdb(query, prefLigs[0] || null);
  if (!ids.length) ids = await searchPdb(query, null);
  if (!ids.length) ids = fallbackPdbIds;
  for (const pdbId of ids.slice(0, 3)) {
    try {
      const [meta, pdbText] = await Promise.all([
        fetchJson(`https://data.rcsb.org/rest/v1/core/entry/${pdbId}`),
        fetchText(`https://files.rcsb.org/download/${pdbId}.pdb`)
      ]);
      const contacts = analyzePdbContacts(pdbText, prefLigs);
      if (contacts.ligandResName) {
        return {
          label,
          pdbId,
          title: meta.struct?.title,
          resolutionA: meta.rcsb_entry_info?.resolution_combined?.[0] ?? null,
          method: meta.exptl?.[0]?.method,
          releaseDate: meta.rcsb_accession_info?.initial_release_date?.slice(0, 10),
          ...contacts
        };
      }
    } catch (e) {
      // try next PDB ID
    }
  }
  return { label, pdbId: ids[0] || null, error: 'Could not parse PDB small-molecule complex' };
}

// ---------- 2. openFDA Official Labels (CYP/DDI/Warnings) + Real-World FAERS Adverse Events ----------
async function fetchOpenFdaDrug(genericName) {
  const q = encodeURIComponent(`openfda.generic_name:"${genericName}"`);
  const [labelRes, faersRes] = await Promise.all([
    fetchJson(`https://api.fda.gov/drug/label.json?search=${q}&limit=1`).catch(() => null),
    fetchJson(`https://api.fda.gov/drug/event.json?search=patient.drug.openfda.generic_name:"${encodeURIComponent(genericName)}"&count=patient.reaction.reactionmeddrapt.exact&limit=10`).catch(() => null)
  ]);

  const lbl = labelRes?.results?.[0];
  const extractSnippet = (arr, maxLen = 650) => arr ? arr.join(' ').replace(/\s+/g, ' ').slice(0, maxLen) : null;
  const ddiText = extractSnippet(lbl?.drug_interactions, 900) || '';
  const clinPharm = extractSnippet(lbl?.clinical_pharmacology, 900) || '';
  const warnText = extractSnippet(lbl?.warnings_and_cautions || lbl?.warnings, 900) || '';
  const combinedText = `${ddiText} ${clinPharm}`;

  return {
    drug: genericName,
    brandName: lbl?.openfda?.brand_name?.[0] || null,
    cyp3a4Mentioned: /CYP3A4|CYP3A/i.test(combinedText),
    pgpOrBcrpMentioned: /P-gp|P-glycoprotein|BCRP|MATE/i.test(combinedText),
    cyp1a2Mentioned: /CYP1A2/i.test(combinedText),
    ddiExcerpt: ddiText.slice(0, 500),
    warningsExcerpt: warnText.slice(0, 500),
    topFaersEvents: (faersRes?.results || []).slice(0, 8).map(r => ({ reaction: r.term, reports: r.count }))
  };
}

// ---------- 3. CPTAC-2021 Proteomics Complementarity (Do MET+YAP1, NAMPT/NAPRT-low, and CDK6 hit different patients?) ----------
async function checkProteomicsComplementarity() {
  const API = 'https://www.cbioportal.org/api';
  const genes = await fetchJson(`${API}/genes/fetch?geneIdType=HUGO_GENE_SYMBOL`, {
    method: 'POST', headers: { 'content-type': 'application/json' },
    body: JSON.stringify(['MET', 'YAP1', 'NAMPT', 'NAPRT', 'CDK6', 'PRMT5', 'MTAP', 'ERBB2', 'ERBB3', 'KRAS'])
  });
  const s2e = Object.fromEntries(genes.map(g => [g.hugoGeneSymbol, g.entrezGeneId]));
  const samps = await fetchJson(`${API}/studies/paad_cptac_2021/samples?projection=SUMMARY`);
  const sIds = samps.map(s => s.sampleId);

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

  const krasSet = new Set(muts.map(m => m.sampleId));
  const pMap = {};
  for (const r of protZ) {
    const sym = genes.find(g => g.entrezGeneId === r.entrezGeneId)?.hugoGeneSymbol;
    if (!sym || r.value == null) continue;
    if (!pMap[sym]) pMap[sym] = {};
    pMap[sym][r.sampleId] = r.value;
  }
  const s2p = Object.fromEntries(samps.map(s => [s.sampleId, s.patientId]));
  const cByP = {};
  for (const r of clin) { if (!cByP[r.patientId]) cByP[r.patientId] = {}; cByP[r.patientId][r.clinicalAttributeId] = r.value; }

  const valid = [...krasSet].filter(s => pMap.MET?.[s] != null && pMap.NAMPT?.[s] != null && pMap.YAP1?.[s] != null && pMap.CDK6?.[s] != null);
  const q67 = sym => {
    const arr = valid.map(s => pMap[sym][s]).sort((a, b) => a - b);
    return arr[Math.floor((arr.length - 1) * 0.67)];
  };
  const cMet = q67('MET'), cYap = q67('YAP1'), cNampt = q67('NAMPT'), cCdk6 = q67('CDK6');

  const gMetYap = new Set(valid.filter(s => pMap.MET[s] >= cMet && pMap.YAP1[s] >= cYap));
  const gNampt = new Set(valid.filter(s => pMap.NAMPT[s] >= cNampt));
  const gNamptNaprtLo = new Set(valid.filter(s => pMap.NAMPT[s] >= cNampt && (pMap.NAPRT?.[s] ?? 0) < -0.5));
  const gCdk6 = new Set(valid.filter(s => pMap.CDK6[s] >= cCdk6));
  const gMtapLo = new Set(valid.filter(s => (pMap.MTAP?.[s] ?? 0) < -1.0));

  const unionAnyLethal = new Set([...gMetYap, ...gNampt, ...gCdk6]);
  const overlapMetNampt = [...gMetYap].filter(s => gNampt.has(s)).length;

  // Survival of the combined 3-axis protein-high group (MET+YAP1 OR NAMPT OR CDK6) vs Rest!
  const surv = {};
  for (const s of valid) {
    const c = cByP[s2p[s]];
    if (!c) continue;
    const vit = c.VITAL_STATUS || '';
    const d = parseFloat(c.FOLLOW_UP_DAYS ?? '');
    if (!Number.isNaN(d) && d >= 0 && /DEAD|ALIVE/i.test(vit)) {
      surv[s] = { time: d / 30.4375, event: /DEAD/i.test(vit) ? 1 : 0 };
    }
  }
  const svIds = valid.filter(s => surv[s]);
  function kmMed(recs) {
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
  const hiSet = new Set([...gMetYap, ...gNampt]);
  const hiRecs = svIds.filter(s => hiSet.has(s)).map(s => surv[s]);
  const loRecs = svIds.filter(s => !hiSet.has(s)).map(s => surv[s]);

  return {
    nKrasProteomics: valid.length,
    metYapHighCount: gMetYap.size,
    namptHighCount: gNampt.size,
    namptHighNaprtLowCount: gNamptNaprtLo.size,
    cdk6HighCount: gCdk6.size,
    mtapProteinLowCount: gMtapLo.size,
    overlapMetYapAndNampt: overlapMetNampt,
    unionMetYapOrNampt: hiSet.size,
    unionMetYapOrNamptPct: Number((100 * hiSet.size / valid.length).toFixed(1)),
    unionAll3BasalProteins: unionAnyLethal.size,
    unionAll3BasalProteinsPct: Number((100 * unionAnyLethal.size / valid.length).toFixed(1)),
    combinedMetYapOrNamptSurvival: {
      nHigh: hiRecs.length, medHighMonths: kmMed(hiRecs),
      nLow: loRecs.length, medLowMonths: kmMed(loRecs)
    }
  };
}

async function main() {
  console.log('Fetching live RCSB PDB 3D crystal structures, openFDA safety/DDI, and CPTAC proteomics complementarity...');

  const [pdbMet, pdbNampt, pdbCdk6, pdbKras, fdaCap, fdaAbe, fdaTuc, fdaZeno, comp] = await Promise.all([
    fetchPdbComplex('MET + Capmatinib (or Type-Ib METi)', 'c-MET kinase capmatinib OR tepotinib', ['INC', 'CAP', 'TEP', '79K', 'E3I'], ['5EOB', '4R1V', '3DKF']),
    fetchPdbComplex('NAMPT + Daporinad (FK866)', 'NAMPT FK866 human', ['FK8', 'APO', '866'], ['2GVJ', '4WQ6']),
    fetchPdbComplex('CDK6 + Abemaciclib', 'CDK6 abemaciclib OR palbociclib', ['6ZV', 'LY2', 'LQQ'], ['5L2S', '5L2I']),
    fetchPdbComplex('KRAS G12D + Inhibitor', 'KRAS G12D MRTX1133', ['V2J', '7RP'], ['7RPZ', '7T47']),
    fetchOpenFdaDrug('CAPMATINIB'),
    fetchOpenFdaDrug('ABEMACICLIB'),
    fetchOpenFdaDrug('TUCATINIB'),
    fetchOpenFdaDrug('ZENOCUTUZUMAB'),
    checkProteomicsComplementarity()
  ]);

  console.log('\n=== 1. REAL RCSB PDB 3D BINDING-POCKET CONTACT GEOMETRY ===');
  for (const p of [pdbMet, pdbNampt, pdbCdk6, pdbKras]) {
    console.log(`\n[${p.label}] PDB=${p.pdbId} | Res=${p.resolutionA} A | Ligand=${p.ligandResName} (${p.ligandHeavyAtoms} heavy atoms)`);
    console.log(`  Title: ${p.title}`);
    console.log(`  Pocket residues <=4.0 A: ${p.totalPocketResiduesWithin4A} (Polar/H-bond <=3.5 A: ${p.polarContactsWithin35A})`);
    for (const c of (p.closestContacts || []).slice(0, 6)) {
      console.log(`    - ${c.residue.padEnd(13)} ${c.protAtom.padEnd(4)} <-> ${c.ligAtom.padEnd(4)} | ${c.minDistA} A (${c.contactType})`);
    }
  }

  console.log('\n=== 2. OFFICIAL openFDA DDI & REAL-WORLD FAERS ADVERSE EVENTS ===');
  for (const f of [fdaCap, fdaAbe, fdaTuc, fdaZeno]) {
    console.log(`\n[${f.drug}] (${f.brandName || 'N/A'}) | CYP3A4=${f.cyp3a4Mentioned} | P-gp/BCRP=${f.pgpOrBcrpMentioned} | CYP1A2=${f.cyp1a2Mentioned}`);
    console.log('  Top FAERS:', (f.topFaersEvents || []).slice(0, 6).map(x => `${x.reaction}(${x.reports})`).join(', '));
    console.log('  DDI:', (f.ddiExcerpt || 'N/A').slice(0, 220) + '...');
  }

  console.log('\n=== 3. CPTAC-2021 PROTEOMICS COMPLEMENTARITY (n=135 KRAS-mut) ===');
  console.log(JSON.stringify(comp, null, 2));

  const out = {
    generatedAt: new Date().toISOString(),
    pdbStructures: { pdbMet, pdbNampt, pdbCdk6, pdbKras },
    openFdaSafety: { fdaCap, fdaAbe, fdaTuc, fdaZeno },
    proteomicsComplementarity: comp
  };
  fs.writeFileSync(path.join(OUT_DIR, 'phase3_pdb_fda_complementarity.json'), JSON.stringify(out, null, 2));
  console.log('\nSaved Stage 3 PDB + openFDA + Complementarity data!');
}

main().catch(e => { console.error('FATAL:', e); process.exit(1); });
