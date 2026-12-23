// 01_fetch_all_data.mjs
// Fetches real live data from:
// 1) Open Targets Platform v4 (Ensembl mapping, PDAC association, DepMap CRISPR essentiality across 50 pancreas lines & all tissues, tractability, known drugs, safety liabilities)
// 2) cBioPortal TCGA-PAAD PanCancer Atlas (patient-level somatic mutations, GISTIC CNA, mRNA Z-scores, clinical Overall Survival)
// 3) ClinicalTrials.gov v2 API (active/recruiting PDAC + KRAS inhibitor trials & target-specific PDAC trials)
// 4) Europe PMC REST API (2022-2026 literature & preprint counts for KRAS resistance in PDAC)

import fs from 'node:fs';
import path from 'node:path';

const BASE_DIR = import.meta.dirname;
const DATA_DIR = path.join(BASE_DIR, 'data');
fs.mkdirSync(DATA_DIR, { recursive: true });

const PANEL = [
  // Stratification / Core PDAC Drivers
  { symbol: 'KRAS',   axis: 'Core Driver', role: 'driver' },
  { symbol: 'TP53',   axis: 'Core Driver', role: 'driver' },
  { symbol: 'CDKN2A', axis: 'Core Driver', role: 'driver' },
  { symbol: 'SMAD4',  axis: 'Core Driver', role: 'driver' },
  { symbol: 'MTAP',   axis: 'Core Driver', role: 'biomarker' },

  // Axis 1: RTK & Upstream RAS Feedback
  { symbol: 'EGFR',   axis: 'RTK/Feedback', role: 'target' },
  { symbol: 'ERBB2',  axis: 'RTK/Feedback', role: 'target' },
  { symbol: 'ERBB3',  axis: 'RTK/Feedback', role: 'target' },
  { symbol: 'MET',    axis: 'RTK/Feedback', role: 'target' },
  { symbol: 'FGFR1',  axis: 'RTK/Feedback', role: 'target' },
  { symbol: 'PTPN11', axis: 'RTK/Feedback', role: 'target' }, // SHP2
  { symbol: 'SOS1',   axis: 'RTK/Feedback', role: 'target' },

  // Axis 2: PI3K/AKT/mTOR & CK2 Bypass
  { symbol: 'PIK3CA',  axis: 'PI3K/CK2 Bypass', role: 'target' },
  { symbol: 'PIK3CG',  axis: 'PI3K/CK2 Bypass', role: 'target' },
  { symbol: 'AKT1',    axis: 'PI3K/CK2 Bypass', role: 'target' },
  { symbol: 'MTOR',    axis: 'PI3K/CK2 Bypass', role: 'target' },
  { symbol: 'CSNK2A1', axis: 'PI3K/CK2 Bypass', role: 'target' }, // CK2alpha

  // Axis 3: Hippo / YAP1-TEAD Escape
  { symbol: 'YAP1',  axis: 'Hippo/YAP-TEAD', role: 'target' },
  { symbol: 'WWTR1', axis: 'Hippo/YAP-TEAD', role: 'target' }, // TAZ
  { symbol: 'TEAD1', axis: 'Hippo/YAP-TEAD', role: 'target' },
  { symbol: 'TEAD4', axis: 'Hippo/YAP-TEAD', role: 'target' },

  // Axis 4: Epigenetic / Super-Enhancer / EMT
  { symbol: 'BRD4',  axis: 'Epigenetic/EMT', role: 'target' },
  { symbol: 'EP300', axis: 'Epigenetic/EMT', role: 'target' },
  { symbol: 'FOSL1', axis: 'Epigenetic/EMT', role: 'target' },
  { symbol: 'MYC',   axis: 'Epigenetic/EMT', role: 'target' },
  { symbol: 'HDAC1', axis: 'Epigenetic/EMT', role: 'target' },

  // Axis 5: Autophagy / Metabolic / Ferroptosis
  { symbol: 'ULK1',    axis: 'Autophagy/Metabolism', role: 'target' },
  { symbol: 'PIK3C3',  axis: 'Autophagy/Metabolism', role: 'target' }, // VPS34
  { symbol: 'NAMPT',   axis: 'Autophagy/Metabolism', role: 'target' },
  { symbol: 'SLC7A11', axis: 'Autophagy/Metabolism', role: 'target' },
  { symbol: 'GPX4',    axis: 'Autophagy/Metabolism', role: 'target' },

  // Axis 6: Cell Cycle / DDR / Synthetic Lethality (chr9p21 MTAP)
  { symbol: 'CDK4',  axis: 'CellCycle/SynLethal', role: 'target' },
  { symbol: 'CDK6',  axis: 'CellCycle/SynLethal', role: 'target' },
  { symbol: 'WEE1',  axis: 'CellCycle/SynLethal', role: 'target' },
  { symbol: 'ATR',   axis: 'CellCycle/SynLethal', role: 'target' },
  { symbol: 'PRMT5', axis: 'CellCycle/SynLethal', role: 'target' },
  { symbol: 'MAT2A', axis: 'CellCycle/SynLethal', role: 'target' },
];

async function fetchJson(url, opts = {}, retries = 2) {
  for (let i = 0; i <= retries; i++) {
    try {
      const res = await fetch(url, { ...opts, signal: AbortSignal.timeout(25000) });
      if (!res.ok) {
        const txt = await res.text();
        throw new Error(`HTTP ${res.status}: ${txt.slice(0, 200)}`);
      }
      return await res.json();
    } catch (err) {
      if (i === retries) throw err;
      await new Promise(r => setTimeout(r, 800 * (i + 1)));
    }
  }
}

async function otQuery(query, variables = {}) {
  const data = await fetchJson('https://api.platform.opentargets.org/api/v4/graphql', {
    method: 'POST',
    headers: { 'content-type': 'application/json' },
    body: JSON.stringify({ query, variables })
  });
  if (data.errors) throw new Error('OT GraphQL: ' + JSON.stringify(data.errors).slice(0, 300));
  return data.data;
}

async function mapSymbolsOpenTargets(symbols) {
  const q = `query($terms: [String!]!) {
    mapIds(queryTerms: $terms, entityNames: ["target"]) {
      mappings {
        term
        hits { id name entity score }
      }
    }
  }`;
  const res = await otQuery(q, { terms: symbols });
  const map = {};
  for (const m of res.mapIds.mappings) {
    const exact = m.hits.find(h => h.name?.toUpperCase() === m.term.toUpperCase()) || m.hits[0];
    if (exact) map[m.term] = exact.id;
  }
  return map;
}

async function fetchOpenTargetsTargets(ensemblIds) {
  // Fetch in batches of 8 to keep payload sizes fast and clean
  const results = {};
  const q = `query($ids: [String!]!) {
    targets(ensemblIds: $ids) {
      id
      approvedSymbol
      approvedName
      isEssential
      prioritisation { items { key value } }
      tractability { label modality value }
      safetyLiabilities { event datasource }
      geneticConstraint { constraintType oe upperRank }
      depMapEssentiality {
        tissueName
        screens { depmapId geneEffect expression }
      }
      associatedDiseases(Bs: ["MONDO_0005184"], page: {index: 0, size: 5}) {
        rows {
          disease { id name }
          score
          datatypeScores { id score }
        }
      }
      drugAndClinicalCandidates {
        count
        rows {
          id
          maxClinicalStage
          drug { id name drugType }
          diseases { disease { id name } }
        }
      }
    }
  }`;
  for (let i = 0; i < ensemblIds.length; i += 6) {
    const batch = ensemblIds.slice(i, i + 6);
    const data = await otQuery(q, { ids: batch });
    for (const t of data.targets) {
      results[t.approvedSymbol] = t;
    }
  }
  return results;
}

async function fetchOpenTargetsPDACAssociations(ensemblIds) {
  // Also fetch PDAC (MONDO_0005184) & Pancreatic Carcinoma (EFO_0002618) direct association scores
  const q = `query($diseaseId: String!, $ids: [String!]!) {
    disease(efoId: $diseaseId) {
      id name
      associatedTargets(Bs: $ids, page: {index: 0, size: 100}) {
        rows {
          target { id approvedSymbol }
          score
          datatypeScores { id score }
        }
      }
    }
  }`;
  const [pdac, panc] = await Promise.all([
    otQuery(q, { diseaseId: 'MONDO_0005184', ids: ensemblIds }).catch(() => null),
    otQuery(q, { diseaseId: 'EFO_0002618', ids: ensemblIds }).catch(() => null),
  ]);
  return { pdac: pdac?.disease, panc: panc?.disease };
}

async function fetchCBioPortalTCGA(symbols) {
  const studyId = 'paad_tcga_pan_can_atlas_2018';
  const base = 'https://www.cbioportal.org/api';

  // 1. Resolve Entrez gene IDs
  const genesResp = await fetchJson(`${base}/genes/fetch?geneIdType=HUGO_GENE_SYMBOL`, {
    method: 'POST',
    headers: { 'content-type': 'application/json' },
    body: JSON.stringify(symbols)
  });
  const entrezIds = genesResp.map(g => g.entrezGeneId);
  const entrezToSymbol = Object.fromEntries(genesResp.map(g => [g.entrezGeneId, g.hugoGeneSymbol]));

  // 2. Fetch samples & patient clinical data (OS_MONTHS, OS_STATUS, etc.)
  const [samples, clinicalPatient] = await Promise.all([
    fetchJson(`${base}/studies/${studyId}/samples?projection=SUMMARY`),
    fetchJson(`${base}/studies/${studyId}/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY`),
  ]);

  // 3. Fetch mutations, GISTIC CNA, and mRNA expression Z-scores for our panel genes
  const sampleIds = samples.map(s => s.sampleId);
  const [mutations, cna, mrnaZ] = await Promise.all([
    fetchJson(`${base}/molecular-profiles/${studyId}_mutations/mutations/fetch?projection=SUMMARY`, {
      method: 'POST',
      headers: { 'content-type': 'application/json' },
      body: JSON.stringify({ sampleIds, entrezGeneIds: entrezIds })
    }),
    fetchJson(`${base}/molecular-profiles/${studyId}_gistic/discrete-copy-number/fetch?projection=SUMMARY`, {
      method: 'POST',
      headers: { 'content-type': 'application/json' },
      body: JSON.stringify({ sampleIds, entrezGeneIds: entrezIds })
    }),
    fetchJson(`${base}/molecular-profiles/${studyId}_rna_seq_v2_mrna_median_all_sample_Zscores/molecular-data/fetch?projection=SUMMARY`, {
      method: 'POST',
      headers: { 'content-type': 'application/json' },
      body: JSON.stringify({ sampleIds, entrezGeneIds: entrezIds })
    }),
  ]);

  return {
    studyId,
    genes: genesResp,
    entrezToSymbol,
    samples,
    clinicalPatient,
    mutations,
    cna,
    mrnaZ,
  };
}

async function fetchClinicalTrials() {
  // 1. Fetch ALL active/recruiting/not-yet-recruiting PDAC trials mentioning KRAS or RAS inhibitors
  const url = 'https://clinicaltrials.gov/api/v2/studies?' + new URLSearchParams({
    'query.cond': 'pancreatic ductal adenocarcinoma OR pancreatic cancer',
    'query.intr': 'KRAS OR daraxonrasib OR RMC-6236 OR zoldonrasib OR RMC-9805 OR MRTX1133 OR ASP3082 OR RMC-5127 OR sotorasib OR adagrasib',
    'filter.overallStatus': 'RECRUITING,ACTIVE_NOT_RECRUITING,NOT_YET_RECRUITING',
    'pageSize': '100',
    'countTotal': 'true'
  });
  const krasTrials = await fetchJson(url);

  // 2. For each major drug class / target pathway, count active PDAC trials & KRAS-combo trials
  const targetQueries = {
    EGFR: 'EGFR OR erlotinib OR cetuximab OR afatinib OR panitumumab OR osimertinib',
    ERBB2: 'HER2 OR ERBB2 OR trastuzumab OR neratinib OR tucatinib OR zenocutuzumab',
    ERBB3: 'HER3 OR ERBB3 OR patritumab OR zenocutuzumab',
    MET: 'MET OR capmatinib OR tepotinib OR savolitinib OR cabozantinib',
    FGFR1: 'FGFR OR erdafitinib OR pemigatinib OR futibatinib',
    PTPN11: 'SHP2 OR PTPN11 OR TNO155 OR RMC-4630 OR JAB-3312 OR BBP-398',
    SOS1: 'SOS1 OR BI 1701963 OR MRTX0902',
    PIK3CA: 'PI3K OR alpelisib OR inavolisib OR copanlisib OR duvelisib',
    PIK3CG: 'PI3K gamma OR eganelisib OR IPI-549',
    AKT1: 'AKT OR capivasertib OR ipatasertib OR afuresertib',
    MTOR: 'mTOR OR everolimus OR sirolimus OR nab-sirolimus OR sapanisertib',
    CSNK2A1: 'CK2 OR silmitasertib OR CX-4945',
    YAP1: 'YAP OR YAP1 OR TEAD OR VT3989 OR IK-930 OR IAG933',
    WWTR1: 'TAZ OR TEAD OR VT3989 OR IK-930 OR IAG933',
    TEAD1: 'TEAD OR VT3989 OR IK-930 OR IAG933 OR BPI-460372',
    TEAD4: 'TEAD OR VT3989 OR IK-930 OR IAG933',
    BRD4: 'BET OR BRD4 OR ZEN-3694 OR pelabresib OR BMS-986158 OR molibresib',
    EP300: 'EP300 OR p300 OR CBP OR inobrodib OR CCS1477',
    FOSL1: 'FOSL1 OR FRA1',
    MYC: 'MYC OR OMO-103 OR Omomyc',
    HDAC1: 'HDAC OR entinostat OR vorinostat OR panobinostat OR romidepsin',
    ULK1: 'ULK1 OR ULK2 OR DCC-3116 OR SBP-1750 OR hydroxychloroquine',
    PIK3C3: 'VPS34 OR PIK3C3 OR SB02024',
    NAMPT: 'NAMPT OR KPT-9274 OR OT-82',
    SLC7A11: 'SLC7A11 OR xCT OR sulfasalazine OR ferroptosis',
    GPX4: 'GPX4 OR ferroptosis',
    CDK4: 'CDK4 OR palbociclib OR ribociclib OR abemaciclib',
    CDK6: 'CDK6 OR palbociclib OR ribociclib OR abemaciclib',
    WEE1: 'WEE1 OR adavosertib OR azenosertib OR ZN-c3',
    ATR: 'ATR OR ceralasertib OR berzosertib OR elimusertib OR camonsertib',
    PRMT5: 'PRMT5 OR AMG 193 OR MRTX1719 OR BMS-986504 OR TNG908 OR TNG462',
    MAT2A: 'MAT2A OR IDE397 OR AG-270',
  };

  const targetTrialCounts = {};
  const entries = Object.entries(targetQueries);
  for (let i = 0; i < entries.length; i += 4) {
    const chunk = entries.slice(i, i + 4);
    await Promise.all(chunk.map(async ([sym, intr]) => {
      try {
        const [allPdac, comboKras] = await Promise.all([
          fetchJson('https://clinicaltrials.gov/api/v2/studies?' + new URLSearchParams({
            'query.cond': 'pancreatic cancer OR pancreatic ductal adenocarcinoma',
            'query.intr': intr,
            'filter.overallStatus': 'RECRUITING,ACTIVE_NOT_RECRUITING,NOT_YET_RECRUITING',
            'pageSize': '5',
            'countTotal': 'true'
          })),
          fetchJson('https://clinicaltrials.gov/api/v2/studies?' + new URLSearchParams({
            'query.cond': 'pancreatic cancer OR pancreatic ductal adenocarcinoma',
            'query.intr': `(${intr}) AND (KRAS OR daraxonrasib OR RMC-6236 OR zoldonrasib OR RMC-9805 OR MRTX1133 OR sotorasib OR adagrasib OR ASP3082 OR RAS)`,
            'filter.overallStatus': 'RECRUITING,ACTIVE_NOT_RECRUITING,NOT_YET_RECRUITING',
            'pageSize': '5',
            'countTotal': 'true'
          }))
        ]);
        targetTrialCounts[sym] = {
          activePdacTrials: allPdac.totalCount ?? 0,
          activeKrasComboTrials: comboKras.totalCount ?? 0,
          sampleComboNcts: (comboKras.studies || []).map(s => ({
            nctId: s.protocolSection?.identificationModule?.nctId,
            title: s.protocolSection?.identificationModule?.briefTitle,
            phases: s.protocolSection?.designModule?.phases || []
          }))
        };
      } catch (e) {
        targetTrialCounts[sym] = { activePdacTrials: null, activeKrasComboTrials: null, error: e.message };
      }
    }));
  }

  return {
    krasTotalActive: krasTrials.totalCount,
    krasStudies: (krasTrials.studies || []).map(s => ({
      nctId: s.protocolSection?.identificationModule?.nctId,
      title: s.protocolSection?.identificationModule?.briefTitle,
      status: s.protocolSection?.statusModule?.overallStatus,
      phases: s.protocolSection?.designModule?.phases || [],
      interventions: (s.protocolSection?.armsInterventionsModule?.interventions || []).map(x => x.name)
    })),
    targetTrialCounts
  };
}

async function fetchEuropePMC(symbols) {
  const counts = {};
  for (let i = 0; i < symbols.length; i += 6) {
    const chunk = symbols.slice(i, i + 6);
    await Promise.all(chunk.map(async (sym) => {
      try {
        const q = `("pancreatic ductal adenocarcinoma" OR PDAC OR "pancreatic cancer") AND KRAS AND ${sym} AND (resistance OR "synthetic lethal" OR combination) AND PUB_YEAR:[2022 TO 2026]`;
        const res = await fetchJson('https://www.ebi.ac.uk/europepmc/webservices/rest/search?' + new URLSearchParams({
          query: q,
          format: 'json',
          resultType: 'idlist',
          pageSize: '3'
        }));
        counts[sym] = { hitCount2022_2026: res.hitCount ?? 0 };
      } catch (e) {
        counts[sym] = { hitCount2022_2026: null, error: e.message };
      }
    }));
  }
  return counts;
}

async function main() {
  const t0 = Date.now();
  const allSymbols = PANEL.map(p => p.symbol);
  const targetSymbols = PANEL.filter(p => p.role === 'target').map(p => p.symbol);

  console.log(`Starting multi-database fetch for ${allSymbols.length} genes (${targetSymbols.length} candidate targets)...`);

  // Step 1: Map symbols to Ensembl IDs on Open Targets
  const symbolToEnsembl = await mapSymbolsOpenTargets(allSymbols);
  console.log(`Mapped ${Object.keys(symbolToEnsembl).length}/${allSymbols.length} symbols to Ensembl IDs.`);
  const ensemblIds = Object.values(symbolToEnsembl);

  // Step 2: Run all 4 database pipelines in parallel!
  const [otTargets, otDiseaseAssoc, tcga, trials, lit] = await Promise.all([
    fetchOpenTargetsTargets(ensemblIds).then(r => { console.log(`OpenTargets targets OK (${Object.keys(r).length})`); return r; }),
    fetchOpenTargetsPDACAssociations(ensemblIds).then(r => { console.log(`OpenTargets PDAC assoc OK (PDAC:${r.pdac?.associatedTargets?.rows?.length}, Panc:${r.panc?.associatedTargets?.rows?.length})`); return r; }),
    fetchCBioPortalTCGA(allSymbols).then(r => { console.log(`cBioPortal TCGA-PAAD OK (samples=${r.samples.length}, muts=${r.mutations.length}, cna=${r.cna.length}, mrna=${r.mrnaZ.length})`); return r; }),
    fetchClinicalTrials().then(r => { console.log(`ClinicalTrials.gov OK (KRAS active=${r.krasTotalActive})`); return r; }),
    fetchEuropePMC(targetSymbols).then(r => { console.log(`EuropePMC OK (${Object.keys(r).length} targets)`); return r; })
  ]);

  fs.writeFileSync(path.join(DATA_DIR, 'panel.json'), JSON.stringify(PANEL, null, 2));
  fs.writeFileSync(path.join(DATA_DIR, 'opentargets_targets.json'), JSON.stringify(otTargets));
  fs.writeFileSync(path.join(DATA_DIR, 'opentargets_assoc.json'), JSON.stringify(otDiseaseAssoc));
  fs.writeFileSync(path.join(DATA_DIR, 'tcga_paad.json'), JSON.stringify(tcga));
  fs.writeFileSync(path.join(DATA_DIR, 'clinical_trials.json'), JSON.stringify(trials, null, 2));
  fs.writeFileSync(path.join(DATA_DIR, 'europe_pmc.json'), JSON.stringify(lit, null, 2));

  console.log(`\nALL DATA SAVED to ${DATA_DIR} in ${((Date.now() - t0)/1000).toFixed(1)}s`);
}

main().catch(err => {
  console.error('FATAL:', err);
  process.exit(1);
});
