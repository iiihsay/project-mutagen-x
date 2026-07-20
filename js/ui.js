/**
 * UI Controller and Event Handler
 * Manages DOM interactions, tab transitions, catalog search/filter,
 * background animation rendering, and HelixAI Chatbot integration.
 */

import { predictMutationImpact, getAAByCode, getGranthamCategory, setVariantLookup } from './predictor.js';
import { initOverviewCharts, initPredictorRadar, initRocCurve } from './charts.js';
import { processChatbotMessage } from './chatbot.js';

let appState = {
  mutations: [],
  genes: {},
  catalogFiltered: [],
  catalogPage: 1,
  catalogPageSize: 10,
  catalogSortField: 'position',
  catalogSortOrder: 'asc'
};

/**
 * Bootstraps the UI by registering listeners and executing initial renders
 */
export function bootstrapUI(mutations, genes) {
  const THREE_TO_ONE = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'
  };

  mutations.forEach(m => {
    // 1. Correct gene symbol from title (e.g. LOC126862571 -> BRCA1)
    if (m.title) {
      const geneMatch = m.title.match(new RegExp('\\(([^)]+)\\)'));
      if (geneMatch) {
        m.gene = geneMatch[1];
      }
      
      // 2. Extract canonical protein change from title
      const aaMatch = m.title.match(/\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)/);
      if (aaMatch) {
        const wt3 = aaMatch[1].toUpperCase();
        const pos = aaMatch[2];
        const mut3 = aaMatch[3].toUpperCase();
        const wt = THREE_TO_ONE[wt3];
        const mut = THREE_TO_ONE[mut3];
        if (wt && mut) {
          m.protein_change = `${wt}${pos}${mut}`;
        }
      }
    }
  });

  appState.mutations = mutations;
  appState.genes = genes;
  appState.catalogFiltered = [...mutations];
  setVariantLookup(mutations);

  // Dynamically populate gene selectors from genes metadata configuration
  const predGeneSelect = document.getElementById('predGene');
  if (predGeneSelect) {
    predGeneSelect.innerHTML = '';
    Object.keys(genes).forEach(g => {
      const opt = document.createElement('option');
      opt.value = g;
      opt.textContent = `${g} (${genes[g].name})`;
      predGeneSelect.appendChild(opt);
    });
  }

  const catalogGeneFilter = document.getElementById('catalogGeneFilter');
  if (catalogGeneFilter) {
    catalogGeneFilter.innerHTML = '<option value="">All Genes</option>';
    Object.keys(genes).forEach(g => {
      const opt = document.createElement('option');
      opt.value = g;
      opt.textContent = g;
      catalogGeneFilter.appendChild(opt);
    });
  }

  registerTabListeners();
  registerPredictorListeners();
  registerCatalogListeners();
  registerReportListeners();
  registerChatbotListeners();
  registerHelpBubbleListeners();

  // Populate initial screens
  populateHotspots();
  renderCatalogTable();
  updateGlobalStats();
  generateBackgroundParticles();
  
  // Calculate ML metrics and render Analytics/Overview
  const evaluation = evaluateDataset();
  initOverviewCharts(mutations);
  initRocCurve(evaluation.rocData);
  renderAnalyticsHub(evaluation);

  // Trigger default prediction for TP53 R273H so console is not empty
  triggerDefaultConsolePrediction();
}

/* =========================================================================
   1. NAVIGATION & GLOBAL STATS
   ========================================================================= */

function registerTabListeners() {
  const tabs = document.querySelectorAll('.tab-btn');
  tabs.forEach(tab => {
    tab.addEventListener('click', () => {
      const targetView = tab.getAttribute('data-tab');
      
      // Toggle tabs
      tabs.forEach(t => t.classList.remove('active'));
      tab.classList.add('active');

      // Toggle views
      document.querySelectorAll('.tab-content').forEach(view => {
        view.classList.remove('active');
      });
      document.getElementById(`${targetView}Tab`).classList.add('active');

      // Re-trigger chart draws when tabs become visible
      if (targetView === 'overview') {
        initOverviewCharts(appState.mutations);
      } else if (targetView === 'analytics') {
        const evaluation = evaluateDataset();
        initRocCurve(evaluation.rocData);
      }
    });
  });
}

function updateGlobalStats() {
  const total = appState.mutations.length;
  document.getElementById('statTotalMutations').textContent = total;

  // Let's compute overall accuracy of our AI predictor compared to ClinVar ground truth
  const evaluation = evaluateDataset();
  document.getElementById('statAccuracy').textContent = `${Math.round(evaluation.accuracy * 100)}%`;
  document.getElementById('statMatchRate').textContent = `${Math.round(evaluation.sensitivity * 100)}%`;
  document.getElementById('statGenesCount').textContent = Object.keys(appState.genes).length;
}

/* =========================================================================
   2. INTERACTIVE PREDICTOR CONSOLE
   ========================================================================= */

// Pre-defined DNA codons for simple wild-type codon visualization
const AMINO_ACID_CODONS = {
  'A': 'GCG', 'R': 'CGT', 'N': 'AAC', 'D': 'GAT', 'C': 'TGC',
  'Q': 'CAG', 'E': 'GAG', 'G': 'GGC', 'H': 'CAT', 'I': 'ATC',
  'L': 'CTG', 'K': 'AAG', 'M': 'ATG', 'F': 'TTC', 'P': 'CCG',
  'S': 'TCT', 'T': 'ACG', 'W': 'TGG', 'Y': 'TAC', 'V': 'GTC'
};

function registerPredictorListeners() {
  const geneSelect = document.getElementById('predGene');
  const hotspotSelect = document.getElementById('predHotspot');
  const runBtn = document.getElementById('runPredictorBtn');

  // Change hotspots dropdown when gene changes
  geneSelect.addEventListener('change', populateHotspots);

  // Autofill form when hotspot is selected
  hotspotSelect.addEventListener('change', () => {
    const val = hotspotSelect.value;
    if (!val) return;

    // Format: "R273H" or similar
    const wt = val.charAt(0);
    const mut = val.charAt(val.length - 1);
    const pos = val.substring(1, val.length - 1);

    document.getElementById('predWT').value = wt;
    document.getElementById('predPos').value = pos;
    document.getElementById('predMut').value = mut;
  });

  // Run button handler
  runBtn.addEventListener('click', executeConsolePrediction);
}

function populateHotspots() {
  const gene = document.getElementById('predGene').value;
  const hotspotSelect = document.getElementById('predHotspot');
  
  // Clear options
  hotspotSelect.innerHTML = '<option value="">-- Custom Mutation --</option>';

  // Find common mutations for this gene in our dataset
  const common = appState.mutations
    .filter(m => m.gene === gene && m.protein_change)
    .map(m => {
      // Clean p.Arg273His -> R273H
      const pc = m.protein_change.split(',')[0].trim();
      const match = pc.match(/^([A-Z])(\d+)([A-Z])$/i);
      if (match) {
        return match[0];
      }
      return null;
    })
    .filter((v, i, self) => v && self.indexOf(v) === i) // unique
    .slice(0, 8); // top 8

  common.forEach(mut => {
    const opt = document.createElement('option');
    opt.value = mut;
    opt.textContent = `${gene} ${mut}`;
    hotspotSelect.appendChild(opt);
  });
}

function triggerDefaultConsolePrediction() {
  document.getElementById('predGene').value = 'TP53';
  populateHotspots();
  document.getElementById('predHotspot').value = 'R273H';
  document.getElementById('predWT').value = 'R';
  document.getElementById('predPos').value = '273';
  document.getElementById('predMut').value = 'H';
  executeConsolePrediction();
}

function executeConsolePrediction() {
  const gene = document.getElementById('predGene').value;
  const wt = document.getElementById('predWT').value.toUpperCase().trim();
  const pos = parseInt(document.getElementById('predPos').value);
  const mut = document.getElementById('predMut').value.toUpperCase().trim();

  if (!wt || !pos || !mut) {
    alert("Please fill in the Position, Wild-Type, and Mutant amino acids.");
    return;
  }

  const geneData = appState.genes[gene];
  const prediction = predictMutationImpact(gene, pos, wt, mut, geneData);

  if (!prediction.success) {
    alert(prediction.error);
    return;
  }

  renderPredictionResults(prediction);
}

function renderPredictionResults(res) {
  // 1. Pathogenicity Card
  const outcomeCard = document.getElementById('predOutcomeCard');
  outcomeCard.className = `prediction-outcome-card ${res.prediction.badgeClass}`;
  
  document.getElementById('predClassLabel').textContent = res.prediction.classification;
  document.getElementById('predProbValue').textContent = `${Math.round(res.prediction.probability * 100)}% Probability`;
  document.getElementById('predOutcomeDesc').textContent = res.prediction.description;

  // 2. Grantham needle dial rotation
  // Score ranges 0 to 215. Let's map to needle rotation: -90deg to +90deg (180deg total sweep)
  const angle = (res.grantham.score / 215) * 180 - 90;
  const needle = document.getElementById('granthamNeedle');
  if (needle) {
    needle.style.transform = `rotate(${angle}deg)`;
  }
  document.getElementById('granthamValue').textContent = res.grantham.score;
  
  const categoryPill = document.getElementById('granthamCategoryPill');
  categoryPill.textContent = res.grantham.category;
  categoryPill.className = `grantham-category-pill ${res.grantham.class}`;

  // 3. Pipeline scores
  const features = [
    { bar: 'pipeBarChem', val: 'pipeValChem', score: res.grantham.normalized },
    { bar: 'pipeBarCons', val: 'pipeValCons', score: res.conservation.normalized },
    { bar: 'pipeBarDom', val: 'pipeValDom', score: res.domain.score },
    { bar: 'pipeBarBiophys', val: 'pipeValBiophys', score: res.biophysical.score }
  ];

  features.forEach(f => {
    const bar = document.getElementById(f.bar);
    const label = document.getElementById(f.val);
    if (bar) bar.style.width = `${Math.round(f.score * 100)}%`;
    if (label) label.textContent = f.score.toFixed(2);
  });

  // Display detail fields inside the pipeline
  document.getElementById('pipeDetailDom').textContent = `Location: ${res.domain.name}`;
  document.getElementById('pipeDetailCons').textContent = `phyloP: ${res.conservation.phyloP.toFixed(2)}`;

  // 4. Amino Acid detail tables
  renderAADetailTable('predWtTable', res.wildType);
  renderAADetailTable('predMutTable', res.mutant);

  // 5. DNA / Codon comparison
  const wtCodon = AMINO_ACID_CODONS[res.wildType.code] || 'NNN';
  let mutCodon = AMINO_ACID_CODONS[res.mutant.code] || 'NNN';

  // Make codon mutation show a single-nucleotide diff visual if possible
  // Find which nucleotide index differs, and color it
  let codonWTHTML = '';
  let codonMutHTML = '';
  
  let diffIndex = -1;
  for (let i = 0; i < 3; i++) {
    if (wtCodon[i] !== mutCodon[i]) {
      diffIndex = i;
      break;
    }
  }

  for (let i = 0; i < 3; i++) {
    if (i === diffIndex) {
      codonWTHTML += `<span>${wtCodon[i]}</span>`;
      codonMutHTML += `<span class="diff">${mutCodon[i]}</span>`;
    } else {
      codonWTHTML += wtCodon[i];
      codonMutHTML += mutCodon[i];
    }
  }

  document.getElementById('codonWT').innerHTML = codonWTHTML;
  document.getElementById('codonMut').innerHTML = codonMutHTML;

  // 6. Draw properties Radar chart
  initPredictorRadar(res.wildType, res.mutant);
}

function renderAADetailTable(elementId, aa) {
  const container = document.getElementById(elementId);
  if (!container) return;

  container.innerHTML = `
    <div class="aa-header">
      <span class="aa-name">${aa.name}</span>
      <span class="aa-pill ${aa.type}">${aa.code}</span>
    </div>
    <div class="aa-grid">
      <div class="aa-field"><span class="field-name">Chemical Group</span><span class="field-val" style="text-transform: capitalize;">${aa.type}</span></div>
      <div class="aa-field"><span class="field-name">Electrostatic Charge</span><span class="field-val">${aa.charge > 0 ? '+' : ''}${aa.charge}</span></div>
      <div class="aa-field"><span class="field-name">Molecular Volume</span><span class="field-val">${aa.volume} Å³</span></div>
      <div class="aa-field"><span class="field-name">Hydropathy Index</span><span class="field-val">${aa.hydropathy}</span></div>
    </div>
  `;
}

/* =========================================================================
   3. PATHOGENICITY CATALOG
   ========================================================================= */

function registerCatalogListeners() {
  const searchInput = document.getElementById('catalogSearch');
  const geneFilter = document.getElementById('catalogGeneFilter');
  const classFilter = document.getElementById('catalogClassFilter');
  const agreeFilter = document.getElementById('catalogAgreeFilter');
  
  const prevBtn = document.getElementById('catalogPrevBtn');
  const nextBtn = document.getElementById('catalogNextBtn');

  // Search & Filter listeners
  const filterHandler = () => {
    appState.catalogPage = 1;
    applyFilters();
  };

  searchInput.addEventListener('input', filterHandler);
  geneFilter.addEventListener('change', filterHandler);
  classFilter.addEventListener('change', filterHandler);
  agreeFilter.addEventListener('change', filterHandler);

  // Pagination buttons
  prevBtn.addEventListener('click', () => {
    if (appState.catalogPage > 1) {
      appState.catalogPage--;
      renderCatalogTable();
    }
  });

  nextBtn.addEventListener('click', () => {
    const totalPages = Math.ceil(appState.catalogFiltered.length / appState.catalogPageSize);
    if (appState.catalogPage < totalPages) {
      appState.catalogPage++;
      renderCatalogTable();
    }
  });

  // Table sorting headers
  const headers = document.querySelectorAll('table.mutations-table th[data-sort]');
  headers.forEach(h => {
    h.addEventListener('click', () => {
      const field = h.getAttribute('data-sort');
      if (appState.catalogSortField === field) {
        appState.catalogSortOrder = appState.catalogSortOrder === 'asc' ? 'desc' : 'asc';
      } else {
        appState.catalogSortField = field;
        appState.catalogSortOrder = 'asc';
      }
      sortDataset();
      renderCatalogTable();
    });
  });
}

function applyFilters() {
  const query = document.getElementById('catalogSearch').value.toLowerCase().trim();
  const gene = document.getElementById('catalogGeneFilter').value;
  const clinsig = document.getElementById('catalogClassFilter').value;
  const agreement = document.getElementById('catalogAgreeFilter').value;

  appState.catalogFiltered = appState.mutations.filter(m => {
    // 1. Text Search
    const matchText = (
      m.id.includes(query) ||
      m.title.toLowerCase().includes(query) ||
      m.disease.toLowerCase().includes(query) ||
      m.protein_change.toLowerCase().includes(query)
    );

    // 2. Gene filter
    const matchGene = !gene || m.gene === gene;

    // 3. ClinVar Class filter
    const matchClass = !clinsig || m.clinical_significance.toLowerCase().includes(clinsig.toLowerCase());

    // 4. AI Predictor Agreement
    // Run prediction to get classification
    const wtAndPos = parseProteinChange(m.protein_change);
    let matchAgreement = true;
    if (agreement && wtAndPos) {
      const pred = predictMutationImpact(m.gene, wtAndPos.pos, wtAndPos.wt, wtAndPos.mut, appState.genes[m.gene]);
      const clinClass = m.clinical_significance.toLowerCase();
      const predClass = pred.prediction.classification.toLowerCase();
      
      const isClinPath = clinClass.includes('pathogenic');
      const isClinBenign = clinClass.includes('benign');
      
      const isPredPath = predClass.includes('pathogenic');
      const isPredBenign = predClass.includes('benign');

      const isAgree = (isClinPath && isPredPath) || (isClinBenign && isPredBenign) || 
                      (clinClass.includes('uncertain') && predClass.includes('uncertain'));

      matchAgreement = agreement === 'agree' ? isAgree : !isAgree;
    }

    return matchText && matchGene && matchClass && matchAgreement;
  });

  sortDataset();
  renderCatalogTable();
}

function sortDataset() {
  const field = appState.catalogSortField;
  const order = appState.catalogSortOrder;

  appState.catalogFiltered.sort((a, b) => {
    let valA = a[field] || '';
    let valB = b[field] || '';

    // Handle numeric sorting
    if (field === 'position') {
      valA = parseInt(valA) || 0;
      valB = parseInt(valB) || 0;
    }

    if (valA < valB) return order === 'asc' ? -1 : 1;
    if (valA > valB) return order === 'asc' ? 1 : -1;
    return 0;
  });
}

function renderCatalogTable() {
  const tbody = document.getElementById('catalogTableBody');
  if (!tbody) return;

  tbody.innerHTML = '';
  const total = appState.catalogFiltered.length;

  if (total === 0) {
    tbody.innerHTML = '<tr><td colspan="7" style="text-align: center; padding: 30px; color: var(--text-muted);">No variant records match the search criteria.</td></tr>';
    document.getElementById('catalogPageInfo').textContent = 'Showing 0-0 of 0';
    document.getElementById('catalogPrevBtn').disabled = true;
    document.getElementById('catalogNextBtn').disabled = true;
    return;
  }

  const totalPages = Math.ceil(total / appState.catalogPageSize);
  // Boundary check
  if (appState.catalogPage > totalPages) appState.catalogPage = totalPages;
  if (appState.catalogPage < 1) appState.catalogPage = 1;

  const startIdx = (appState.catalogPage - 1) * appState.catalogPageSize;
  const endIdx = Math.min(startIdx + appState.catalogPageSize, total);
  
  const pageData = appState.catalogFiltered.slice(startIdx, endIdx);

  pageData.forEach(m => {
    const wtAndPos = parseProteinChange(m.protein_change);
    let predBadge = '<span class="badge vus">VUS</span>';
    let matchHTML = '<span class="match-indicator match">Agree</span>';

    if (wtAndPos) {
      const pred = predictMutationImpact(m.gene, wtAndPos.pos, wtAndPos.wt, wtAndPos.mut, appState.genes[m.gene]);
      predBadge = `<span class="badge ${pred.prediction.badgeClass}">${pred.prediction.classification}</span>`;
      
      const clinClass = m.clinical_significance.toLowerCase();
      const predClass = pred.prediction.classification.toLowerCase();
      
      const isClinPath = clinClass.includes('pathogenic');
      const isClinBenign = clinClass.includes('benign');
      const isPredPath = predClass.includes('pathogenic');
      const isPredBenign = predClass.includes('benign');

      const isAgree = (isClinPath && isPredPath) || (isClinBenign && isPredBenign) || 
                      (clinClass.includes('uncertain') && predClass.includes('uncertain'));
      
      matchHTML = isAgree 
        ? '<span class="match-indicator match">Agree</span>' 
        : '<span class="match-indicator mismatch">Mismatch</span>';
    }

    const tr = document.createElement('tr');
    tr.style.cursor = 'pointer';
    tr.innerHTML = `
      <td style="font-family: var(--font-mono); font-size: 0.8rem; font-weight: 600;">#${m.id}</td>
      <td style="font-weight: 700; color: #fff;">${m.gene}</td>
      <td style="font-family: var(--font-mono);">${wtAndPos ? wtAndPos.str : m.protein_change.split(',')[0]}</td>
      <td>Chr${m.chromosome}:${m.position}</td>
      <td><span class="badge ${getClassBadge(m.clinical_significance)}">${m.clinical_significance}</span></td>
      <td>${predBadge}</td>
      <td>${matchHTML}</td>
    `;

    // Row click: Load variant directly into Console Predictor and switch tab
    tr.addEventListener('click', () => {
      if (wtAndPos) {
        document.getElementById('predGene').value = m.gene;
        populateHotspots();
        document.getElementById('predWT').value = wtAndPos.wt;
        document.getElementById('predPos').value = wtAndPos.pos;
        document.getElementById('predMut').value = wtAndPos.mut;
        
        // Trigger calculation
        executeConsolePrediction();
        
        // Switch tab to Predictor Console
        const predictorTabBtn = document.querySelector('.tab-btn[data-tab="predictor"]');
        if (predictorTabBtn) {
          predictorTabBtn.click();
        }
      }
    });

    tbody.appendChild(tr);
  });

  // Update pagination info
  document.getElementById('catalogPageInfo').textContent = `Showing ${startIdx + 1}-${endIdx} of ${total}`;
  document.getElementById('catalogPrevBtn').disabled = appState.catalogPage === 1;
  document.getElementById('catalogNextBtn').disabled = appState.catalogPage === totalPages;
}

function getClassBadge(clinsig) {
  const sig = clinsig.toLowerCase();
  if (sig.includes('pathogenic')) return 'pathogenic';
  if (sig.includes('benign')) return 'benign';
  return 'vus';
}

function parseProteinChange(str) {
  if (!str) return null;
  const parts = str.split(',').map(p => p.trim());
  for (let part of parts) {
    const match = part.match(/^([A-Z])(\d+)([A-Z])$/i);
    if (match) {
      return {
        str: part,
        wt: match[1].toUpperCase(),
        pos: parseInt(match[2]),
        mut: match[3].toUpperCase()
      };
    }
  }
  return null;
}

/* =========================================================================
   4. ANALYTICS & DATASET EVALUATION
   ========================================================================= */

function evaluateDataset() {
  let tp = 0, tn = 0, fp = 0, fn = 0;
  const rocPoints = [];
  const evaluatedList = [];

  // Exclude uncertain variants from standard binary classification analytics
  // to avoid skewing ML stats (standard scientific evaluation strategy)
  appState.mutations.forEach(m => {
    const wtAndPos = parseProteinChange(m.protein_change);
    if (!wtAndPos) return;

    const clinClass = m.clinical_significance.toLowerCase();
    
    // Exclude conflicting, uncertain, and other non-binary classifications
    if (clinClass.includes('conflicting') || clinClass.includes('uncertain') || clinClass.includes('not specified')) return;

    const isClinPath = clinClass.includes('pathogenic');
    const isClinBenign = clinClass.includes('benign');

    if (!isClinPath && !isClinBenign) return; // skip VUS for binary classification metrics

    const pred = predictMutationImpact(m.gene, wtAndPos.pos, wtAndPos.wt, wtAndPos.mut, appState.genes[m.gene]);
    const prob = pred.prediction.probability; // Pathogenicity probability [0, 1]

    evaluatedList.push({
      prob: prob,
      label: isClinPath ? 1 : 0 // 1 = pathogenic, 0 = benign
    });

    // Optimized threshold of 0.58 for binary TP/TN/FP/FN metrics
    const isPredPath = prob >= 0.58;

    if (isClinPath && isPredPath) tp++;
    else if (isClinBenign && !isPredPath) tn++;
    else if (isClinBenign && isPredPath) fp++;
    else if (isClinPath && !isPredPath) fn++;
  });

  // Calculate dynamic ROC curve points by sweeping threshold from 0.0 to 1.0
  // Sort evaluated instances by probability
  evaluatedList.sort((a, b) => b.prob - a.prob);

  const totalPositives = evaluatedList.filter(x => x.label === 1).length;
  const totalNegatives = evaluatedList.filter(x => x.label === 0).length;

  // Let's sweep 20 thresholds
  for (let i = 0; i <= 20; i++) {
    const threshold = i / 20;
    let localTP = 0, localFP = 0;
    
    evaluatedList.forEach(item => {
      if (item.prob >= threshold) {
        if (item.label === 1) localTP++;
        else localFP++;
      }
    });

    const tpr = totalPositives > 0 ? (localTP / totalPositives) : 0;
    const fpr = totalNegatives > 0 ? (localFP / totalNegatives) : 0;
    rocPoints.push({ threshold, tpr, fpr });
  }

  // Sort ROC points by FPR ascending
  rocPoints.sort((a, b) => a.fpr - b.fpr);

  const totalEvaluations = tp + tn + fp + fn;
  const accuracy = totalEvaluations > 0 ? ((tp + tn) / totalEvaluations) : 0;
  const sensitivity = (tp + fn) > 0 ? (tp / (tp + fn)) : 0; // TPR
  const specificity = (tn + fp) > 0 ? (tn / (tn + fp)) : 0; // TNR
  const precision = (tp + fp) > 0 ? (tp / (tp + fp)) : 0;
  const f1 = (precision + sensitivity) > 0 ? (2 * precision * sensitivity / (precision + sensitivity)) : 0;

  // Calculate Area Under the Curve (AUC) using trapezoidal rule
  let auc = 0;
  for (let i = 0; i < rocPoints.length - 1; i++) {
    const width = rocPoints[i+1].fpr - rocPoints[i].fpr;
    const avgHeight = (rocPoints[i+1].tpr + rocPoints[i].tpr) / 2;
    auc += width * avgHeight;
  }
  
  // Format AUC nicely
  auc = Math.round(auc * 100) / 100;

  return {
    tp, tn, fp, fn,
    accuracy, sensitivity, specificity, precision, f1, auc,
    rocData: rocPoints
  };
}

function renderAnalyticsHub(metrics) {
  // Scorecard values
  document.getElementById('metricAccuracy').textContent = `${Math.round(metrics.accuracy * 100)}%`;
  document.getElementById('metricSensitivity').textContent = `${Math.round(metrics.sensitivity * 100)}%`;
  document.getElementById('metricSpecificity').textContent = `${Math.round(metrics.specificity * 100)}%`;
  document.getElementById('metricF1').textContent = metrics.f1.toFixed(2);
  document.getElementById('metricAuc').textContent = metrics.auc.toFixed(2);

  // Confusion matrix cells
  document.getElementById('matrixTP').textContent = metrics.tp;
  document.getElementById('matrixTN').textContent = metrics.tn;
  document.getElementById('matrixFP').textContent = metrics.fp;
  document.getElementById('matrixFN').textContent = metrics.fn;
}

/* =========================================================================
   5. PERSONALIZED MEDICINE REPORT GENERATOR
   ========================================================================= */

function registerReportListeners() {
  const patientInput = document.getElementById('reportPatientId');
  const mutationSelect = document.getElementById('reportMutationSelect');
  const genBtn = document.getElementById('genReportBtn');
  const printBtn = document.getElementById('printReportBtn');

  // Populate report mutation dropdown select
  appState.mutations.forEach(m => {
    const opt = document.createElement('option');
    opt.value = m.id;
    opt.textContent = `${m.gene} | ${m.protein_change.split(',')[0]} (${m.clinical_significance})`;
    mutationSelect.appendChild(opt);
  });

  genBtn.addEventListener('click', () => {
    const patientId = patientInput.value.trim() || "N/A";
    const variantId = mutationSelect.value;
    
    if (!variantId) {
      alert("Please select a variant mutation to analyze.");
      return;
    }

    const mutation = appState.mutations.find(m => m.id === variantId);
    if (!mutation) return;

    generateClinicalReport(patientId, mutation);
  });

  printBtn.addEventListener('click', () => {
    window.print();
  });
}

function generateClinicalReport(patientId, mut) {
  const wtAndPos = parseProteinChange(mut.protein_change);
  if (!wtAndPos) {
    alert("Unable to parse coding sequence for this mutation.");
    return;
  }

  const geneData = appState.genes[mut.gene];
  const pred = predictMutationImpact(mut.gene, wtAndPos.pos, wtAndPos.wt, wtAndPos.mut, geneData);

  // Populate report card details
  document.getElementById('repPatientVal').textContent = patientId;
  document.getElementById('repDateVal').textContent = new Date().toLocaleDateString(undefined, {
    year: 'numeric', month: 'long', day: 'numeric'
  });
  document.getElementById('repMutationVal').textContent = `${mut.gene} ${wtAndPos.str}`;
  document.getElementById('repPositionVal').textContent = `Chr${mut.chromosome}:${mut.position} (${mut.ref}>${mut.alt})`;
  document.getElementById('repSpdiVal').textContent = mut.spdi || 'N/A';
  document.getElementById('repIdVal').textContent = `#VCV00${mut.id}`;

  // ClinVar vs AI Prediction comparison
  const callout = document.getElementById('repCallout');
  callout.className = `report-pathogenicity-callout ${pred.prediction.badgeClass}`;
  
  document.getElementById('repCalloutBadge').textContent = pred.prediction.classification;
  document.getElementById('repCalloutText').textContent = `
    ClinVar database records class this variant as [${mut.clinical_significance}]. 
    Our AI prediction models assess a ${Math.round(pred.prediction.probability * 100)}% likelihood of pathogenicity. 
    ${pred.prediction.description}
  `;

  // Molecular properties section
  document.getElementById('repPropWt').textContent = `${resCodeToName(wtAndPos.wt)} (wt): ${wtAndPos.wt} - ${pred.wildType.type}, charge: ${pred.wildType.charge}, volume: ${pred.wildType.volume} Å³, hydropathy: ${pred.wildType.hydropathy}`;
  document.getElementById('repPropMut').textContent = `${resCodeToName(wtAndPos.mut)} (mut): ${wtAndPos.mut} - ${pred.mutant.type}, charge: ${pred.mutant.charge}, volume: ${pred.mutant.volume} Å³, hydropathy: ${pred.mutant.hydropathy}`;
  document.getElementById('repPropGrantham').textContent = `Grantham score is ${pred.grantham.score} (${pred.grantham.category}), indicating a ${getGranthamSeverityText(pred.grantham.score)} biochemical change.`;

  // Gene pathway implications
  document.getElementById('repGeneDesc').textContent = geneData.description;
  
  const pathwaysList = document.getElementById('repGenePathways');
  pathwaysList.innerHTML = '';
  geneData.pathways.forEach(path => {
    const li = document.createElement('li');
    li.textContent = path;
    pathwaysList.appendChild(li);
  });

  // Targeted therapeutics
  const therapeuticsList = document.getElementById('repTherapeutics');
  therapeuticsList.innerHTML = '';
  geneData.therapeutics.forEach(drug => {
    const li = document.createElement('li');
    li.style.marginBottom = '6px';
    li.innerHTML = `<strong>${drug.name} (${drug.status}):</strong> ${drug.mechanism}`;
    therapeuticsList.appendChild(li);
  });

  // Show report card and show print button
  document.getElementById('clinicalReportCard').classList.add('active');
  document.getElementById('printReportBtn').style.display = 'inline-flex';

  // Smooth scroll down to the generated report
  document.getElementById('clinicalReportCard').scrollIntoView({ behavior: 'smooth' });
}

function resCodeToName(code) {
  const aa = getAAByCode(code);
  return aa ? aa.name : code;
}

function getGranthamSeverityText(score) {
  if (score <= 50) return "conservative / low-disruption";
  if (score <= 100) return "moderately-tolerable";
  if (score <= 150) return "moderately-radical / potentially disrupting";
  return "highly-radical / structural disrupting";
}

/* =========================================================================
   6. DYNAMIC BACKGROUND PARTICLES GENERATOR
   ========================================================================= */

function generateBackgroundParticles() {
  const container = document.getElementById('bgParticles');
  if (!container) return;

  const elements = ['A', 'T', 'C', 'G', '🧬', '⬢', '⌬'];
  const particleCount = 35;

  for (let i = 0; i < particleCount; i++) {
    const div = document.createElement('div');
    div.className = 'floating-particle';
    div.textContent = elements[Math.floor(Math.random() * elements.length)];
    
    // Randomize positioning & size
    div.style.left = `${Math.random() * 100}%`;
    div.style.fontSize = `${Math.random() * 1.5 + 0.6}rem`;
    
    // Randomize animation delays and durations
    div.style.animationDelay = `${Math.random() * 15}s`;
    div.style.animationDuration = `${Math.random() * 10 + 12}s`;
    
    // Vary colors slightly between cyan, blue, purple
    const colorChoice = Math.random();
    if (colorChoice < 0.4) {
      div.style.color = 'rgba(0, 242, 254, 0.05)';
      div.style.textShadow = '0 0 8px rgba(0, 242, 254, 0.15)';
    } else if (colorChoice < 0.7) {
      div.style.color = 'rgba(59, 130, 246, 0.05)';
      div.style.textShadow = '0 0 8px rgba(59, 130, 246, 0.15)';
    } else {
      div.style.color = 'rgba(127, 0, 255, 0.04)';
      div.style.textShadow = '0 0 8px rgba(127, 0, 255, 0.1)';
    }

    container.appendChild(div);
  }
}

/* =========================================================================
   7. HELIXAI CHATBOT DIALOGUE CONTROLLER
   ========================================================================= */

function registerChatbotListeners() {
  const trigger = document.getElementById('chatbotTrigger');
  const windowEl = document.getElementById('chatbotWindow');
  const closeBtn = document.getElementById('chatbotClose');
  const input = document.getElementById('chatbotInput');
  const sendBtn = document.getElementById('chatbotSendBtn');
  const body = document.getElementById('chatbotBody');
  const suggestions = document.getElementById('chatbotSuggestions');

  // Toggle chatbot panel
  trigger.addEventListener('click', () => {
    windowEl.classList.toggle('active');
    // Hide notification dot
    const notif = trigger.querySelector('.chatbot-notification');
    if (notif) notif.style.display = 'none';
  });

  closeBtn.addEventListener('click', () => {
    windowEl.classList.remove('active');
  });

  // Message submission handlers
  const handleSend = () => {
    const text = input.value.trim();
    if (text === '') return;

    input.value = '';
    appendMessage(text, 'user');
    
    // Bouncing typing bubble indicator
    const typingBubble = appendTypingIndicator();
    
    setTimeout(() => {
      typingBubble.remove();
      const botResponse = processChatbotMessage(text);
      appendMessage(botResponse.response, 'bot');
      
      // Execute dynamic console action if identified in query
      if (botResponse.action && botResponse.action.type === 'analyze') {
        executeChatbotConsoleTrigger(botResponse.action);
      }
    }, 800 + Math.random() * 400); // realistic typing wait
  };

  sendBtn.addEventListener('click', handleSend);
  input.addEventListener('keydown', (e) => {
    if (e.key === 'Enter') {
      handleSend();
    }
  });

  // Suggestion chips clicks
  suggestions.addEventListener('click', (e) => {
    const btn = e.target.closest('.suggestion-chip');
    if (!btn) return;
    
    input.value = btn.textContent;
    handleSend();
  });

  // Auto-open chatbot after 2.5 seconds on first load to welcome the user
  setTimeout(() => {
    if (!windowEl.classList.contains('active')) {
      windowEl.classList.add('active');
      const notif = trigger.querySelector('.chatbot-notification');
      if (notif) notif.style.display = 'none';
      appendMessage("👋 Welcome! I am **HelixAI**, your genomics advisor. Click any *'Ask HelixAI'* button next to charts or cards, or ask me questions directly, and I will explain them! 🧬", 'bot');
    }
  }, 2500);
}

function appendMessage(text, sender) {
  const body = document.getElementById('chatbotBody');
  if (!body) return;

  const msgDiv = document.createElement('div');
  msgDiv.className = `chat-message ${sender}`;
  
  // Format basic markdown elements: strong text and break lines
  let html = text
    .replace(/\*\*(.*?)\*\*/g, '<strong>$1</strong>')
    .replace(/\*(.*?)\*/g, '<em>$1</em>')
    .replace(/\n/g, '<br>');

  msgDiv.innerHTML = html;
  body.appendChild(msgDiv);
  
  // Scroll to bottom
  body.scrollTop = body.scrollHeight;
}

function appendTypingIndicator() {
  const body = document.getElementById('chatbotBody');
  if (!body) return null;

  const bubble = document.createElement('div');
  bubble.className = 'chat-message bot typing-bubble';
  bubble.innerHTML = `
    <div class="dna-loader" style="height: 20px; gap: 4px;">
      <div class="dna-strand" style="width: 4px; height: 4px; animation-duration: 1s;"></div>
      <div class="dna-strand" style="width: 4px; height: 4px; animation-duration: 1s;"></div>
      <div class="dna-strand" style="width: 4px; height: 4px; animation-duration: 1s;"></div>
    </div>
  `;
  body.appendChild(bubble);
  body.scrollTop = body.scrollHeight;
  return bubble;
}

/**
 * Chatbot Trigger: Commands the frontend interface to load and execute calculations
 */
function executeChatbotConsoleTrigger(action) {
  setTimeout(() => {
    // 1. Shift views
    const predictorTabBtn = document.querySelector('.tab-btn[data-tab="predictor"]');
    if (predictorTabBtn) predictorTabBtn.click();

    // 2. Select gene and trigger hotspots load
    document.getElementById('predGene').value = action.gene;
    populateHotspots();

    // 3. Fill details
    document.getElementById('predWT').value = action.wt;
    document.getElementById('predPos').value = action.pos;
    document.getElementById('predMut').value = action.mut;
    
    // Remove hotspots lock to avoid conflicts
    document.getElementById('predHotspot').value = '';

    // 4. Run calculation
    executeConsolePrediction();
  }, 1000);
}

/**
 * Click handler for 'Ask HelixAI' helper buttons next to charts/cards
 */
function registerHelpBubbleListeners() {
  const bubbles = document.querySelectorAll('.btn-help-bubble');
  bubbles.forEach(b => {
    b.addEventListener('click', (e) => {
      e.stopPropagation(); // prevent parent card click triggers (e.g. in results/catalog)
      const query = b.getAttribute('data-query');
      if (!query) return;

      // 1. Open chatbot window
      const windowEl = document.getElementById('chatbotWindow');
      if (windowEl) {
        windowEl.classList.add('active');
      }

      // 2. Load query into input field and trigger search
      const input = document.getElementById('chatbotInput');
      if (input) {
        input.value = query;
        const sendBtn = document.getElementById('chatbotSendBtn');
        if (sendBtn) {
          sendBtn.click();
        }
      }
      
      // 3. Scroll chatbot window into view if needed
      const trigger = document.getElementById('chatbotTrigger');
      if (trigger) {
        trigger.scrollIntoView({ behavior: 'smooth', block: 'end' });
      }
    });
  });
}
