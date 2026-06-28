/**
 * Charts and Data Visualization Module
 * Integrates with Chart.js to render mutation breakdowns, property comparisons, and ML performance metrics.
 */

let overviewDoughnutChart = null;
let overviewBarChart = null;
let predictorRadarChart = null;
let analyticsRocChart = null;

/**
 * Destroys a chart instance if it exists to avoid canvas recycling errors
 */
function safeDestroy(chart) {
  if (chart) {
    chart.destroy();
  }
}

/**
 * Initialize charts on the Dashboard Overview tab
 */
export function initOverviewCharts(mutations) {
  // 1. Pathogenicity Distribution
  const pathCount = {
    "Pathogenic / Likely Pathogenic": 0,
    "Benign / Likely Benign": 0,
    "VUS": 0
  };

  mutations.forEach(m => {
    const sig = m.clinical_significance.toLowerCase();
    if (sig.includes("pathogenic")) {
      pathCount["Pathogenic / Likely Pathogenic"]++;
    } else if (sig.includes("benign")) {
      pathCount["Benign / Likely Benign"]++;
    } else {
      pathCount["VUS"]++;
    }
  });

  const doughnutCtx = document.getElementById("overviewDoughnut")?.getContext("2d");
  if (doughnutCtx) {
    safeDestroy(overviewDoughnutChart);
    overviewDoughnutChart = new Chart(doughnutCtx, {
      type: 'doughnut',
      data: {
        labels: Object.keys(pathCount),
        datasets: [{
          data: Object.values(pathCount),
          backgroundColor: [
            'rgba(244, 63, 94, 0.75)', // Pathogenic
            'rgba(16, 185, 129, 0.75)', // Benign
            'rgba(245, 158, 11, 0.75)'  // VUS
          ],
          borderColor: [
            '#f43f5e',
            '#10b981',
            '#f59e0b'
          ],
          borderWidth: 1.5,
          hoverOffset: 10
        }]
      },
      options: {
        responsive: true,
        maintainAspectRatio: false,
        plugins: {
          legend: {
            position: 'bottom',
            labels: {
              color: '#94a3b8',
              font: { family: 'Inter', size: 11 }
            }
          }
        },
        cutout: '70%'
      }
    });
  }

  // 2. Gene breakdown
  const geneBreakdown = {
    "TP53": { pathogenic: 0, benign: 0, vus: 0 },
    "BRCA1": { pathogenic: 0, benign: 0, vus: 0 },
    "CFTR": { pathogenic: 0, benign: 0, vus: 0 }
  };

  mutations.forEach(m => {
    const g = m.gene;
    const sig = m.clinical_significance.toLowerCase();
    if (geneBreakdown[g]) {
      if (sig.includes("pathogenic")) geneBreakdown[g].pathogenic++;
      else if (sig.includes("benign")) geneBreakdown[g].benign++;
      else geneBreakdown[g].vus++;
    }
  });

  const barCtx = document.getElementById("overviewGeneBar")?.getContext("2d");
  if (barCtx) {
    safeDestroy(overviewBarChart);
    overviewBarChart = new Chart(barCtx, {
      type: 'bar',
      data: {
        labels: Object.keys(geneBreakdown),
        datasets: [
          {
            label: 'Pathogenic',
            data: Object.keys(geneBreakdown).map(k => geneBreakdown[k].pathogenic),
            backgroundColor: 'rgba(244, 63, 94, 0.75)',
            borderColor: '#f43f5e',
            borderWidth: 1
          },
          {
            label: 'Benign',
            data: Object.keys(geneBreakdown).map(k => geneBreakdown[k].benign),
            backgroundColor: 'rgba(16, 185, 129, 0.75)',
            borderColor: '#10b981',
            borderWidth: 1
          },
          {
            label: 'VUS',
            data: Object.keys(geneBreakdown).map(k => geneBreakdown[k].vus),
            backgroundColor: 'rgba(245, 158, 11, 0.75)',
            borderColor: '#f59e0b',
            borderWidth: 1
          }
        ]
      },
      options: {
        responsive: true,
        maintainAspectRatio: false,
        scales: {
          x: {
            stacked: true,
            grid: { display: false },
            ticks: { color: '#94a3b8' }
          },
          y: {
            stacked: true,
            grid: { color: 'rgba(255, 255, 255, 0.05)' },
            ticks: { color: '#94a3b8' }
          }
        },
        plugins: {
          legend: {
            position: 'bottom',
            labels: {
              color: '#94a3b8',
              font: { family: 'Inter', size: 11 }
            }
          }
        }
      }
    });
  }
}

/**
 * Initialize Radar chart comparing wild-type and mutant amino acid properties
 */
export function initPredictorRadar(wtAA, mutAA) {
  const radarCtx = document.getElementById("predictorRadar")?.getContext("2d");
  if (!radarCtx) return;

  // Normalize properties to 0-10 scale for plotting
  // Polarity: range 4.9 to 13.0 -> normalize
  const normPolarity = val => ((val - 4.9) / 8.1) * 10;
  // Volume: range 3 to 170 -> normalize
  const normVolume = val => ((val - 3) / 167) * 10;
  // Hydropathy: range -4.5 to +4.5 -> normalize
  const normHydro = val => ((val + 4.5) / 9.0) * 10;
  // Charge: range -1 to +1 -> normalize
  const normCharge = val => ((val + 1) / 2) * 10;
  // Composition ratio: range 0 to 0.33 -> normalize
  const normComp = val => (val / 0.33) * 10;

  const datasetWT = [
    normPolarity(wtAA.polarity),
    normVolume(wtAA.volume),
    normHydro(wtAA.hydropathy),
    normCharge(wtAA.charge),
    normComp(wtAA.composition)
  ];

  const datasetMut = [
    normPolarity(mutAA.polarity),
    normVolume(mutAA.volume),
    normHydro(mutAA.hydropathy),
    normCharge(mutAA.charge),
    normComp(mutAA.composition)
  ];

  safeDestroy(predictorRadarChart);
  predictorRadarChart = new Chart(radarCtx, {
    type: 'radar',
    data: {
      labels: ['Polarity', 'Molecular Volume', 'Hydropathy', 'Electrostatic Charge', 'Atomic Composition'],
      datasets: [
        {
          label: `Wild Type (${wtAA.name})`,
          data: datasetWT,
          fill: true,
          backgroundColor: 'rgba(6, 182, 212, 0.2)',
          borderColor: '#06b6d4',
          pointBackgroundColor: '#06b6d4',
          pointBorderColor: '#fff',
          pointHoverBackgroundColor: '#fff',
          pointHoverBorderColor: '#06b6d4'
        },
        {
          label: `Mutant (${mutAA.name})`,
          data: datasetMut,
          fill: true,
          backgroundColor: 'rgba(244, 63, 94, 0.2)',
          borderColor: '#f43f5e',
          pointBackgroundColor: '#f43f5e',
          pointBorderColor: '#fff',
          pointHoverBackgroundColor: '#fff',
          pointHoverBorderColor: '#f43f5e'
        }
      ]
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      scales: {
        r: {
          angleLines: { color: 'rgba(255, 255, 255, 0.08)' },
          grid: { color: 'rgba(255, 255, 255, 0.08)' },
          pointLabels: {
            color: '#94a3b8',
            font: { family: 'Inter', size: 10 }
          },
          ticks: {
            display: false,
            stepSize: 2
          },
          suggestedMin: 0,
          suggestedMax: 10
        }
      },
      plugins: {
        legend: {
          labels: {
            color: '#f8fafc',
            font: { family: 'Inter', size: 11 }
          }
        }
      }
    }
  });
}

/**
 * Initialize ROC Curve Chart on the Analytics Tab
 */
export function initRocCurve(rocData) {
  const rocCtx = document.getElementById("analyticsRoc")?.getContext("2d");
  if (!rocCtx) return;

  // Format ROC data for Chart.js scatter/line
  const chartPoints = rocData.map(pt => ({ x: pt.fpr, y: pt.tpr }));
  
  // Ensure endpoints (0,0) and (1,1) are locked
  if (chartPoints[0].x !== 0 || chartPoints[0].y !== 0) {
    chartPoints.unshift({ x: 0, y: 0 });
  }
  if (chartPoints[chartPoints.length - 1].x !== 1 || chartPoints[chartPoints.length - 1].y !== 1) {
    chartPoints.push({ x: 1, y: 1 });
  }

  safeDestroy(analyticsRocChart);
  analyticsRocChart = new Chart(rocCtx, {
    type: 'line',
    data: {
      datasets: [
        {
          label: 'AI Predictor Classifier',
          data: chartPoints,
          borderColor: '#06b6d4',
          borderWidth: 3,
          fill: false,
          tension: 0.1,
          pointRadius: 2,
          showLine: true
        },
        {
          label: 'Random Guess (AUC = 0.50)',
          data: [{x: 0, y: 0}, {x: 1, y: 1}],
          borderColor: 'rgba(255, 255, 255, 0.15)',
          borderWidth: 1.5,
          borderDash: [5, 5],
          fill: false,
          pointRadius: 0,
          showLine: true
        }
      ]
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      scales: {
        x: {
          type: 'linear',
          position: 'bottom',
          min: 0,
          max: 1,
          title: {
            display: true,
            text: 'False Positive Rate (1 - Specificity)',
            color: '#94a3b8',
            font: { family: 'Inter', size: 11 }
          },
          grid: { color: 'rgba(255, 255, 255, 0.05)' },
          ticks: { color: '#94a3b8' }
        },
        y: {
          min: 0,
          max: 1,
          title: {
            display: true,
            text: 'True Positive Rate (Sensitivity)',
            color: '#94a3b8',
            font: { family: 'Inter', size: 11 }
          },
          grid: { color: 'rgba(255, 255, 255, 0.05)' },
          ticks: { color: '#94a3b8' }
        }
      },
      plugins: {
        legend: {
          position: 'bottom',
          labels: {
            color: '#94a3b8',
            font: { family: 'Inter', size: 11 }
          }
        }
      }
    }
  });
}
