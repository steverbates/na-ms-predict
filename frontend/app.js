(function () {
  const API = '/api';
  let currentOligo = null;
  let currentSpectrum = null;
  let activePeakIndex = null;

  const inputSequence = document.getElementById('inputSequence');
  const polymerRadios = document.querySelectorAll('input[name="polymer"]');
  const btnParse = document.getElementById('btnParse');
  const btnPredict = document.getElementById('btnPredict');
  const btnPredictFromPreview = document.getElementById('btnPredictFromPreview');
  const previewPanel = document.getElementById('previewPanel');
  const oligoInfo = document.getElementById('oligoInfo');
  const spectrumPanel = document.getElementById('spectrumPanel');
  const spectrumPlot = document.getElementById('spectrumPlot');
  const btnExportPdf = document.getElementById('btnExportPdf');
  const fragmentPanel = document.getElementById('fragmentPanel');
  const peakPlaceholder = document.getElementById('peakPlaceholder');
  const peakDetail = document.getElementById('peakDetail');

  // Sequence map format matching PDF page 1 (colored blocks per base)
  const BASE_COLORS = { A: '#4caf50', G: '#2196f3', C: '#ff9800', T: '#f44336', U: '#f44336', I: '#9e9e9e' };
  function sequenceMapHtml(seq) {
    if (!seq) return '—';
    return seq.split('').map(b => {
      const color = BASE_COLORS[b.toUpperCase()] || '#333';
      return `<span class="seq-block" style="background:${color};color:#000">${b}</span>`;
    }).join('');
  }

  function getPolymer() {
    return document.querySelector('input[name="polymer"]:checked').value;
  }

  function getBody() {
    return {
      sequence: inputSequence.value.trim(),
      polymer_type: getPolymer(),
      modifications: [],
    };
  }

  async function parseOligo() {
    const body = getBody();
    const res = await fetch(`${API}/parse-oligo`, {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify(body),
    });
    if (!res.ok) {
      const err = await res.json().catch(() => ({}));
      throw new Error(err.detail || res.statusText);
    }
    return res.json();
  }

  async function predictOligo() {
    const body = getBody();
    const res = await fetch(`${API}/predict-oligo`, {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify(body),
    });
    if (!res.ok) {
      const err = await res.json().catch(() => ({}));
      throw new Error(err.detail || res.statusText);
    }
    return res.json();
  }

  async function exportPDF(moleculeName) {
    if (!currentSpectrum) return;
    const res = await fetch(`${API}/export-pdf-oligo`, {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({
        molecule_name: moleculeName || null,
        spectrum_response: currentSpectrum,
      }),
    });
    if (!res.ok) throw new Error(res.statusText);
    const blob = await res.blob();
    const disposition = res.headers.get('Content-Disposition');
    const match = disposition && disposition.match(/filename="?([^";]+)"?/);
    const filename = match ? match[1] : 'ms_report_oligo.pdf';
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = filename;
    a.click();
    URL.revokeObjectURL(a.href);
  }

  function renderSpectrum(peaks) {
    const x = peaks.map(p => p.mz);
    const y = peaks.map(p => p.relative_intensity);
    const colors = peaks.map((_, i) =>
      i === activePeakIndex ? '#ff6b35' : '#2196f3'
    );
    const mzRange = Math.max(...x) - Math.min(...x);
    const barWidth = peaks.length > 50 ? Math.max(1, mzRange / peaks.length * 0.5) : 4;

    const barTrace = {
      type: 'bar',
      x,
      y,
      marker: { color: colors, line: { width: 0 } },
      hoverinfo: 'text',
      hovertext: peaks.map(p =>
        `Peak ${p.peak_number}: m/z ${p.mz.toFixed(2)}, ${p.relative_intensity.toFixed(1)}% — ${p.ion_label}`
      ),
      width: barWidth,
    };

    // Invisible scatter over labels so clicking the number selects the peak
    const labelY = peaks.map(p => p.relative_intensity + 5);
    const labelTrace = {
      type: 'scatter',
      mode: 'markers',
      x,
      y: labelY,
      marker: { size: 22, color: 'rgba(0,0,0,0)', line: { width: 0 } },
      hoverinfo: 'skip',
    };

    const annotations = peaks.map((p, i) => ({
      x: p.mz,
      y: p.relative_intensity + 5,
      text: String(p.peak_number),
      showarrow: false,
      font: { size: 11, color: '#e6edf3', family: 'Helvetica, Arial, sans-serif' },
      xanchor: 'center',
      yanchor: 'bottom',
    }));

    const layout = {
      margin: { t: 50, r: 20, b: 50, l: 60 },
      xaxis: {
        title: 'm/z',
        gridcolor: '#30363d',
        showgrid: true,
        tickmode: 'auto',
        nticks: 10,
        gridwidth: 1,
        griddash: 'solid',
        layer: 'below traces',
      },
      yaxis: {
        title: 'Relative Intensity (%)',
        gridcolor: '#30363d',
        showgrid: true,
        range: [0, 115],
        tickmode: 'linear',
        tick0: 0,
        dtick: 20,
        gridwidth: 1,
        layer: 'below traces',
      },
      paper_bgcolor: '#161b22',
      plot_bgcolor: '#161b22',
      font: { color: '#e6edf3', size: 12 },
      showlegend: false,
      dragmode: false,
      annotations,
    };

    const config = { responsive: true, displayModeBar: false };
    Plotly.newPlot(spectrumPlot, [barTrace, labelTrace], layout, config);

    spectrumPlot.on('plotly_click', (data) => {
      if (data.points && data.points[0]) {
        // pointNumber is the peak index (same for bar and label trace)
        showPeakDetail(data.points[0].pointNumber);
      }
    });
  }

  function showPeakDetail(peakIndex) {
    if (!currentSpectrum || !currentSpectrum.peaks[peakIndex]) return;
    activePeakIndex = peakIndex;
    const p = currentSpectrum.peaks[peakIndex];
    peakPlaceholder.hidden = true;
    peakDetail.hidden = false;
    peakDetail.innerHTML = `
      <strong>Peak ${p.peak_number}</strong> m/z = ${p.mz.toFixed(2)}
      ${p.relative_intensity >= 99.9 ? ' (base peak)' : ''} — ${p.relative_intensity.toFixed(1)}%<br>
      <strong>${p.ion_label}</strong> (${p.ion_series})<br>
      <span class="seq-map-label">Sequence (5′→3′):</span><br>
      <div class="seq-map">${sequenceMapHtml(p.sequence_covered)}</div>
      Position: ${p.position + 1} &nbsp; Charge: ${p.charge} &nbsp; Neutral mass: ${p.neutral_mass.toFixed(2)} Da
    `;
    renderSpectrum(currentSpectrum.peaks);
  }

  btnParse.addEventListener('click', async () => {
    const seq = inputSequence.value.trim();
    if (!seq) {
      alert('Please enter a sequence (e.g. ACGTTCGA).');
      return;
    }
    try {
      btnParse.disabled = true;
      currentOligo = await parseOligo();
      previewPanel.hidden = false;
      oligoInfo.innerHTML = `
        <span class="seq-map-label">Sequence (5′→3′):</span><br>
        <div class="seq-map">${sequenceMapHtml(currentOligo.sequence_5_to_3)}</div>
        Length: ${currentOligo.length} nt &nbsp; Type: ${currentOligo.polymer_type}<br>
        Formula: ${currentOligo.formula} &nbsp; MW: ${currentOligo.molecular_weight.toFixed(2)} Da
        ${currentOligo.modifications_table && currentOligo.modifications_table.length ? '<br>Modifications: ' + currentOligo.modifications_table.map(m => m.code + '@' + (m.position + 1)).join(', ') : ''}
      `;
    } catch (e) {
      alert('Parse failed: ' + e.message);
    } finally {
      btnParse.disabled = false;
    }
  });

  async function runPredict() {
    const seq = inputSequence.value.trim();
    if (!seq) {
      alert('Please enter a sequence first.');
      return;
    }
    try {
      btnPredict.disabled = true;
      if (btnPredictFromPreview) btnPredictFromPreview.disabled = true;
      currentSpectrum = await predictOligo();
      currentOligo = currentSpectrum.molecule;
      previewPanel.hidden = false;
      oligoInfo.innerHTML = `
        <span class="seq-map-label">Sequence (5′→3′):</span><br>
        <div class="seq-map">${sequenceMapHtml(currentOligo.sequence_5_to_3)}</div>
        Length: ${currentOligo.length} nt &nbsp; Type: ${currentOligo.polymer_type}<br>
        Formula: ${currentOligo.formula} &nbsp; MW: ${currentOligo.molecular_weight.toFixed(2)} Da
      `;
      spectrumPanel.hidden = false;
      fragmentPanel.hidden = false;
      activePeakIndex = null;
      peakPlaceholder.hidden = false;
      peakDetail.hidden = true;
      renderSpectrum(currentSpectrum.peaks);
    } catch (e) {
      alert('Prediction failed: ' + e.message);
    } finally {
      btnPredict.disabled = false;
      if (btnPredictFromPreview) btnPredictFromPreview.disabled = false;
    }
  }

  btnPredict.addEventListener('click', runPredict);
  if (btnPredictFromPreview) {
    btnPredictFromPreview.addEventListener('click', runPredict);
  }

  btnExportPdf.addEventListener('click', async () => {
    if (!currentSpectrum) {
      alert('Run prediction first.');
      return;
    }
    try {
      const name = prompt('Oligonucleotide name (optional):', '') || undefined;
      await exportPDF(name);
    } catch (e) {
      alert('Export failed: ' + e.message);
    }
  });
})();
