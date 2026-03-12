let spectrumData = null;
let moleculeData = null;
let currentFragmentIndex = -1;

document.addEventListener('DOMContentLoaded', function() {
    const spectrumDataStr = sessionStorage.getItem('spectrumData');
    const moleculeDataStr = sessionStorage.getItem('moleculeData');
    
    if (!spectrumDataStr) {
        alert('No spectrum data found. Redirecting to home.');
        window.location.href = '/';
        return;
    }
    
    spectrumData = JSON.parse(spectrumDataStr);
    moleculeData = JSON.parse(moleculeDataStr);
    
    displayResults();
});

function displayResults() {
    document.getElementById('resultMolName').textContent = moleculeData.name;
    
    initSpectrum(spectrumData.fragments);
    
    populatePeakTable(spectrumData.fragments);
    
    document.getElementById('exportPdfBtn').addEventListener('click', exportPDF);
}

function initSpectrum(fragments) {
    const mzValues = fragments.map(f => f.nominal_mz);
    const abundances = fragments.map(f => f.abundance);
    const colors = fragments.map(f => 
        f.rule === 'molecular_ion' ? '#d7191c' : '#2c7bb6'
    );
    
    const trace = {
        x: mzValues,
        y: abundances,
        type: 'bar',
        marker: {
            color: colors,
            line: {
                color: '#000',
                width: 0.5
            }
        },
        text: mzValues.map(mz => mz.toString()),
        hovertemplate: 
            '<b>m/z:</b> %{x}<br>' +
            '<b>Abundance:</b> %{y:.1f}%<br>' +
            '<extra></extra>',
        customdata: fragments.map((f, i) => i)
    };
    
    const layout = {
        title: {
            text: 'Predicted EI Mass Spectrum (70 eV)',
            font: {size: 16, color: '#2c7bb6'}
        },
        xaxis: {
            title: 'm/z',
            showgrid: false,
            zeroline: false
        },
        yaxis: {
            title: 'Relative Abundance (%)',
            range: [0, 105],
            showgrid: true,
            gridcolor: '#e0e0e0'
        },
        plot_bgcolor: '#ffffff',
        paper_bgcolor: '#f8f9fa',
        margin: {l: 60, r: 30, t: 50, b: 50},
        hovermode: 'closest'
    };
    
    const config = {
        responsive: true,
        displayModeBar: true,
        displaylogo: false,
        modeBarButtonsToRemove: ['lasso2d', 'select2d']
    };
    
    Plotly.newPlot('spectrumPlot', [trace], layout, config);
    
    document.getElementById('spectrumPlot').on('plotly_click', function(data) {
        const point = data.points[0];
        const fragmentIndex = point.customdata;
        onPeakClick(fragmentIndex);
    });
}

function populatePeakTable(fragments) {
    const tbody = document.getElementById('peakTableBody');
    tbody.innerHTML = '';
    
    fragments.forEach((frag, index) => {
        const row = document.createElement('tr');
        row.id = `peak-row-${index}`;
        row.style.cursor = 'pointer';
        
        row.innerHTML = `
            <td>${index + 1}</td>
            <td><strong>${frag.nominal_mz}</strong></td>
            <td>${frag.abundance.toFixed(1)}%</td>
            <td>${frag.assignment}</td>
        `;
        
        row.addEventListener('click', () => onPeakClick(index));
        tbody.appendChild(row);
    });
}

function onPeakClick(fragmentIndex) {
    if (fragmentIndex < 0 || fragmentIndex >= spectrumData.fragments.length) {
        return;
    }
    
    if (currentFragmentIndex >= 0) {
        const prevRow = document.getElementById(`peak-row-${currentFragmentIndex}`);
        if (prevRow) {
            prevRow.classList.remove('peak-row-selected');
        }
    }
    
    currentFragmentIndex = fragmentIndex;
    const currentRow = document.getElementById(`peak-row-${currentFragmentIndex}`);
    if (currentRow) {
        currentRow.classList.add('peak-row-selected');
        currentRow.scrollIntoView({behavior: 'smooth', block: 'nearest'});
    }
    
    const fragment = spectrumData.fragments[fragmentIndex];
    
    document.getElementById('fragmentTitle').textContent = 
        `Selected Peak: m/z = ${fragment.nominal_mz}`;
    document.getElementById('fragmentAssignment').textContent = fragment.assignment;
    document.getElementById('fragmentFormula').textContent = fragment.formula;
    document.getElementById('fragmentLoss').textContent = fragment.loss;
    document.getElementById('fragmentRule').textContent = 
        fragment.rule.replace(/_/g, ' ').replace(/\b\w/g, c => c.toUpperCase());
    
    document.getElementById('fragmentInfo').style.display = 'none';
    document.getElementById('fragmentDisplay').style.display = 'block';
    
    if (fragment.svg) {
        document.getElementById('fragment2d').innerHTML = fragment.svg;
    } else {
        document.getElementById('fragment2d').innerHTML = 
            '<p class="text-muted">Structure unavailable</p>';
    }
    
    if (fragment.sdf_3d) {
        try {
            const viewer = $3Dmol.createViewer('fragment3d', {backgroundColor: 'black'});
            viewer.addModel(fragment.sdf_3d, 'sdf');
            viewer.setStyle({}, {
                stick: {colorscheme: 'Jmol', radius: 0.2},
                sphere: {scale: 0.25, colorscheme: 'Jmol'}
            });
            viewer.zoomTo();
            viewer.render();
        } catch (e) {
            document.getElementById('fragment3d').innerHTML = 
                '<p class="text-white p-3">3D viewer error</p>';
        }
    } else {
        document.getElementById('fragment3d').innerHTML = 
            '<p class="text-white p-3">3D structure unavailable</p>';
    }
}

async function exportPDF() {
    const btn = document.getElementById('exportPdfBtn');
    const originalHtml = btn.innerHTML;
    btn.disabled = true;
    btn.innerHTML = '<span class="spinner-border spinner-border-sm me-2"></span>Generating PDF...';
    
    try {
        const exportData = {
            name: moleculeData.name,
            smiles: moleculeData.smiles,
            parent_formula: spectrumData.parent_formula,
            parent_mass: spectrumData.parent_mass,
            fragments: spectrumData.fragments,
            parent_svg: spectrumData.parent_svg
        };
        
        const response = await fetch('/export_pdf', {
            method: 'POST',
            headers: {'Content-Type': 'application/json'},
            body: JSON.stringify(exportData)
        });
        
        if (!response.ok) {
            throw new Error('PDF export failed');
        }
        
        const blob = await response.blob();
        const url = window.URL.createObjectURL(blob);
        const a = document.createElement('a');
        a.href = url;
        a.download = `ms_fragmentation_${moleculeData.name}.pdf`;
        document.body.appendChild(a);
        a.click();
        document.body.removeChild(a);
        window.URL.revokeObjectURL(url);
        
    } catch (error) {
        alert('PDF export failed: ' + error.message);
    } finally {
        btn.disabled = false;
        btn.innerHTML = originalHtml;
    }
}
