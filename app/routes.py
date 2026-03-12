"""Flask route handlers."""

import os
import tempfile
from flask import current_app as app, render_template, request, jsonify, send_file
from werkzeug.utils import secure_filename

from app.chem import (
    parse_smiles, parse_smi_file, parse_xyz_file,
    compute_properties, predict_spectrum,
    mol_to_svg, mol_to_3d_sdf
)
from app.exceptions import MoleculeParseError, FragmentationError, StructureGenerationError
from app.export.pdf_generator import generate_pdf


@app.route("/", methods=["GET"])
def index():
    """Render the main input page."""
    return render_template("index.html")


@app.route("/results", methods=["GET"])
def results():
    """Render the results page."""
    return render_template("results.html")


@app.route("/parse", methods=["POST"])
def parse_molecule():
    """
    Parse a molecule from SMILES string or uploaded file.
    
    Returns JSON with molecule properties and structures.
    """
    try:
        mol = None
        name = "Unknown"
        
        if 'smiles' in request.json:
            smiles = request.json.get('smiles', '').strip()
            name = request.json.get('name', 'Unknown')
            
            if not smiles:
                return jsonify({
                    'success': False,
                    'error': 'SMILES string is empty'
                })
            
            mol = parse_smiles(smiles)
        
        elif 'file' in request.files:
            file = request.files['file']
            if file.filename == '':
                return jsonify({
                    'success': False,
                    'error': 'No file selected'
                })
            
            filename = secure_filename(file.filename)
            name = os.path.splitext(filename)[0]
            
            with tempfile.NamedTemporaryFile(mode='wb', delete=False, 
                                            suffix=os.path.splitext(filename)[1]) as tmp:
                file.save(tmp.name)
                tmp_path = tmp.name
            
            try:
                if filename.endswith('.smi') or filename.endswith('.smiles'):
                    mol = parse_smi_file(tmp_path)
                elif filename.endswith('.xyz'):
                    mol = parse_xyz_file(tmp_path)
                else:
                    return jsonify({
                        'success': False,
                        'error': 'Unsupported file format. Use .smi or .xyz'
                    })
            finally:
                if os.path.exists(tmp_path):
                    os.unlink(tmp_path)
        
        else:
            return jsonify({
                'success': False,
                'error': 'No SMILES or file provided'
            })
        
        if mol is None:
            return jsonify({
                'success': False,
                'error': 'Failed to parse molecule'
            })
        
        props = compute_properties(mol, name)
        
        if props.exact_mass > 2000:
            return jsonify({
                'success': False,
                'error': 'Molecule too large (MW > 2000 Da)'
            })
        
        svg_2d = mol_to_svg(mol)
        sdf_3d = mol_to_3d_sdf(mol)
        
        return jsonify({
            'success': True,
            'name': name,
            'smiles': props.smiles,
            'formula': props.formula,
            'exact_mass': props.exact_mass,
            'nominal_mass': props.nominal_mass,
            'svg_2d': svg_2d,
            'sdf_3d': sdf_3d,
            'degree_of_unsat': props.degree_of_unsaturation,
            'nitrogen_rule': props.nitrogen_rule,
            'num_atoms': props.num_atoms,
            'num_rings': props.num_rings
        })
        
    except MoleculeParseError as e:
        return jsonify({
            'success': False,
            'error': str(e)
        })
    except StructureGenerationError as e:
        return jsonify({
            'success': False,
            'error': f"Structure generation failed: {str(e)}"
        })
    except Exception as e:
        return jsonify({
            'success': False,
            'error': f"Unexpected error: {str(e)}"
        })


@app.route("/predict", methods=["POST"])
def predict():
    """
    Predict mass spectrum fragmentation.
    
    Returns JSON with predicted fragments.
    """
    try:
        data = request.json
        smiles = data.get('smiles', '').strip()
        name = data.get('name', 'Unknown')
        
        if not smiles:
            return jsonify({
                'success': False,
                'error': 'SMILES string is required'
            })
        
        mol = parse_smiles(smiles)
        
        result = predict_spectrum(mol, name)
        
        parent_svg = mol_to_svg(mol, width=500, height=400)
        parent_sdf = mol_to_3d_sdf(mol)
        
        fragments_json = []
        for frag in result.fragments:
            fragments_json.append({
                'mz': frag.mz,
                'nominal_mz': frag.nominal_mz,
                'abundance': round(frag.relative_abundance, 1),
                'formula': frag.formula,
                'assignment': frag.assignment,
                'loss': frag.loss_from_parent,
                'rule': frag.fragmentation_rule,
                'svg': frag.svg,
                'sdf_3d': frag.sdf_3d
            })
        
        return jsonify({
            'success': True,
            'parent_svg': parent_svg,
            'parent_sdf': parent_sdf,
            'parent_formula': result.parent_properties.formula,
            'parent_mass': result.parent_properties.exact_mass,
            'fragments': fragments_json,
            'base_peak_mz': result.base_peak.nominal_mz
        })
        
    except MoleculeParseError as e:
        return jsonify({
            'success': False,
            'error': str(e)
        })
    except FragmentationError as e:
        return jsonify({
            'success': False,
            'error': str(e)
        })
    except Exception as e:
        return jsonify({
            'success': False,
            'error': f"Prediction failed: {str(e)}"
        })


@app.route("/export_pdf", methods=["POST"])
def export_pdf():
    """
    Export spectrum results as PDF.
    
    Returns PDF file for download.
    """
    try:
        data = request.json
        
        with tempfile.NamedTemporaryFile(mode='wb', delete=False, suffix='.pdf') as tmp:
            pdf_path = tmp.name
        
        generate_pdf(data, pdf_path)
        
        name = data.get('name', 'molecule')
        filename = f"ms_fragmentation_{name}.pdf"
        
        return send_file(
            pdf_path,
            mimetype='application/pdf',
            as_attachment=True,
            download_name=filename
        )
        
    except Exception as e:
        return jsonify({
            'success': False,
            'error': f"PDF export failed: {str(e)}"
        }), 500
