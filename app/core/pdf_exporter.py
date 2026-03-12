"""ReportLab PDF report generation with improved layout and structure rendering."""

import io
import math
from datetime import datetime

from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch
from reportlab.pdfgen import canvas
from reportlab.lib.utils import ImageReader
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem.Draw import rdMolDraw2D

from app.api.schemas import SpectrumResponse, OligoSpectrumResponse


def _calculate_optimal_bond_width(mol: Chem.Mol) -> int:
    """Calculate optimal bond width based on molecule complexity."""
    if mol is None:
        return 2
    
    num_atoms = mol.GetNumAtoms()
    multiple_bonds = sum(1 for bond in mol.GetBonds() if bond.GetBondTypeAsDouble() > 1.0)
    
    if num_atoms < 20:
        return 2
    elif num_atoms < 40:
        return 1 if multiple_bonds > 3 else 2
    else:
        return 1


def _format_formula_html_style(formula: str) -> list:
    """
    Convert formula to list of (text, is_subscript) tuples for custom rendering.
    Example: C8H10N4O2 -> [('C', False), ('8', True), ('H', False), ('10', True), ...]
    """
    result = []
    i = 0
    while i < len(formula):
        char = formula[i]
        if char.isdigit():
            # Collect all consecutive digits
            num_str = ""
            while i < len(formula) and formula[i].isdigit():
                num_str += formula[i]
                i += 1
            result.append((num_str, True))  # True = subscript
        else:
            result.append((char, False))  # False = normal
            i += 1
    return result


def _draw_formula_with_subscripts(c, formula: str, x: float, y: float, normal_size: int = 11):
    """Draw formula with subscript numbers using font size adjustment."""
    subscript_size = int(normal_size * 0.7)  # 70% of normal size
    parts = _format_formula_html_style(formula)
    
    current_x = x
    for text, is_subscript in parts:
        if is_subscript:
            c.setFont("Helvetica", subscript_size)
            # Draw subscript lower and smaller
            c.drawString(current_x, y - 2, text)
            # Advance x by smaller width
            current_x += c.stringWidth(text, "Helvetica", subscript_size)
        else:
            c.setFont("Helvetica", normal_size)
            c.drawString(current_x, y, text)
            current_x += c.stringWidth(text, "Helvetica", normal_size)


def _mol_to_png_image_reader(mol: Chem.Mol, width: int = 400, height: int = 300):
    """Convert RDKit molecule to HIGH RESOLUTION 2D skeletal PNG with adaptive bond width."""
    if mol is None:
        return None
    try:
        mol_2d = Chem.RemoveHs(mol)
        
        # INCREASE RESOLUTION: 2x scale for sharper rendering
        scale_factor = 2
        high_res_width = width * scale_factor
        high_res_height = height * scale_factor
        
        drawer = rdMolDraw2D.MolDraw2DCairo(high_res_width, high_res_height)
        bond_width = _calculate_optimal_bond_width(mol_2d)
        drawer.drawOptions().bondLineWidth = bond_width * scale_factor  # Scale bond width too
        drawer.drawOptions().addStereoAnnotation = True
        drawer.DrawMolecule(mol_2d)
        drawer.FinishDrawing()
        
        png_data = drawer.GetDrawingText()
        buf = io.BytesIO(png_data)
        return ImageReader(buf)
    except Exception as e:
        print(f"RDKit image generation error: {e}")
        return None


def _smiles_to_png_image_reader(smiles: str, width: int = 400, height: int = 300):
    """Convert SMILES string to PNG image for PDF."""
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        return _mol_to_png_image_reader(mol, width, height)
    except Exception:
        return None


def _draw_spectrum_chart(c, peaks, x_pos, y_pos, chart_width, chart_height):
    """Draw spectrum chart matching in-app version with Plotly-style auto tick generation."""
    if not peaks:
        c.setFont("Helvetica", 10)
        c.drawString(x_pos, y_pos, "No peaks to display")
        return
    
    max_mz = max(p.mz for p in peaks)
    min_mz = min(p.mz for p in peaks)
    mz_range = max_mz - min_mz if max_mz > min_mz else 1
    
    molecular_peak_idx = None
    for i, peak in enumerate(peaks):
        if 'M⁺' in peak.annotation or 'M+' in peak.annotation or 'molecular' in peak.annotation.lower():
            molecular_peak_idx = i
            break
    
    label_zone_y = y_pos + chart_height * 0.85
    effective_chart_height = chart_height * 0.85
    
    # DRAW GRIDLINES FIRST (behind everything)
    c.setStrokeColor(HexColor('#d0d0d0'))
    c.setLineWidth(0.5)
    
    # Generate tick values using Plotly-style auto algorithm
    # Aim for ~10 ticks, use nice round numbers
    def generate_nice_ticks(min_val, max_val, target_ticks=10):
        """Generate nice round tick values similar to Plotly's auto mode."""
        range_val = max_val - min_val
        
        # Calculate rough step size
        rough_step = range_val / (target_ticks - 1)
        
        # Round to nice numbers (1, 2, 5, 10, 20, 50, 100, etc.)
        magnitude = 10 ** int(math.floor(math.log10(rough_step)))
        normalized = rough_step / magnitude
        
        if normalized < 1.5:
            nice_step = 1 * magnitude
        elif normalized < 3:
            nice_step = 2 * magnitude
        elif normalized < 7:
            nice_step = 5 * magnitude
        else:
            nice_step = 10 * magnitude
        
        # Generate ticks
        first_tick = math.ceil(min_val / nice_step) * nice_step
        ticks = []
        current = first_tick
        while current <= max_val:
            ticks.append(current)
            current += nice_step
        
        return ticks
    
    import math
    tick_values = generate_nice_ticks(min_mz, max_mz, target_ticks=10)
    
    # Horizontal gridlines
    for i in range(1, 5):
        y_grid = y_pos + (i * effective_chart_height / 5)
        c.line(x_pos, y_grid, x_pos + chart_width, y_grid)
    
    # Vertical gridlines at tick positions
    for tick_mz in tick_values:
        if mz_range > 0:
            x_grid = x_pos + ((tick_mz - min_mz) / mz_range) * chart_width
            c.line(x_grid, y_pos, x_grid, y_pos + effective_chart_height)
    
    # Draw axes AFTER gridlines (so axes are visible)
    c.setStrokeColor(HexColor('#333333'))
    c.setLineWidth(1)
    c.line(x_pos, y_pos, x_pos + chart_width, y_pos)
    c.line(x_pos, y_pos, x_pos, y_pos + effective_chart_height)
    
    # Y-axis labels (intensity)
    c.setFillColor(HexColor('#666666'))
    c.setFont("Helvetica", 8)
    for i in range(1, 5):
        y_grid = y_pos + (i * effective_chart_height / 5)
        c.drawRightString(x_pos - 5, y_grid - 3, f"{i*20}")
    
    # X-axis labels (m/z values) - using auto-generated ticks
    c.setFont("Helvetica", 8)
    for tick_mz in tick_values:
        if mz_range > 0:
            x_label = x_pos + ((tick_mz - min_mz) / mz_range) * chart_width
        else:
            x_label = x_pos + chart_width / 2
        # Format tick label (remove decimals if integer)
        label_text = f"{int(tick_mz)}" if tick_mz == int(tick_mz) else f"{tick_mz:.1f}"
        c.drawCentredString(x_label, y_pos - 15, label_text)
    
    # Axis titles
    c.setFont("Helvetica-Bold", 10)
    c.drawString(x_pos + chart_width/2 - 10, y_pos - 30, "m/z")
    c.saveState()
    c.translate(x_pos - 45, y_pos + effective_chart_height/2)
    c.rotate(90)
    c.drawString(0, 0, "Relative Intensity (%)")
    c.restoreState()
    
    # Calculate bar positions
    bar_width = min(10, chart_width / len(peaks) * 0.6) if len(peaks) > 0 else 8
    bar_positions = []
    for i, peak in enumerate(peaks):
        if mz_range > 0:
            x = x_pos + ((peak.mz - min_mz) / mz_range) * chart_width
        else:
            x = x_pos + chart_width / 2
        
        bar_height = (peak.relative_intensity / 100) * effective_chart_height
        bar_positions.append((x, bar_height, i, peak))
    
    # Draw bars (AFTER gridlines, so bars are on top)
    for i, (x, bar_height, idx, peak) in enumerate(bar_positions):
        if idx == molecular_peak_idx:
            c.setFillColor(HexColor('#9c27b0'))
            c.setStrokeColor(HexColor('#7b1fa2'))
        else:
            c.setFillColor(HexColor('#2196f3'))
            c.setStrokeColor(HexColor('#1976d2'))
        
        c.setLineWidth(0.5)
        c.rect(x - bar_width/2, y_pos, bar_width, bar_height, fill=1, stroke=1)
    
    # Labels (on top of everything)
    label_positions = []
    min_label_spacing = 12
    
    for i, (x, bar_height, idx, peak) in enumerate(bar_positions):
        # Handle both M⁺ and M+ for molecular ion detection
        is_mol = idx == molecular_peak_idx
        label_text = f"{peak.peak_number} [M+]" if is_mol else str(peak.peak_number)
        label_y = y_pos + min(bar_height + 8, label_zone_y)
        
        for prev_x, prev_y in label_positions:
            if abs(x - prev_x) < min_label_spacing and abs(label_y - prev_y) < 10:
                label_y = prev_y + 12
                break
        
        label_positions.append((x, label_y))
        
        # White background for labels over peaks
        c.setFillColor(HexColor('#ffffff'))
        label_width = len(label_text) * 5
        if bar_height > 20:
            c.rect(x - label_width/2 - 2, label_y - 2, label_width + 4, 10, fill=1, stroke=0)
        
        c.setFillColor(HexColor('#000000'))
        c.setFont("Helvetica", 8)
        c.drawCentredString(x, label_y, label_text)


def generate_report(spectrum_response: SpectrumResponse, molecule_name: str | None = None) -> bytes:
    """
    Generate multi-page PDF with improved layout:
    - Page 1: Molecule summary with centered 2D structure
    - Page 2: Spectrum plot
    - Pages 3+: Fragment details (6-7 per page, two-column layout)
    """
    buf = io.BytesIO()
    c = canvas.Canvas(buf, pagesize=letter)
    w, h = letter
    mol = spectrum_response.molecule
    peaks = spectrum_response.peaks

    # ===== Page 1: Cover / Molecule Summary =====
    c.setFillColor(HexColor('#1976d2'))
    c.rect(0, h - 80, w, 80, fill=1, stroke=0)
    
    c.setFillColor(HexColor('#ffffff'))
    c.setFont("Helvetica-Bold", 20)
    c.drawString(inch, h - inch, "MS-FragPredict Report")
    
    c.setFillColor(HexColor('#ffffff'))
    c.setFont("Helvetica", 11)
    c.drawString(inch, h - 40, "Mass Spectrometry Fragmentation Prediction for Small Molecules")
    
    y = h - 120
    c.setFillColor(HexColor('#000000'))
    c.setFont("Helvetica-Bold", 12)
    if molecule_name:
        c.drawString(inch, y, f"Molecule: {molecule_name}")
        y -= 25
    
    c.setFont("Helvetica", 11)
    
    # Formula with subscripts using custom rendering
    c.drawString(inch, y, "Formula: ")
    _draw_formula_with_subscripts(c, mol.formula, inch + 60, y, 11)
    y -= 20
    
    c.drawString(inch, y, f"Molecular Weight: {mol.molecular_weight:.2f} Da")
    y -= 20
    
    # SMILES with wrapping
    smiles = mol.smiles_canonical
    if len(smiles) > 70:
        c.drawString(inch, y, f"SMILES: {smiles[:70]}")
        y -= 15
        c.drawString(inch + 50, y, smiles[70:140])
    else:
        c.drawString(inch, y, f"SMILES: {smiles}")
    y -= 20
    
    # InChIKey
    if mol.inchikey:
        c.drawString(inch, y, f"InChIKey: {mol.inchikey}")
    else:
        c.drawString(inch, y, "InChIKey: N/A")
    y -= 20
    
    c.setFont("Helvetica", 9)
    c.setFillColor(HexColor('#666666'))
    c.drawString(inch, y, f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    
    # Centered 2D skeletal structure with minimal whitespace
    y -= 15
    
    c.setFillColor(HexColor('#000000'))
    c.setFont("Helvetica-Bold", 11)
    c.drawCentredString(w/2, y, "2D Skeletal Structure")
    y -= 15
    
    # HIGH RESOLUTION image
    img_2d = _smiles_to_png_image_reader(mol.smiles_canonical, 600, 450)  # 600x450 for sharpness
    if img_2d is not None:
        try:
            img_width = 4.5 * inch
            img_height = 3.5 * inch
            x_centered = (w - img_width) / 2
            c.drawImage(img_2d, x_centered, y - img_height, width=img_width, height=img_height, preserveAspectRatio=True)
        except Exception as e:
            c.setFillColor(HexColor('#cc0000'))
            c.setFont("Helvetica", 9)
            c.drawCentredString(w/2, y, f"2D rendering failed: {str(e)[:60]}")
    else:
        c.setFillColor(HexColor('#666666'))
        c.setFont("Helvetica-Oblique", 9)
        c.drawCentredString(w/2, y, "2D structure could not be generated")
    
    c.showPage()

    # ===== Page 2: Spectrum =====
    c.setFillColor(HexColor('#000000'))
    c.setFont("Helvetica-Bold", 16)
    c.drawString(inch, h - inch, "Predicted Mass Spectrum")
    
    spectrum_width = w - 2*inch
    spectrum_height = 3.5 * inch
    _draw_spectrum_chart(c, peaks, inch, h - 5.5*inch, spectrum_width, spectrum_height)
    
    c.showPage()

    # ===== Pages 3+: Fragment Details (6 per page for better spacing) =====
    fragments_per_page = 6  # Reduced from 7 to give more room
    page_num = 0
    
    for page_start in range(0, len(peaks), fragments_per_page):
        page_peaks = peaks[page_start:page_start + fragments_per_page]
        
        # Page header
        y = h - inch
        c.setFillColor(HexColor('#2196f3'))
        c.rect(0, y - 5, w, 30, fill=1, stroke=0)
        
        c.setFillColor(HexColor('#ffffff'))
        c.setFont("Helvetica-Bold", 14)
        c.drawString(inch, y - 20, f"Fragment Details (Page {page_num + 1})")
        
        y = h - 1.5*inch
        
        for i, peak in enumerate(page_peaks):
            if y < 1.5*inch:  # Safety check
                break
            
            # Clean annotation of problematic Unicode characters for PDF compatibility
            annotation_clean = peak.annotation.replace('⁺', '+').replace('•', '*').replace('·', '*')
            
            # Detect molecular ion (handle both Unicode and ASCII plus)
            is_molecular = 'M⁺' in peak.annotation or 'M+' in peak.annotation or 'molecular' in peak.annotation.lower()
            
            # Two-column layout
            left_col_x = inch
            right_col_x = w/2 + 0.25*inch
            
            # Fragment number and m/z
            c.setFillColor(HexColor('#2196f3'))
            c.setFont("Helvetica-Bold", 11)
            label = f"Peak {peak.peak_number}: m/z {peak.mz:.2f}  [M+]" if is_molecular else f"Peak {peak.peak_number}: m/z {peak.mz:.2f}"
            c.drawString(left_col_x, y, label)
            
            y_text = y - 18
            
            # Left column: text info (ENSURE consistent font for each line)
            c.setFillColor(HexColor('#000000'))
            c.setFont("Helvetica", 9)  # Set font before each line
            c.drawString(left_col_x, y_text, f"Intensity: {peak.relative_intensity:.1f}%")
            y_text -= 14
            
            # Formula with subscripts (this changes font internally, so reset after)
            c.setFont("Helvetica", 9)
            c.drawString(left_col_x, y_text, "Formula: ")
            _draw_formula_with_subscripts(c, peak.fragment_formula, left_col_x + 50, y_text, 9)
            y_text -= 14
            
            # MW with consistent font
            c.setFont("Helvetica", 9)  # CRITICAL: Reset font to 9pt
            c.drawString(left_col_x, y_text, f"MW: {peak.fragment_mw:.2f} Da")
            y_text -= 18
            
            c.setFont("Helvetica-Bold", 9)
            c.drawString(left_col_x, y_text, "Mechanism:")
            y_text -= 12
            c.setFont("Helvetica", 8)
            
            # Word wrap annotation (clean special characters for PDF compatibility)
            annotation_clean = peak.annotation.replace('⁺', '+').replace('•', '*').replace('·', '*')
            words = annotation_clean.split()
            line = ""
            max_text_y = y_text  # Track lowest text position
            for word in words:
                if len(line + word) < 40:
                    line += word + " "
                else:
                    c.drawString(left_col_x, y_text, line.strip())
                    y_text -= 11
                    max_text_y = y_text
                    line = word + " "
            if line:
                c.drawString(left_col_x, y_text, line.strip())
                max_text_y = y_text
            
            # Calculate text block height for structure centering
            text_block_height = (y - 18) - max_text_y  # Total text height
            
            # Right column: CENTER structure vertically within same bounds as text
            img = _smiles_to_png_image_reader(peak.fragment_smiles, 400, 300)
            if img is not None:
                try:
                    # Structure dimensions
                    structure_width = 2.0 * inch
                    structure_height = 1.4 * inch  # Reduced for proper fit
                    
                    # Center structure vertically within text block
                    text_top = y - 18
                    text_bottom = max_text_y
                    text_center_y = (text_top + text_bottom) / 2
                    
                    # Structure centered at text center
                    structure_y_bottom = text_center_y - (structure_height / 2)
                    
                    c.drawImage(img, right_col_x, structure_y_bottom, 
                               width=structure_width, height=structure_height, preserveAspectRatio=True)
                except Exception as e:
                    c.setFillColor(HexColor('#666666'))
                    c.setFont("Helvetica-Oblique", 8)
                    c.drawString(right_col_x, y - 20, f"Structure error: {str(e)[:30]}")
            else:
                c.setFillColor(HexColor('#666666'))
                c.setFont("Helvetica-Oblique", 8)
                c.drawString(right_col_x, y - 20, "Structure unavailable")
            
            # Horizontal separator line with proper clearance
            # Use text_bottom as reference for consistent spacing
            y = max_text_y - 20  # 20pt margin below text/structure
            if i < len(page_peaks) - 1:
                c.setStrokeColor(HexColor('#cccccc'))
                c.setLineWidth(1)
                c.line(inch, y, w - inch, y)
                y -= 20  # 20pt margin before next fragment
        
        page_num += 1
        c.showPage()

    c.save()
    buf.seek(0)
    return buf.getvalue()


# ----- Oligonucleotide report -----

def _draw_oligo_spectrum_chart(c, peaks, x_pos, y_pos, chart_width, chart_height):
    """Draw bar chart for oligo fragments (mz, relative_intensity, ion_label)."""
    if not peaks:
        c.setFont("Helvetica", 10)
        c.drawString(x_pos, y_pos, "No peaks to display")
        return
    max_mz = max(p.mz for p in peaks)
    min_mz = min(p.mz for p in peaks)
    mz_range = max_mz - min_mz if max_mz > min_mz else 1
    label_zone_y = y_pos + chart_height * 0.85
    effective_chart_height = chart_height * 0.85

    def generate_nice_ticks(min_val, max_val, target_ticks=10):
        range_val = max_val - min_val
        rough_step = range_val / (target_ticks - 1)
        magnitude = 10 ** int(math.floor(math.log10(rough_step)))
        normalized = rough_step / magnitude
        if normalized < 1.5:
            nice_step = 1 * magnitude
        elif normalized < 3:
            nice_step = 2 * magnitude
        elif normalized < 7:
            nice_step = 5 * magnitude
        else:
            nice_step = 10 * magnitude
        first_tick = math.ceil(min_val / nice_step) * nice_step
        ticks = []
        current = first_tick
        while current <= max_val:
            ticks.append(current)
            current += nice_step
        return ticks

    c.setStrokeColor(HexColor("#d0d0d0"))
    c.setLineWidth(0.5)
    for i in range(1, 5):
        y_grid = y_pos + (i * effective_chart_height / 5)
        c.line(x_pos, y_grid, x_pos + chart_width, y_grid)
    tick_values = generate_nice_ticks(min_mz, max_mz, 10)
    for tick_mz in tick_values:
        if mz_range > 0:
            x_grid = x_pos + ((tick_mz - min_mz) / mz_range) * chart_width
            c.line(x_grid, y_pos, x_grid, y_pos + effective_chart_height)
    c.setStrokeColor(HexColor("#333333"))
    c.setLineWidth(1)
    c.line(x_pos, y_pos, x_pos + chart_width, y_pos)
    c.line(x_pos, y_pos, x_pos, y_pos + effective_chart_height)
    c.setFillColor(HexColor("#666666"))
    c.setFont("Helvetica", 8)
    for i in range(1, 5):
        y_grid = y_pos + (i * effective_chart_height / 5)
        c.drawRightString(x_pos - 5, y_grid - 3, f"{i*20}")
    for tick_mz in tick_values:
        x_label = x_pos + ((tick_mz - min_mz) / mz_range) * chart_width if mz_range > 0 else x_pos + chart_width / 2
        label_text = f"{int(tick_mz)}" if tick_mz == int(tick_mz) else f"{tick_mz:.1f}"
        c.drawCentredString(x_label, y_pos - 15, label_text)
    c.setFont("Helvetica-Bold", 10)
    c.drawString(x_pos + chart_width / 2 - 10, y_pos - 30, "m/z")
    c.saveState()
    c.translate(x_pos - 45, y_pos + effective_chart_height / 2)
    c.rotate(90)
    c.drawString(0, 0, "Relative Intensity (%)")
    c.restoreState()

    bar_width = min(10, chart_width / len(peaks) * 0.6) if peaks else 8
    bar_positions = []
    for i, peak in enumerate(peaks):
        x = x_pos + ((peak.mz - min_mz) / mz_range) * chart_width if mz_range > 0 else x_pos + chart_width / 2
        bar_height = (peak.relative_intensity / 100) * effective_chart_height
        bar_positions.append((x, bar_height, i, peak))
    for x, bar_height, idx, peak in bar_positions:
        c.setFillColor(HexColor("#2196f3"))
        c.setStrokeColor(HexColor("#1976d2"))
        c.setLineWidth(0.5)
        c.rect(x - bar_width / 2, y_pos, bar_width, bar_height, fill=1, stroke=1)
    label_positions = []
    min_label_spacing = 14
    for x, bar_height, idx, peak in bar_positions:
        label_text = peak.ion_label if hasattr(peak, "ion_label") else str(peak.peak_number)
        if len(label_text) > 8:
            label_text = label_text[:7] + "…"
        label_y = y_pos + min(bar_height + 8, label_zone_y)
        for prev_x, prev_y in label_positions:
            if abs(x - prev_x) < min_label_spacing and abs(label_y - prev_y) < 10:
                label_y = prev_y + 12
                break
        label_positions.append((x, label_y))
        c.setFillColor(HexColor("#ffffff"))
        label_width = len(label_text) * 5
        if bar_height > 20:
            c.rect(x - label_width / 2 - 2, label_y - 2, label_width + 4, 10, fill=1, stroke=0)
        c.setFillColor(HexColor("#000000"))
        c.setFont("Helvetica", 7)
        c.drawCentredString(x, label_y, label_text)


def generate_oligo_report(spectrum_response: OligoSpectrumResponse, molecule_name: str | None = None) -> bytes:
    """
    Generate PDF for oligonucleotide: Page 1 identity + sequence map; Page 2 spectrum;
    Pages 3+ tabular fragment output by ion series.
    """
    buf = io.BytesIO()
    c = canvas.Canvas(buf, pagesize=letter)
    w, h = letter
    mol = spectrum_response.molecule
    peaks = spectrum_response.peaks

    # Page 1: Identity + sequence map
    c.setFillColor(HexColor("#1976d2"))
    c.rect(0, h - 80, w, 80, fill=1, stroke=0)
    c.setFillColor(HexColor("#ffffff"))
    c.setFont("Helvetica-Bold", 20)
    c.drawString(inch, h - inch, "MS-FragPredict Report — Oligonucleotide")
    c.setFont("Helvetica", 11)
    c.drawString(inch, h - 40, "Mass Spectrometry Fragmentation Prediction (McLuckey w / a-B ions)")
    y = h - 120
    c.setFillColor(HexColor("#000000"))
    c.setFont("Helvetica-Bold", 12)
    if molecule_name:
        c.drawString(inch, y, f"Oligonucleotide: {molecule_name}")
        y -= 22
    c.setFont("Helvetica", 11)
    c.drawString(inch, y, f"Sequence (5′→3′): {mol.sequence_5_to_3}")
    y -= 18
    c.drawString(inch, y, f"Length: {mol.length} nt  |  Polymer: {mol.polymer_type}")
    y -= 18
    c.drawString(inch, y, "Formula: ")
    _draw_formula_with_subscripts(c, mol.formula, inch + 55, y, 11)
    y -= 18
    c.drawString(inch, y, f"Molecular weight: {mol.molecular_weight:.2f} Da")
    y -= 18
    if mol.modifications_table:
        c.drawString(inch, y, "Modifications: " + ", ".join(f"pos {m['position']}: {m['code']}" for m in mol.modifications_table))
        y -= 18
    c.setFont("Helvetica", 9)
    c.setFillColor(HexColor("#666666"))
    c.drawString(inch, y, f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    y -= 22
    c.setFillColor(HexColor("#000000"))
    c.setFont("Helvetica-Bold", 11)
    c.drawString(inch, y, "Sequence map (5′ → 3′)")
    y -= 14
    c.setFont("Helvetica", 9)
    block_w = min(14, (w - 2 * inch) / max(mol.length, 1))
    for i, base in enumerate(mol.sequence_5_to_3):
        color = {"A": "#4caf50", "G": "#2196f3", "C": "#ff9800", "T": "#f44336", "U": "#f44336"}.get(base.upper(), "#333")
        c.setFillColor(HexColor(color))
        c.rect(inch + i * block_w, y - 12, block_w - 1, 12, fill=1, stroke=1)
        c.setFillColor(HexColor("#000000"))
        c.setFont("Helvetica-Bold", 8)
        c.drawCentredString(inch + (i + 0.5) * block_w - 0.5, y - 9, base)
    c.showPage()

    # Page 2: Spectrum
    c.setFillColor(HexColor("#000000"))
    c.setFont("Helvetica-Bold", 16)
    c.drawString(inch, h - inch, "Predicted MS/MS Spectrum (w and a-B ions, z=1)")
    spectrum_width = w - 2 * inch
    spectrum_height = 3.5 * inch
    _draw_oligo_spectrum_chart(c, peaks, inch, h - 5.5 * inch, spectrum_width, spectrum_height)
    c.showPage()

    # Pages 3+: Fragment tables by ion series
    for series_name, series_label in [("w", "w-ion series (3′ terminus)"), ("a-B", "(a-B)-ion series (5′ terminus, base loss)")]:
        series_peaks = [p for p in peaks if p.ion_series == series_name]
        if not series_peaks:
            continue
        y = h - inch
        c.setFillColor(HexColor("#2196f3"))
        c.rect(0, y - 5, w, 28, fill=1, stroke=0)
        c.setFillColor(HexColor("#ffffff"))
        c.setFont("Helvetica-Bold", 14)
        c.drawString(inch, y - 20, f"Fragment table: {series_label}")
        y = h - 1.4 * inch
        c.setFillColor(HexColor("#000000"))
        c.setFont("Helvetica-Bold", 9)
        c.drawString(inch, y, "Ion")
        c.drawString(inch + 0.6 * inch, y, "Sequence")
        c.drawString(inch + 2.2 * inch, y, "z")
        c.drawString(inch + 2.5 * inch, y, "m/z")
        c.drawString(inch + 3.2 * inch, y, "Int.%")
        c.drawString(inch + 3.6 * inch, y, "Neutral mass")
        y -= 14
        c.setStrokeColor(HexColor("#cccccc"))
        c.setLineWidth(0.5)
        c.line(inch, y, w - inch, y)
        y -= 12
        c.setFont("Helvetica", 9)
        for peak in series_peaks:
            if y < inch + 30:
                c.showPage()
                y = h - inch - 20
            c.drawString(inch, y, peak.ion_label)
            c.drawString(inch + 0.6 * inch, y, (peak.sequence_covered[:12] + "…") if len(peak.sequence_covered) > 12 else peak.sequence_covered)
            c.drawString(inch + 2.2 * inch, y, str(peak.charge))
            c.drawString(inch + 2.5 * inch, y, f"{peak.mz:.2f}")
            c.drawString(inch + 3.2 * inch, y, f"{peak.relative_intensity:.1f}")
            c.drawString(inch + 3.6 * inch, y, f"{peak.neutral_mass:.2f}")
            y -= 14
        c.showPage()

    c.save()
    buf.seek(0)
    return buf.getvalue()
