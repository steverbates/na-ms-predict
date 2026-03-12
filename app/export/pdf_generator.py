"""PDF report generation using ReportLab."""

import io
import base64
from datetime import datetime
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch
from reportlab.lib import colors
from reportlab.platypus import (
    SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, 
    PageBreak, Image
)
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_CENTER, TA_LEFT
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def generate_pdf(data: dict, output_path: str) -> str:
    """
    Generate a comprehensive PDF report of the MS prediction.
    
    Args:
        data: Dictionary containing spectrum data
        output_path: Path where PDF should be saved
        
    Returns:
        Path to generated PDF file
    """
    doc = SimpleDocTemplate(
        output_path,
        pagesize=letter,
        rightMargin=0.5*inch,
        leftMargin=0.5*inch,
        topMargin=0.75*inch,
        bottomMargin=0.5*inch
    )
    
    story = []
    styles = getSampleStyleSheet()
    
    title_style = ParagraphStyle(
        'CustomTitle',
        parent=styles['Heading1'],
        fontSize=18,
        textColor=colors.HexColor('#2c7bb6'),
        spaceAfter=12,
        alignment=TA_CENTER
    )
    
    heading_style = ParagraphStyle(
        'CustomHeading',
        parent=styles['Heading2'],
        fontSize=14,
        textColor=colors.HexColor('#2c7bb6'),
        spaceAfter=10
    )
    
    name = data.get('name', 'Unknown')
    story.append(Paragraph(f"Predicted EI Mass Spectrum", title_style))
    story.append(Paragraph(f"<b>{name}</b>", styles['Heading2']))
    story.append(Spacer(1, 0.2*inch))
    
    date_str = datetime.now().strftime("%Y-%m-%d %H:%M")
    story.append(Paragraph(f"Generated: {date_str}", styles['Normal']))
    story.append(Spacer(1, 0.1*inch))
    
    info_data = [
        ['Formula:', data.get('parent_formula', '—')],
        ['Molecular Weight:', f"{data.get('parent_mass', 0):.2f} Da"],
        ['SMILES:', data.get('smiles', '—')],
    ]
    info_table = Table(info_data, colWidths=[1.5*inch, 5*inch])
    info_table.setStyle(TableStyle([
        ('FONTNAME', (0, 0), (0, -1), 'Helvetica-Bold'),
        ('FONTNAME', (1, 0), (1, -1), 'Helvetica'),
        ('FONTSIZE', (0, 0), (-1, -1), 10),
        ('VALIGN', (0, 0), (-1, -1), 'TOP'),
        ('LEFTPADDING', (0, 0), (-1, -1), 0),
    ]))
    story.append(info_table)
    story.append(Spacer(1, 0.3*inch))
    
    fragments = data.get('fragments', [])
    if fragments:
        fig = create_spectrum_plot(fragments)
        img_buffer = io.BytesIO()
        plt.savefig(img_buffer, format='png', dpi=150, bbox_inches='tight')
        img_buffer.seek(0)
        plt.close(fig)
        
        img = Image(img_buffer, width=6.5*inch, height=3*inch)
        story.append(img)
        story.append(Spacer(1, 0.3*inch))
    
    story.append(Paragraph("Peak Table", heading_style))
    
    table_data = [['#', 'm/z', 'Rel. Abundance', 'Assignment', 'Loss']]
    for idx, frag in enumerate(fragments, 1):
        table_data.append([
            str(idx),
            str(frag.get('nominal_mz', 0)),
            f"{frag.get('abundance', 0):.1f}%",
            frag.get('assignment', '—'),
            frag.get('loss', '—')
        ])
    
    peak_table = Table(table_data, colWidths=[0.4*inch, 0.7*inch, 1.2*inch, 2.5*inch, 1*inch])
    peak_table.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#2c7bb6')),
        ('TEXTCOLOR', (0, 0), (-1, 0), colors.whitesmoke),
        ('ALIGN', (0, 0), (-1, -1), 'LEFT'),
        ('FONTNAME', (0, 0), (-1, 0), 'Helvetica-Bold'),
        ('FONTSIZE', (0, 0), (-1, 0), 10),
        ('BOTTOMPADDING', (0, 0), (-1, 0), 8),
        ('BACKGROUND', (0, 1), (-1, -1), colors.beige),
        ('GRID', (0, 0), (-1, -1), 0.5, colors.grey),
        ('FONTSIZE', (0, 1), (-1, -1), 9),
        ('ROWBACKGROUNDS', (0, 1), (-1, -1), [colors.white, colors.lightgrey]),
    ]))
    story.append(peak_table)
    
    if len(fragments) > 0:
        story.append(PageBreak())
        story.append(Paragraph("Fragment Structures", heading_style))
        story.append(Spacer(1, 0.2*inch))
        
        for idx, frag in enumerate(fragments[:15], 1):
            story.append(Paragraph(
                f"<b>Peak #{idx}: m/z {frag.get('nominal_mz', 0)}</b> — {frag.get('assignment', '—')}",
                styles['Normal']
            ))
            story.append(Spacer(1, 0.1*inch))
            
            svg_str = frag.get('svg', '')
            if svg_str and '<svg' in svg_str.lower():
                try:
                    import cairosvg
                    from io import BytesIO
                    
                    png_buffer = BytesIO()
                    cairosvg.svg2png(bytestring=svg_str.encode('utf-8'), write_to=png_buffer)
                    png_buffer.seek(0)
                    
                    img = Image(png_buffer, width=2.5*inch, height=2*inch)
                    story.append(img)
                except Exception as e:
                    story.append(Paragraph("[Structure image unavailable]", styles['Italic']))
            
            story.append(Spacer(1, 0.3*inch))
            
            if idx % 3 == 0 and idx < len(fragments):
                story.append(PageBreak())
    
    doc.build(story)
    return output_path


def create_spectrum_plot(fragments: list) -> plt.Figure:
    """
    Create a matplotlib bar chart of the mass spectrum.
    
    Args:
        fragments: List of fragment dictionaries
        
    Returns:
        matplotlib Figure object
    """
    fig, ax = plt.subplots(figsize=(10, 4))
    
    mz_values = [f.get('nominal_mz', 0) for f in fragments]
    abundances = [f.get('abundance', 0) for f in fragments]
    
    colors_list = ['#2c7bb6' if f.get('rule') != 'molecular_ion' else '#d7191c' 
                   for f in fragments]
    
    ax.bar(mz_values, abundances, width=1.0, color=colors_list, edgecolor='black', linewidth=0.5)
    
    ax.set_xlabel('m/z', fontsize=12, fontweight='bold')
    ax.set_ylabel('Relative Abundance (%)', fontsize=12, fontweight='bold')
    ax.set_title('Predicted EI Mass Spectrum (70 eV)', fontsize=14, fontweight='bold')
    ax.set_ylim(0, 105)
    ax.grid(axis='y', alpha=0.3, linestyle='--')
    
    max_abundance_frags = sorted(fragments, key=lambda x: x.get('abundance', 0), reverse=True)[:5]
    for frag in max_abundance_frags:
        mz = frag.get('nominal_mz', 0)
        abundance = frag.get('abundance', 0)
        ax.text(mz, abundance + 3, str(mz), ha='center', va='bottom', fontsize=9)
    
    plt.tight_layout()
    return fig
