"""API endpoints for parse, predict, export-pdf; oligonucleotide parse/predict/export."""

from fastapi import APIRouter, HTTPException
from fastapi.responses import Response

from app.api.schemas import (
    MoleculeInput,
    MoleculeStructure,
    SpectrumResponse,
    PDFRequest,
    OligoInput,
    OligoStructure,
    OligoPeak,
    OligoSpectrumResponse,
    PDFOligoRequest,
)
from app.core.molecule_parser import parse_molecule
from app.core.structure_renderer import mol_to_svg, mol_to_mol_block
from app.core.fragmenter import fragment_molecule
from app.core.spectrum_builder import build_spectrum
from app.core.pdf_exporter import generate_report, generate_oligo_report
from app.utils.mol_utils import get_formula, get_molecular_weight, get_inchi, get_inchikey, get_canonical_smiles
from app.utils.exceptions import MoleculeParseError, OligoParseError
from app.oligo.parser import parse_sequence
from app.oligo.fragments import compute_oligo_fragments

router = APIRouter()


@router.post("/parse", response_model=MoleculeStructure)
async def parse_molecule_route(body: MoleculeInput):
    """Parse SMILES, SDF, or InChIKey and return 2D SVG + 3D MOL block for confirmation."""
    try:
        mol = parse_molecule(body.format, body.data)
    except MoleculeParseError as e:
        raise HTTPException(status_code=422, detail=str(e))
    svg = mol_to_svg(mol)
    mol_block = mol_to_mol_block(mol)
    formula = get_formula(mol)
    mw = get_molecular_weight(mol)
    inchi = get_inchi(mol)
    inchikey = get_inchikey(mol)
    smiles_canonical = get_canonical_smiles(mol)
    return MoleculeStructure(
        svg_2d=svg,
        mol_block_3d=mol_block,
        formula=formula,
        molecular_weight=round(mw, 4),
        inchi=inchi,
        inchikey=inchikey,
        smiles_canonical=smiles_canonical,
        input_format=body.format,
        input_data=body.data,
    )


@router.post("/predict", response_model=SpectrumResponse)
async def predict_route(body: MoleculeInput):
    """Run full fragmentation pipeline and return spectrum with peaks and fragment structures."""
    try:
        mol = parse_molecule(body.format, body.data)
    except MoleculeParseError as e:
        raise HTTPException(status_code=422, detail=str(e))
    fragments = fragment_molecule(mol)
    peaks = build_spectrum(mol, fragments)
    mol_struct = MoleculeStructure(
        svg_2d=mol_to_svg(mol),
        mol_block_3d=mol_to_mol_block(mol),
        formula=get_formula(mol),
        molecular_weight=round(get_molecular_weight(mol), 4),
        inchi=get_inchi(mol),
        inchikey=get_inchikey(mol),
        smiles_canonical=get_canonical_smiles(mol),
        input_format=body.format,
        input_data=body.data,
    )
    base_peak_mz = 0.0
    if peaks:
        base_peak_mz = max(peaks, key=lambda p: p.relative_intensity).mz
    return SpectrumResponse(
        molecule=mol_struct,
        peaks=peaks,
        base_peak_mz=base_peak_mz,
    )


@router.post("/export-pdf")
async def export_pdf_route(body: PDFRequest):
    """Generate and return PDF report; filename ms_report_{formula}.pdf."""
    pdf_bytes = generate_report(body.spectrum_response, body.molecule_name)
    formula = body.spectrum_response.molecule.formula.replace(" ", "_")
    filename = f"ms_report_{formula}.pdf"
    return Response(
        content=pdf_bytes,
        media_type="application/pdf",
        headers={"Content-Disposition": f'attachment; filename="{filename}"'},
    )


# ----- Oligonucleotide endpoints -----

def _oligo_mods_to_tuples(mods: list):
    return [(m.position, m.code) for m in mods]


@router.post("/parse-oligo", response_model=OligoStructure)
async def parse_oligo_route(body: OligoInput):
    """Parse oligonucleotide sequence and return identity (sequence map, MW, formula)."""
    try:
        mods = _oligo_mods_to_tuples(body.modifications)
        oligo = parse_sequence(body.sequence, body.polymer_type, mods)
    except (ValueError, TypeError) as e:
        raise HTTPException(status_code=422, detail=str(e))
    mods_table = [{"position": p, "code": c} for p, c in oligo.modifications]
    return OligoStructure(
        sequence_5_to_3=oligo.sequence_5_to_3,
        length=oligo.length,
        formula=oligo.formula,
        molecular_weight=oligo.molecular_weight,
        polymer_type="RNA" if oligo.is_rna else "DNA",
        modifications_table=mods_table,
    )


@router.post("/predict-oligo", response_model=OligoSpectrumResponse)
async def predict_oligo_route(body: OligoInput):
    """Run oligonucleotide fragmentation (w and a-B series, z=1) and return spectrum."""
    try:
        mods = _oligo_mods_to_tuples(body.modifications)
        oligo = parse_sequence(body.sequence, body.polymer_type, mods)
    except (ValueError, TypeError) as e:
        raise HTTPException(status_code=422, detail=str(e))
    fragments = compute_oligo_fragments(oligo, max_charge=1)
    mods_table = [{"position": p, "code": c} for p, c in oligo.modifications]
    mol_struct = OligoStructure(
        sequence_5_to_3=oligo.sequence_5_to_3,
        length=oligo.length,
        formula=oligo.formula,
        molecular_weight=oligo.molecular_weight,
        polymer_type="RNA" if oligo.is_rna else "DNA",
        modifications_table=mods_table,
    )
    peaks: list[OligoPeak] = []
    for i, f in enumerate(fragments):
        peaks.append(
            OligoPeak(
                mz=f.mz,
                relative_intensity=f.relative_intensity,
                ion_label=f.annotation,
                ion_series=f.ion_series,
                position=f.position,
                charge=f.charge,
                sequence_covered=f.sequence_covered,
                neutral_mass=f.neutral_mass,
                peak_number=i + 1,
            )
        )
    base_peak_mz = 0.0
    if peaks:
        base_peak_mz = max(peaks, key=lambda p: p.relative_intensity).mz
    return OligoSpectrumResponse(
        molecule=mol_struct,
        peaks=peaks,
        base_peak_mz=base_peak_mz,
    )


@router.post("/export-pdf-oligo")
async def export_pdf_oligo_route(body: PDFOligoRequest):
    """Generate and return PDF report for oligonucleotide (sequence map + tabular fragments)."""
    pdf_bytes = generate_oligo_report(body.spectrum_response, body.molecule_name)
    seq = body.spectrum_response.molecule.sequence_5_to_3[:12].replace(" ", "_")
    filename = f"ms_report_oligo_{seq}.pdf"
    return Response(
        content=pdf_bytes,
        media_type="application/pdf",
        headers={"Content-Disposition": f'attachment; filename="{filename}"'},
    )
