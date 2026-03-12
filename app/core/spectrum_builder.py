"""Assemble peak list, normalize intensities, add isotope peaks."""

from rdkit import Chem

from app.core.fragment_rules import Fragment
from app.core.structure_renderer import mol_to_svg, mol_to_mol_block
from app.utils.mol_utils import get_formula, get_molecular_weight, get_canonical_smiles, isotope_contributions
from app.api.schemas import Peak


def build_spectrum(mol: Chem.Mol, fragments: list[Fragment]) -> list[Peak]:
    """
    1. Deduplicate fragments by canonical SMILES + charge (already merged in fragmenter)
    2. Add isotope envelope for M⁺ (M+1, M+2 from formula)
    3. Sort by m/z
    4. Assign sequential peak numbers (by m/z order)
    5. Build Peak with SVG + MOL block for each fragment
    """
    if mol is None:
        return []
    parent_formula = get_formula(mol)
    parent_mw = get_molecular_weight(mol)
    m1_frac, m2_frac = isotope_contributions(parent_formula)

    # Build peaks from fragments (dedup again by mz rounded)
    seen_mz: set[float] = set()
    peaks_data: list[tuple[float, float, Fragment | None, str, str | None]] = []  # mz, intensity, fragment, annotation, formula

    for f in fragments:
        mz_round = round(f.mz, 2)
        if mz_round in seen_mz:
            continue
        seen_mz.add(mz_round)
        peaks_data.append((f.mz, f.intensity, f, f.annotation, None))

    # Add M+1, M+2 for molecular ion
    m_peak_int = None
    for i, (mz, intensity, frag, ann, _) in enumerate(peaks_data):
        if frag is not None and abs(mz - parent_mw) < 0.5:
            m_peak_int = intensity
            break
    if m_peak_int is not None and m_peak_int > 0:
        m1_int = m_peak_int * m1_frac
        m2_int = m_peak_int * m2_frac
        if m1_int > 0.5:
            m1_mz = parent_mw + 1.00335  # 13C
            if round(m1_mz, 2) not in seen_mz:
                seen_mz.add(round(m1_mz, 2))
                peaks_data.append((m1_mz, m1_int, None, "M+1 (¹³C)", parent_formula))
        if m2_int > 0.5:
            m2_mz = parent_mw + 2.0067
            if round(m2_mz, 2) not in seen_mz:
                seen_mz.add(round(m2_mz, 2))
                peaks_data.append((m2_mz, m2_int, None, "M+2", parent_formula))

    # Sort by m/z
    peaks_data.sort(key=lambda x: x[0])

    # Normalize to base peak = 100
    intensities = [p[1] for p in peaks_data]
    max_int = max(intensities) if intensities else 1.0
    if max_int <= 0:
        max_int = 1.0

    peaks: list[Peak] = []
    for idx, (mz, intensity, frag, annotation, iso_formula) in enumerate(peaks_data):
        rel_int = 100.0 * intensity / max_int
        peak_num = idx + 1
        if frag is not None and frag.mol is not None:
            frag_smiles = get_canonical_smiles(frag.mol)
            frag_formula = get_formula(frag.mol)
            frag_mw = get_molecular_weight(frag.mol)
            frag_svg = mol_to_svg(frag.mol, width=200, height=150)
            frag_mol_block = mol_to_mol_block(frag.mol)
        else:
            # Isotope peak – use parent mol for 2D/3D display
            frag_smiles = get_canonical_smiles(mol)
            frag_formula = iso_formula or parent_formula
            frag_mw = mz
            frag_svg = mol_to_svg(mol, width=200, height=150)
            frag_mol_block = mol_to_mol_block(mol)
        peaks.append(Peak(
            mz=round(mz, 4),
            relative_intensity=round(rel_int, 2),
            fragment_smiles=frag_smiles,
            fragment_svg_2d=frag_svg,
            fragment_mol_block_3d=frag_mol_block,
            fragment_formula=frag_formula or "",
            fragment_mw=round(frag_mw, 4),
            annotation=annotation,
            peak_number=peak_num,
        ))

    return peaks
