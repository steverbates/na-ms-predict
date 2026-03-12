"""Helpers: formula, MW, isotope patterns."""

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors


def get_formula(mol: Chem.Mol) -> str:
    """Return molecular formula (e.g. C8H10N4O2)."""
    if mol is None:
        return ""
    return rdMolDescriptors.CalcMolFormula(mol)


def get_molecular_weight(mol: Chem.Mol) -> float:
    """Return average molecular weight."""
    if mol is None:
        return 0.0
    return rdMolDescriptors.CalcExactMolWt(mol)


def get_inchi(mol: Chem.Mol) -> str:
    """Return InChI string."""
    if mol is None:
        return ""
    try:
        return Chem.MolToInchi(mol)
    except Exception:
        return ""


def get_inchikey(mol: Chem.Mol) -> str | None:
    """Return InChIKey string or None if unavailable."""
    if mol is None:
        return None
    try:
        return Chem.MolToInchiKey(mol)
    except Exception:
        return None


def get_canonical_smiles(mol: Chem.Mol) -> str:
    """Return canonical SMILES."""
    if mol is None:
        return ""
    try:
        return Chem.MolToSmiles(mol, canonical=True)
    except Exception:
        return ""


def isotope_contributions(formula: str) -> tuple[float, float]:
    """
    Estimate M+1 and M+2 relative intensities (as fraction of M⁺).
    M+1 ≈ 1.1 * (number of carbons)% of M⁺
    M+2 ≈ 0.006 * C²% + 0.2 * S + 33 * Cl + 97 * Br (simplified)
    Returns (m1_frac, m2_frac) for scaling.
    """
    # Parse simple formula like C8H10N4O2
    n_c = n_s = n_cl = n_br = 0
    import re
    for m in re.finditer(r"([A-Z][a-z]?)(\d*)", formula):
        elem, num = m.group(1), (m.group(2) or "1")
        num = int(num)
        if elem == "C":
            n_c = num
        elif elem == "S":
            n_s = num
        elif elem == "Cl":
            n_cl = num
        elif elem == "Br":
            n_br = num
    m1_frac = 0.011 * n_c  # ~1.1% per C
    m2_frac = 0.00006 * (n_c * n_c) + 0.02 * n_s + 0.33 * n_cl + 0.97 * n_br
    return (m1_frac, m2_frac)
