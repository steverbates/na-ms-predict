"""Isotope pattern calculation."""

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from typing import List, Dict


def compute_isotope_envelope(mol: Chem.Mol, base_abundance: float) -> List[Dict]:
    """
    Calculate isotope pattern contributions for a molecule.
    
    Considers:
    - C13: ~1.1% per carbon (M+1)
    - Cl: M+2 at ~33% for one Cl atom
    - Br: M+2 at ~97% for one Br atom  
    - S: M+2 at ~4.2% per sulfur
    
    Args:
        mol: RDKit Mol object
        base_abundance: Base peak abundance (typically 100.0)
        
    Returns:
        List of dictionaries with mz_offset and abundance
    """
    envelope = []
    
    formula = rdMolDescriptors.CalcMolFormula(mol)
    
    num_c = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 6)
    num_cl = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 17)
    num_br = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 35)
    num_s = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 16)
    
    m1_abundance = num_c * 1.1
    if m1_abundance > 0.5:
        envelope.append({
            'mz_offset': 1,
            'abundance': base_abundance * (m1_abundance / 100.0)
        })
    
    m2_abundance = 0.0
    
    if num_cl == 1:
        m2_abundance += 33.0
    elif num_cl == 2:
        m2_abundance += 66.0
    
    if num_br == 1:
        m2_abundance += 97.0
    elif num_br == 2:
        m2_abundance += 194.0
    
    m2_abundance += num_s * 4.2
    
    if m2_abundance > 0.5:
        envelope.append({
            'mz_offset': 2,
            'abundance': base_abundance * (m2_abundance / 100.0)
        })
    
    return envelope
