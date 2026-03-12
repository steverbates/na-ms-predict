"""Simple homolytic bond cleavage."""

from rdkit import Chem
from typing import List, Tuple


def find_cleavable_bonds(mol: Chem.Mol) -> List[int]:
    """
    Find bonds suitable for simple homolytic cleavage.
    
    Focuses on:
    - Single bonds (not aromatic)
    - Non-ring bonds (acyclic)
    - Bonds between heavy atoms
    
    Args:
        mol: RDKit Mol object
        
    Returns:
        List of bond indices
    """
    cleavable = []
    
    for bond in mol.GetBonds():
        if bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        
        if bond.IsInRing():
            continue
        
        if bond.GetIsAromatic():
            continue
        
        begin_atom = bond.GetBeginAtom()
        end_atom = bond.GetEndAtom()
        
        if begin_atom.GetAtomicNum() == 1 or end_atom.GetAtomicNum() == 1:
            continue
        
        cleavable.append(bond.GetIdx())
    
    return cleavable


def apply_homolysis(mol: Chem.Mol, bond_idx: int) -> List[Chem.Mol]:
    """
    Apply homolytic cleavage to a specific bond.
    
    Args:
        mol: RDKit Mol object
        bond_idx: Index of bond to cleave
        
    Returns:
        List of fragment Mol objects
    """
    try:
        frags = Chem.FragmentOnBonds(mol, [bond_idx], addDummies=False)
        
        frag_list = Chem.GetMolFrags(frags, asMols=True, sanitizeFrags=True)
        
        result = []
        for frag in frag_list:
            if frag.GetNumAtoms() > 0:
                try:
                    Chem.SanitizeMol(frag)
                    result.append(frag)
                except:
                    pass
        
        return result
    except Exception:
        return []


def score_bond_strength(mol: Chem.Mol, bond_idx: int) -> float:
    """
    Estimate bond strength (lower score = weaker bond = more likely to cleave).
    
    Approximation based on:
    - Bond type (single < double < triple)
    - Neighboring atom types
    - Resonance stabilization potential
    
    Args:
        mol: RDKit Mol object
        bond_idx: Bond index
        
    Returns:
        Estimated bond strength score (arbitrary units)
    """
    bond = mol.GetBondWithIdx(bond_idx)
    
    base_strength = {
        Chem.BondType.SINGLE: 1.0,
        Chem.BondType.DOUBLE: 2.0,
        Chem.BondType.TRIPLE: 3.0,
        Chem.BondType.AROMATIC: 1.5,
    }.get(bond.GetBondType(), 1.0)
    
    begin_atom = bond.GetBeginAtom()
    end_atom = bond.GetEndAtom()
    
    if begin_atom.GetIsAromatic() or end_atom.GetIsAromatic():
        base_strength *= 1.3
    
    heteroatoms = sum(1 for atom in [begin_atom, end_atom] 
                      if atom.GetAtomicNum() in [7, 8, 16])
    if heteroatoms > 0:
        base_strength *= 0.9
    
    return base_strength
