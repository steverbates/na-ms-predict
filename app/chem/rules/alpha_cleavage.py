"""Alpha-cleavage fragmentation rule implementation."""

from rdkit import Chem
from typing import List, Tuple


def find_alpha_cleavage_sites(mol: Chem.Mol) -> List[Tuple[int, int]]:
    """
    Find bonds eligible for alpha-cleavage fragmentation.
    
    Alpha-cleavage occurs at bonds adjacent to:
    - Heteroatoms (N, O, S)
    - Carbonyl carbons (C=O)
    - Aromatic rings (benzylic positions)
    
    Args:
        mol: RDKit Mol object
        
    Returns:
        List of (heteroatom_idx, bond_idx) tuples
    """
    sites = []
    
    for atom in mol.GetAtoms():
        atom_idx = atom.GetIdx()
        atomic_num = atom.GetAtomicNum()
        
        is_heteroatom = atomic_num in [7, 8, 16]
        
        is_carbonyl = False
        if atomic_num == 6:
            for bond in atom.GetBonds():
                if bond.GetBondType() == Chem.BondType.DOUBLE:
                    other_atom = bond.GetOtherAtom(atom)
                    if other_atom.GetAtomicNum() == 8:
                        is_carbonyl = True
                        break
        
        is_benzylic = False
        if atomic_num == 6 and not atom.GetIsAromatic():
            for neighbor in atom.GetNeighbors():
                if neighbor.GetIsAromatic():
                    is_benzylic = True
                    break
        
        if is_heteroatom or is_carbonyl or is_benzylic:
            for bond in atom.GetBonds():
                bond_idx = bond.GetIdx()
                if not bond.IsInRing() or is_benzylic:
                    sites.append((atom_idx, bond_idx))
    
    return sites


def apply_alpha_cleavage(mol: Chem.Mol, bond_idx: int) -> List[Chem.Mol]:
    """
    Apply alpha-cleavage at a specific bond.
    
    Args:
        mol: RDKit Mol object
        bond_idx: Index of bond to cleave
        
    Returns:
        List of fragment Mol objects (typically 2 fragments)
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
