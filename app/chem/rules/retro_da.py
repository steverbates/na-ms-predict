"""Retro-Diels-Alder fragmentation rule."""

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from typing import List, Dict, Optional, Tuple


def find_retro_da_sites(mol: Chem.Mol) -> List[Dict]:
    """
    Find sites suitable for retro-Diels-Alder fragmentation.
    
    Requires a 6-membered ring with one double bond (cyclohexene system).
    
    Args:
        mol: RDKit Mol object
        
    Returns:
        List of dictionaries containing ring information
    """
    sites = []
    
    ring_info = mol.GetRingInfo()
    
    for ring in ring_info.AtomRings():
        if len(ring) != 6:
            continue
        
        is_aromatic = all(mol.GetAtomWithIdx(idx).GetIsAromatic() for idx in ring)
        if is_aromatic:
            continue
        
        double_bonds = 0
        for i, atom_idx in enumerate(ring):
            next_idx = ring[(i + 1) % len(ring)]
            bond = mol.GetBondBetweenAtoms(atom_idx, next_idx)
            if bond and bond.GetBondType() == Chem.BondType.DOUBLE:
                double_bonds += 1
        
        if double_bonds == 1:
            sites.append({
                'ring_atoms': ring,
                'ring_size': 6
            })
    
    return sites


def apply_retro_da(mol: Chem.Mol, site: Dict) -> Tuple[Optional[Chem.Mol], Optional[Chem.Mol]]:
    """
    Apply retro-Diels-Alder fragmentation at a cyclohexene ring.
    
    Products:
    - Diene fragment (4 carbons with conjugated double bonds)
    - Dienophile fragment (alkene or other unsaturated group)
    
    Args:
        mol: RDKit Mol object
        site: Dictionary with ring atom indices
        
    Returns:
        Tuple of (diene_fragment, dienophile_fragment) or (None, None) if failed
    """
    try:
        ring_atoms = site['ring_atoms']
        
        rwmol = Chem.RWMol(mol)
        
        bond1_idx = mol.GetBondBetweenAtoms(ring_atoms[0], ring_atoms[1]).GetIdx()
        bond2_idx = mol.GetBondBetweenAtoms(ring_atoms[3], ring_atoms[4]).GetIdx()
        
        frags = Chem.FragmentOnBonds(rwmol, [bond1_idx, bond2_idx], addDummies=False)
        
        frag_list = Chem.GetMolFrags(frags, asMols=True, sanitizeFrags=True)
        
        if len(frag_list) >= 2:
            return (frag_list[0], frag_list[1])
        
        return (None, None)
    except Exception:
        return (None, None)
