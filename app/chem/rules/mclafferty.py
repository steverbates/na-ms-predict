"""McLafferty rearrangement fragmentation rule."""

from rdkit import Chem
from typing import List, Dict, Optional, Tuple


def find_mclafferty_sites(mol: Chem.Mol) -> List[Dict]:
    """
    Find sites suitable for McLafferty rearrangement.
    
    McLafferty rearrangement requires:
    - A carbonyl group (C=O)
    - A γ-hydrogen (hydrogen 3 bonds away from carbonyl carbon)
    - Ability to form a 6-membered transition state
    
    Args:
        mol: RDKit Mol object
        
    Returns:
        List of dictionaries containing site information
    """
    sites = []
    
    mol_with_h = Chem.AddHs(mol)
    
    for atom in mol_with_h.GetAtoms():
        if atom.GetAtomicNum() != 6:
            continue
        
        carbonyl_oxygen = None
        for bond in atom.GetBonds():
            if bond.GetBondType() == Chem.BondType.DOUBLE:
                other = bond.GetOtherAtom(atom)
                if other.GetAtomicNum() == 8:
                    carbonyl_oxygen = other
                    break
        
        if carbonyl_oxygen is None:
            continue
        
        carbonyl_c = atom
        
        for alpha_neighbor in carbonyl_c.GetNeighbors():
            if alpha_neighbor.GetIdx() == carbonyl_oxygen.GetIdx():
                continue
            
            for beta_neighbor in alpha_neighbor.GetNeighbors():
                if beta_neighbor.GetIdx() == carbonyl_c.GetIdx():
                    continue
                
                for gamma_neighbor in beta_neighbor.GetNeighbors():
                    if gamma_neighbor.GetIdx() == alpha_neighbor.GetIdx():
                        continue
                    
                    if gamma_neighbor.GetAtomicNum() == 1:
                        sites.append({
                            'carbonyl_c': carbonyl_c.GetIdx(),
                            'carbonyl_o': carbonyl_oxygen.GetIdx(),
                            'alpha': alpha_neighbor.GetIdx(),
                            'beta': beta_neighbor.GetIdx(),
                            'gamma_h': gamma_neighbor.GetIdx()
                        })
    
    return sites


def apply_mclafferty(mol: Chem.Mol, site: Dict) -> Tuple[Optional[Chem.Mol], Optional[Chem.Mol]]:
    """
    Apply McLafferty rearrangement at a specific site.
    
    Products:
    - Enol fragment (contains C=O, gains H)
    - Alkene fragment (neutral, lost from parent)
    
    Args:
        mol: RDKit Mol object
        site: Dictionary with atom indices
        
    Returns:
        Tuple of (enol_fragment, alkene_fragment) or (None, None) if failed
    """
    try:
        rwmol = Chem.RWMol(mol)
        
        beta_idx = site['beta']
        alpha_idx = site['alpha']
        
        bond = mol.GetBondBetweenAtoms(alpha_idx, beta_idx)
        if bond is not None:
            rwmol.RemoveBond(alpha_idx, beta_idx)
        
        frags = Chem.GetMolFrags(rwmol, asMols=True, sanitizeFrags=False)
        
        if len(frags) >= 2:
            try:
                frag1 = Chem.Mol(frags[0])
                frag2 = Chem.Mol(frags[1])
                Chem.SanitizeMol(frag1)
                Chem.SanitizeMol(frag2)
                return (frag1, frag2)
            except:
                pass
        
        return (None, None)
    except Exception:
        return (None, None)
