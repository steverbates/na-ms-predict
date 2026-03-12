"""Fragment stability scoring and Stevenson's Rule implementation."""

from rdkit import Chem
from typing import Tuple


def score_fragment_stability(fragment_mol: Chem.Mol) -> float:
    """
    Score the stability of a fragment cation.
    
    Considers:
    - Carbocation type (tertiary > secondary > primary)
    - Benzylic/allylic resonance stabilization
    - Heteroatom adjacency (inductive stabilization)
    
    Args:
        fragment_mol: RDKit Mol object representing the fragment
        
    Returns:
        Stability score (0.0-1.0, higher = more stable)
    """
    if fragment_mol is None or fragment_mol.GetNumAtoms() == 0:
        return 0.0
    
    score = 0.3
    
    for atom in fragment_mol.GetAtoms():
        if atom.GetFormalCharge() == 1 and atom.GetAtomicNum() == 6:
            num_neighbors = len(atom.GetNeighbors())
            
            if num_neighbors == 3:
                score += 0.3
            elif num_neighbors == 2:
                score += 0.2
            elif num_neighbors == 1:
                score += 0.1
            
            for neighbor in atom.GetNeighbors():
                if neighbor.GetIsAromatic():
                    score += 0.5
                    break
            
            has_double_bond = any(bond.GetBondType() == Chem.BondType.DOUBLE 
                                  for bond in atom.GetBonds())
            if has_double_bond:
                score += 0.4
            
            for neighbor in atom.GetNeighbors():
                if neighbor.GetAtomicNum() in [7, 8, 16]:
                    score += 0.3
                    break
    
    heteroatom_count = sum(1 for atom in fragment_mol.GetAtoms() 
                           if atom.GetAtomicNum() in [7, 8, 16])
    score += heteroatom_count * 0.1
    
    aromatic_atoms = sum(1 for atom in fragment_mol.GetAtoms() if atom.GetIsAromatic())
    if aromatic_atoms >= 6:
        score += 0.2
    
    return min(1.0, score)


def apply_stevensons_rule(frag_a: Chem.Mol, frag_b: Chem.Mol, 
                          parent_mol: Chem.Mol) -> Tuple[Chem.Mol, Chem.Mol]:
    """
    Apply Stevenson's Rule to determine which fragment retains the charge.
    
    Stevenson's Rule: The positive charge goes to the fragment with 
    the lower ionization energy (more stable radical/cation).
    
    Approximation: Fragment with better stabilization (heteroatoms, 
    pi systems, larger conjugated system) gets the charge.
    
    Args:
        frag_a: First fragment
        frag_b: Second fragment
        parent_mol: Parent molecule (for context)
        
    Returns:
        Tuple of (charged_fragment, neutral_fragment)
    """
    score_a = estimate_ionization_energy(frag_a)
    score_b = estimate_ionization_energy(frag_b)
    
    if score_a < score_b:
        return (frag_a, frag_b)
    else:
        return (frag_b, frag_a)


def estimate_ionization_energy(mol: Chem.Mol) -> float:
    """
    Estimate relative ionization energy (lower = easier to ionize).
    
    Factors lowering IE:
    - Presence of heteroatoms (especially N, O)
    - Larger pi systems
    - More alkyl substituents
    
    Args:
        mol: RDKit Mol object
        
    Returns:
        Estimated IE score (arbitrary units, lower = retains charge)
    """
    if mol is None or mol.GetNumAtoms() == 0:
        return 100.0
    
    ie_score = 10.0
    
    heteroatoms = sum(1 for atom in mol.GetAtoms() 
                     if atom.GetAtomicNum() in [7, 8, 16])
    ie_score -= heteroatoms * 0.5
    
    aromatic_atoms = sum(1 for atom in mol.GetAtoms() if atom.GetIsAromatic())
    if aromatic_atoms >= 6:
        ie_score -= 1.0
    
    double_bonds = sum(1 for bond in mol.GetBonds() 
                      if bond.GetBondType() == Chem.BondType.DOUBLE)
    ie_score -= double_bonds * 0.3
    
    num_carbons = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 6)
    ie_score -= num_carbons * 0.05
    
    return max(0.0, ie_score)
