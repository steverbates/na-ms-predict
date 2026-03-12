"""Molecule property calculation module."""

from dataclasses import dataclass
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors


@dataclass
class MoleculeProperties:
    """Container for calculated molecule properties."""
    
    name: str
    smiles: str
    formula: str
    exact_mass: float
    nominal_mass: int
    degree_of_unsaturation: float
    nitrogen_rule: str
    num_atoms: int
    num_heavy_atoms: int
    num_rings: int


def compute_properties(mol: Chem.Mol, name: str = "Unknown") -> MoleculeProperties:
    """
    Compute molecular properties for a given molecule.
    
    Args:
        mol: RDKit Mol object
        name: Optional name for the molecule
        
    Returns:
        MoleculeProperties dataclass with computed values
    """
    smiles = Chem.MolToSmiles(mol)
    formula = rdMolDescriptors.CalcMolFormula(mol)
    exact_mass = Descriptors.ExactMolWt(mol)
    nominal_mass = int(round(exact_mass))
    
    dou = calculate_degree_of_unsaturation(mol)
    
    nitrogen_rule = determine_nitrogen_rule(mol, nominal_mass)
    
    num_atoms = mol.GetNumAtoms()
    num_heavy_atoms = mol.GetNumHeavyAtoms()
    num_rings = rdMolDescriptors.CalcNumRings(mol)
    
    return MoleculeProperties(
        name=name,
        smiles=smiles,
        formula=formula,
        exact_mass=exact_mass,
        nominal_mass=nominal_mass,
        degree_of_unsaturation=dou,
        nitrogen_rule=nitrogen_rule,
        num_atoms=num_atoms,
        num_heavy_atoms=num_heavy_atoms,
        num_rings=num_rings
    )


def calculate_degree_of_unsaturation(mol: Chem.Mol) -> float:
    """
    Calculate the degree of unsaturation (double bond equivalents).
    
    Formula: DoU = C - H/2 - X/2 + N/2 + 1
    where C = carbons, H = hydrogens, X = halogens, N = nitrogens
    
    Args:
        mol: RDKit Mol object
        
    Returns:
        Degree of unsaturation as a float
    """
    mol_with_h = Chem.AddHs(mol)
    
    num_c = sum(1 for atom in mol_with_h.GetAtoms() if atom.GetAtomicNum() == 6)
    num_h = sum(1 for atom in mol_with_h.GetAtoms() if atom.GetAtomicNum() == 1)
    num_n = sum(1 for atom in mol_with_h.GetAtoms() if atom.GetAtomicNum() == 7)
    num_x = sum(1 for atom in mol_with_h.GetAtoms() 
                if atom.GetAtomicNum() in [9, 17, 35, 53])
    
    dou = num_c - num_h / 2.0 - num_x / 2.0 + num_n / 2.0 + 1
    
    return max(0.0, dou)


def determine_nitrogen_rule(mol: Chem.Mol, nominal_mass: int) -> str:
    """
    Apply the nitrogen rule to determine expected nitrogen count.
    
    The nitrogen rule states:
    - Even molecular mass → 0 or even number of nitrogens
    - Odd molecular mass → odd number of nitrogens
    
    Args:
        mol: RDKit Mol object
        nominal_mass: Nominal (integer) molecular mass
        
    Returns:
        Human-readable nitrogen rule statement
    """
    num_n = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 7)
    
    mass_parity = "Even" if nominal_mass % 2 == 0 else "Odd"
    n_parity = "even" if num_n % 2 == 0 else "odd"
    
    if nominal_mass % 2 == 0:
        return f"{mass_parity} mass: {num_n} N (expected 0 or even N)"
    else:
        return f"{mass_parity} mass: {num_n} N (expected odd N)"
