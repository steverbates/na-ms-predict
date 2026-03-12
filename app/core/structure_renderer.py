"""Generate 2D SVG and 3D MOL blocks for molecules and fragments."""

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D


def _calculate_optimal_bond_width(mol: Chem.Mol) -> int:
    """
    Calculate optimal bond width based on molecule complexity.
    Prevents double/triple bonds from bleeding together in large molecules.
    """
    if mol is None:
        return 2
    
    num_atoms = mol.GetNumAtoms()
    num_bonds = mol.GetNumBonds()
    
    # Count multiple bonds
    multiple_bonds = sum(1 for bond in mol.GetBonds() if bond.GetBondTypeAsDouble() > 1.0)
    
    # Adaptive algorithm:
    # - Small molecules (<20 atoms): standard width (2)
    # - Medium molecules (20-40 atoms): slightly thinner (1)
    # - Large molecules (>40 atoms): thin (1)
    # - Extra thin if many multiple bonds in large molecule
    
    if num_atoms < 20:
        return 2
    elif num_atoms < 40:
        return 1 if multiple_bonds > 3 else 2
    else:
        # Large molecules with multiple bonds need extra thin lines
        if multiple_bonds > 5:
            return 1
        else:
            return 1


def mol_to_svg(mol: Chem.Mol, width: int = 300, height: int = 200) -> str:
    """Return SVG string of 2D skeletal structure with adaptive bond width."""
    if mol is None:
        return ""
    mol_2d = Chem.RWMol(mol)
    if mol_2d.GetNumAtoms() == 0:
        return ""
    mol_2d = Chem.RemoveHs(mol_2d)
    AllChem.Compute2DCoords(mol_2d)
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    
    # Apply adaptive bond width
    bond_width = _calculate_optimal_bond_width(mol_2d)
    drawer.drawOptions().bondLineWidth = bond_width
    drawer.drawOptions().addStereoAnnotation = True
    
    drawer.DrawMolecule(mol_2d)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def mol_to_mol_block(mol: Chem.Mol) -> str:
    """Return MOL block string (V2000) for 3Dmol.js."""
    if mol is None:
        return ""
    if mol.GetNumConformers() == 0:
        mol = Chem.RWMol(mol)
        Chem.AddHs(mol)
        result = AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
        if result != 0:
            AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())
        AllChem.MMFFOptimizeMolecule(mol, maxIters=200)
    return Chem.MolToMolBlock(mol)
