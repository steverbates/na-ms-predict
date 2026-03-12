"""SMILES and XYZ file parsing module."""

import os
from rdkit import Chem
from app.exceptions import MoleculeParseError


def parse_smiles(smiles: str) -> Chem.Mol:
    """
    Parse a SMILES string and return a sanitized RDKit Mol object.
    
    Args:
        smiles: SMILES string representation of a molecule
        
    Returns:
        Sanitized RDKit Mol object
        
    Raises:
        MoleculeParseError: If SMILES is invalid or cannot be sanitized
    """
    if not smiles or not smiles.strip():
        raise MoleculeParseError("SMILES string is empty")
    
    smiles = smiles.strip()
    smiles = smiles.split()[0] if ' ' in smiles else smiles
    
    if smiles.startswith('#'):
        raise MoleculeParseError("SMILES string is a comment")
    
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise MoleculeParseError(f"Invalid SMILES: {smiles}")
    
    return validate_mol(mol)


def parse_smi_file(filepath: str) -> Chem.Mol:
    """
    Parse a .smi file and return the first valid molecule.
    
    Args:
        filepath: Path to .smi file
        
    Returns:
        Sanitized RDKit Mol object
        
    Raises:
        FileNotFoundError: If file does not exist
        MoleculeParseError: If file is invalid or molecule cannot be parsed
        ValueError: If file is too large
    """
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"File not found: {filepath}")
    
    file_size = os.path.getsize(filepath)
    if file_size > 1024 * 1024:
        raise ValueError("File too large (max 1 MB)")
    
    if file_size == 0:
        raise MoleculeParseError("File is empty")
    
    with open(filepath, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith('#'):
                return parse_smiles(line.split()[0])
    
    raise MoleculeParseError("No valid SMILES found in file")


def parse_xyz_file(filepath: str) -> Chem.Mol:
    """
    Parse an XYZ file using openbabel and return an RDKit Mol object.
    
    Args:
        filepath: Path to .xyz file
        
    Returns:
        Sanitized RDKit Mol object
        
    Raises:
        FileNotFoundError: If file does not exist
        MoleculeParseError: If conversion fails
        ValueError: If file is too large
    """
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"File not found: {filepath}")
    
    file_size = os.path.getsize(filepath)
    if file_size > 1024 * 1024:
        raise ValueError("File too large (max 1 MB)")
    
    if file_size == 0:
        raise MoleculeParseError("File is empty")
    
    try:
        from openbabel import pybel
    except ImportError:
        raise MoleculeParseError(
            "openbabel not available. Install with: pip install openbabel-wheel"
        )
    
    try:
        mol_ob = next(pybel.readfile("xyz", filepath))
        smiles = mol_ob.write("smi").strip().split()[0]
        return parse_smiles(smiles)
    except StopIteration:
        raise MoleculeParseError("No molecule found in XYZ file")
    except Exception as e:
        raise MoleculeParseError(f"Failed to parse XYZ file: {str(e)}")


def validate_mol(mol: Chem.Mol) -> Chem.Mol:
    """
    Validate and sanitize an RDKit Mol object.
    
    Args:
        mol: RDKit Mol object
        
    Returns:
        Sanitized Mol object
        
    Raises:
        MoleculeParseError: If sanitization fails or molecule is invalid
    """
    if mol is None:
        raise MoleculeParseError("Molecule is None")
    
    try:
        Chem.SanitizeMol(mol)
    except Exception as e:
        raise MoleculeParseError(f"Molecule sanitization failed: {str(e)}")
    
    if mol.GetNumAtoms() == 0:
        raise MoleculeParseError("Molecule has no atoms")
    
    num_heavy_atoms = mol.GetNumHeavyAtoms()
    if num_heavy_atoms == 0:
        raise MoleculeParseError("Molecule has no heavy atoms")
    
    return mol
