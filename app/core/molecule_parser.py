"""Parse molecules from SMILES, SDF, or InChIKey into RDKit Mol objects."""

from rdkit import Chem
from rdkit.Chem import AllChem

from app.utils.exceptions import MoleculeParseError


def parse_smiles(smiles: str) -> Chem.Mol:
    if not (smiles and smiles.strip()):
        raise MoleculeParseError("Empty SMILES")
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        raise MoleculeParseError(f"Invalid SMILES: {smiles}")
    return mol


def parse_sdf(sdf_block: str) -> Chem.Mol:
    mol = Chem.MolFromMolBlock(sdf_block, sanitize=True)
    if mol is None:
        raise MoleculeParseError("Could not parse SDF block")
    if mol.GetNumAtoms() == 0:
        raise MoleculeParseError("SDF has no atoms")
    return mol


def parse_inchikey(inchikey: str) -> Chem.Mol:
    """Resolve InChIKey via PubChem, return Mol."""
    import pubchempy as pcp
    compounds = pcp.get_compounds(inchikey, "inchikey")
    if not compounds:
        raise MoleculeParseError(f"InChIKey not found in PubChem: {inchikey}")
    smiles = compounds[0].isomeric_smiles or compounds[0].canonical_smiles
    if not smiles:
        raise MoleculeParseError(f"No SMILES for InChIKey: {inchikey}")
    return parse_smiles(smiles)


def parse_molecule(format: str, data: str) -> Chem.Mol:
    parsers = {"smiles": parse_smiles, "sdf": parse_sdf, "inchikey": parse_inchikey}
    if format not in parsers:
        raise MoleculeParseError(f"Unknown format: {format}")
    # Strip for smiles/inchikey; for SDF strip only trailing to preserve MOL block line alignment
    payload = data.strip() if format != "sdf" else (data.rstrip() or data)
    mol = parsers[format](payload)
    
    # IMPORTANT: For SDF input, convert to SMILES and re-parse for consistent 3D generation
    # This fixes bond positioning issues that occur when preserving SDF coordinates
    if format == "sdf":
        try:
            # Get canonical SMILES from the SDF structure
            smiles = Chem.MolToSmiles(mol, canonical=True)
            # Re-parse from SMILES for consistent 3D coordinate generation
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                raise MoleculeParseError("Failed to convert SDF to SMILES")
        except Exception as e:
            raise MoleculeParseError(f"SDF conversion failed: {str(e)}")
    
    # Add hydrogens
    mol = Chem.AddHs(mol)
    
    # Generate 3D coordinates
    if mol.GetNumConformers() == 0:
        # No conformer exists, generate new 3D coordinates
        result = AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
        if result != 0:
            AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())
        AllChem.MMFFOptimizeMolecule(mol, maxIters=200)
    
    return mol
