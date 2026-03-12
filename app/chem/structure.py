"""2D and 3D molecular structure generation."""

import io
from rdkit import Chem
from rdkit.Chem import AllChem, Draw
from app.exceptions import StructureGenerationError


def mol_to_svg(mol: Chem.Mol, width: int = 400, height: int = 300) -> str:
    """
    Generate a 2D SVG representation of a molecule.
    
    Args:
        mol: RDKit Mol object
        width: Image width in pixels
        height: Image height in pixels
        
    Returns:
        SVG string
        
    Raises:
        StructureGenerationError: If SVG generation fails
    """
    try:
        mol_copy = Chem.Mol(mol)
        AllChem.Compute2DCoords(mol_copy)
        
        drawer = Draw.rdMolDraw2D.MolDraw2DSVG(width, height)
        drawer.DrawMolecule(mol_copy)
        drawer.FinishDrawing()
        
        svg = drawer.GetDrawingText()
        return svg
    except Exception as e:
        raise StructureGenerationError(f"Failed to generate 2D SVG: {str(e)}")


def mol_to_3d_sdf(mol: Chem.Mol) -> str:
    """
    Generate a 3D conformer and return as SDF string.
    
    Args:
        mol: RDKit Mol object
        
    Returns:
        SDF (MOL block) string with 3D coordinates
        
    Raises:
        StructureGenerationError: If 3D generation fails
    """
    try:
        mol_copy = Chem.Mol(mol)
        mol_copy = Chem.AddHs(mol_copy)
        
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        
        result = AllChem.EmbedMolecule(mol_copy, params)
        if result == -1:
            raise StructureGenerationError("3D embedding failed")
        
        try:
            AllChem.MMFFOptimizeMolecule(mol_copy, maxIters=200)
        except Exception:
            try:
                AllChem.UFFOptimizeMolecule(mol_copy, maxIters=200)
            except Exception:
                pass
        
        mol_copy = Chem.RemoveHs(mol_copy)
        
        sdf = Chem.MolToMolBlock(mol_copy)
        return sdf
    except StructureGenerationError:
        raise
    except Exception as e:
        raise StructureGenerationError(f"Failed to generate 3D structure: {str(e)}")


def fragment_to_svg(mol: Chem.Mol, highlight_atoms: list[int] = None, 
                    width: int = 300, height: int = 250) -> str:
    """
    Generate a 2D SVG representation of a fragment with optional atom highlighting.
    
    Args:
        mol: RDKit Mol object
        highlight_atoms: Optional list of atom indices to highlight
        width: Image width in pixels
        height: Image height in pixels
        
    Returns:
        SVG string
        
    Raises:
        StructureGenerationError: If SVG generation fails
    """
    try:
        mol_copy = Chem.Mol(mol)
        AllChem.Compute2DCoords(mol_copy)
        
        drawer = Draw.rdMolDraw2D.MolDraw2DSVG(width, height)
        
        if highlight_atoms:
            drawer.DrawMolecule(mol_copy, highlightAtoms=highlight_atoms)
        else:
            drawer.DrawMolecule(mol_copy)
        
        drawer.FinishDrawing()
        svg = drawer.GetDrawingText()
        return svg
    except Exception as e:
        raise StructureGenerationError(f"Failed to generate fragment SVG: {str(e)}")
