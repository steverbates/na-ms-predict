"""Core fragmentation engine for MS prediction."""

from dataclasses import dataclass
from typing import List
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from app.chem.properties import compute_properties, MoleculeProperties
from app.chem.structure import fragment_to_svg, mol_to_3d_sdf
from app.chem.rules import (
    find_alpha_cleavage_sites, apply_alpha_cleavage,
    find_mclafferty_sites, apply_mclafferty,
    find_retro_da_sites, apply_retro_da,
    find_cleavable_bonds, apply_homolysis,
    compute_isotope_envelope
)
from app.chem.scorer import score_fragment_stability, apply_stevensons_rule
from app.exceptions import FragmentationError


@dataclass
class Fragment:
    """Represents a single fragment in the mass spectrum."""
    
    mol: Chem.Mol
    mz: float
    nominal_mz: int
    formula: str
    relative_abundance: float
    assignment: str
    loss_from_parent: str
    fragmentation_rule: str
    svg: str
    sdf_3d: str


@dataclass
class SpectrumResult:
    """Complete spectrum prediction result."""
    
    parent_mol: Chem.Mol
    parent_properties: MoleculeProperties
    fragments: List[Fragment]
    base_peak: Fragment


def predict_spectrum(mol: Chem.Mol, name: str = "Unknown") -> SpectrumResult:
    """
    Predict the mass spectrum for a molecule.
    
    Args:
        mol: RDKit Mol object
        name: Molecule name
        
    Returns:
        SpectrumResult containing all predicted fragments
        
    Raises:
        FragmentationError: If prediction fails
    """
    try:
        parent_props = compute_properties(mol, name)
        
        if parent_props.num_heavy_atoms > 200:
            raise FragmentationError("Molecule too large (>200 heavy atoms)")
        
        fragments_raw = []
        
        molecular_ion = create_molecular_ion(mol, parent_props)
        fragments_raw.append(molecular_ion)
        
        alpha_sites = find_alpha_cleavage_sites(mol)
        for atom_idx, bond_idx in alpha_sites[:20]:
            frags = apply_alpha_cleavage(mol, bond_idx)
            for frag in frags:
                if frag.GetNumAtoms() > 0:
                    fragments_raw.append(create_fragment_from_mol(
                        frag, parent_props, "alpha_cleavage"
                    ))
        
        cleavable_bonds = find_cleavable_bonds(mol)
        for bond_idx in cleavable_bonds[:20]:
            frags = apply_homolysis(mol, bond_idx)
            for frag in frags:
                if frag.GetNumAtoms() > 0:
                    fragments_raw.append(create_fragment_from_mol(
                        frag, parent_props, "simple_homolysis"
                    ))
        
        mclafferty_sites = find_mclafferty_sites(mol)
        for site in mclafferty_sites[:5]:
            frag1, frag2 = apply_mclafferty(mol, site)
            if frag1 and frag1.GetNumAtoms() > 0:
                fragments_raw.append(create_fragment_from_mol(
                    frag1, parent_props, "mclafferty"
                ))
        
        retro_da_sites = find_retro_da_sites(mol)
        for site in retro_da_sites[:5]:
            frag1, frag2 = apply_retro_da(mol, site)
            if frag1 and frag1.GetNumAtoms() > 0:
                fragments_raw.append(create_fragment_from_mol(
                    frag1, parent_props, "retro_diels_alder"
                ))
            if frag2 and frag2.GetNumAtoms() > 0:
                fragments_raw.append(create_fragment_from_mol(
                    frag2, parent_props, "retro_diels_alder"
                ))
        
        fragments_scored = []
        for frag_info in fragments_raw:
            stability_score = score_fragment_stability(frag_info['mol'])
            frag_info['score'] = stability_score
            fragments_scored.append(frag_info)
        
        fragments_with_isotopes = []
        for frag_info in fragments_scored:
            fragments_with_isotopes.append(frag_info)
            
            isotope_peaks = compute_isotope_envelope(frag_info['mol'], frag_info['score'])
            for iso in isotope_peaks:
                iso_info = frag_info.copy()
                iso_info['nominal_mz'] = frag_info['nominal_mz'] + iso['mz_offset']
                iso_info['mz'] = frag_info['mz'] + iso['mz_offset']
                iso_info['score'] = frag_info['score'] * (iso['abundance'] / 100.0)
                iso_info['assignment'] = f"{frag_info['assignment']} +{iso['mz_offset']}"
                fragments_with_isotopes.append(iso_info)
        
        deduplicated = {}
        for frag_info in fragments_with_isotopes:
            key = frag_info['nominal_mz']
            if key not in deduplicated:
                deduplicated[key] = frag_info
            else:
                deduplicated[key]['score'] += frag_info['score']
        
        sorted_fragments = sorted(deduplicated.values(), 
                                 key=lambda x: x['score'], reverse=True)
        
        max_fragments = 30
        top_fragments = sorted_fragments[:max_fragments]
        
        if len(top_fragments) == 0:
            raise FragmentationError("No fragments generated")
        
        max_score = max(f['score'] for f in top_fragments)
        for frag_info in top_fragments:
            frag_info['relative_abundance'] = (frag_info['score'] / max_score) * 100.0
        
        fragments = []
        for frag_info in sorted(top_fragments, key=lambda x: x['nominal_mz']):
            try:
                svg = fragment_to_svg(frag_info['mol'])
            except:
                svg = ""
            
            try:
                sdf = mol_to_3d_sdf(frag_info['mol'])
            except:
                sdf = ""
            
            fragment = Fragment(
                mol=frag_info['mol'],
                mz=frag_info['mz'],
                nominal_mz=frag_info['nominal_mz'],
                formula=rdMolDescriptors.CalcMolFormula(frag_info['mol']),
                relative_abundance=frag_info['relative_abundance'],
                assignment=frag_info['assignment'],
                loss_from_parent=frag_info['loss'],
                fragmentation_rule=frag_info['rule'],
                svg=svg,
                sdf_3d=sdf
            )
            fragments.append(fragment)
        
        base_peak = max(fragments, key=lambda f: f.relative_abundance)
        
        return SpectrumResult(
            parent_mol=mol,
            parent_properties=parent_props,
            fragments=fragments,
            base_peak=base_peak
        )
        
    except FragmentationError:
        raise
    except Exception as e:
        raise FragmentationError(f"Fragmentation prediction failed: {str(e)}")


def create_molecular_ion(mol: Chem.Mol, props: MoleculeProperties) -> dict:
    """Create the molecular ion M+• entry."""
    mol_copy = Chem.Mol(mol)
    
    return {
        'mol': mol_copy,
        'mz': props.exact_mass,
        'nominal_mz': props.nominal_mass,
        'assignment': f"M⁺· {props.formula}",
        'loss': "—",
        'rule': "molecular_ion",
        'score': 0.8
    }


def create_fragment_from_mol(frag_mol: Chem.Mol, parent_props: MoleculeProperties, 
                             rule: str) -> dict:
    """Create a fragment info dictionary from an RDKit Mol."""
    frag_formula = rdMolDescriptors.CalcMolFormula(frag_mol)
    frag_mass = rdMolDescriptors.CalcExactMolWt(frag_mol)
    frag_nominal = int(round(frag_mass))
    
    mass_loss = parent_props.exact_mass - frag_mass
    loss_str = f"M-{int(round(mass_loss))}" if mass_loss > 0.5 else "—"
    
    assignment = f"m/z {frag_nominal}"
    if loss_str != "—":
        assignment = f"{loss_str} ({frag_formula})"
    
    return {
        'mol': frag_mol,
        'mz': frag_mass,
        'nominal_mz': frag_nominal,
        'assignment': assignment,
        'loss': loss_str,
        'rule': rule,
        'score': 0.5
    }
