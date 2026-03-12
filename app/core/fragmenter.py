"""Rule-based MS fragmentation engine."""

from rdkit import Chem

from app.core.fragment_rules import (
    Fragment,
    molecular_ion,
    alpha_cleavage,
    mclafferty_rearrangement,
    retro_diels_alder,
    neutral_loss_fragments,
    benzylic_cleavage,
    inductive_cleavage,
)
from app.utils.mol_utils import get_molecular_weight
from app.config import MAX_MOL_WEIGHT, MAX_HEAVY_ATOMS


def fragment_molecule(mol: Chem.Mol) -> list[Fragment]:
    """
    Pipeline: collect all rule-based fragments, deduplicate by SMILES, assign intensities, sort by m/z.
    """
    if mol is None or mol.GetNumAtoms() == 0:
        return []

    mw = get_molecular_weight(mol)
    if mw > MAX_MOL_WEIGHT:
        return []
    if mol.GetNumHeavyAtoms() > MAX_HEAVY_ATOMS:
        return []

    all_frags: list[Fragment] = []

    # Rule order affects base intensity; we normalize later
    all_frags.extend(molecular_ion(mol))
    all_frags.extend(alpha_cleavage(mol))
    all_frags.extend(mclafferty_rearrangement(mol))
    all_frags.extend(retro_diels_alder(mol))
    all_frags.extend(neutral_loss_fragments(mol))
    all_frags.extend(benzylic_cleavage(mol))
    all_frags.extend(inductive_cleavage(mol))

    # Deduplicate by canonical SMILES + m/z bucket; merge intensities
    seen: dict[str, list[Fragment]] = {}
    for f in all_frags:
        if f.mol is None:
            continue
        try:
            key = Chem.MolToSmiles(f.mol, canonical=True) + f"_{round(f.mz, 2)}"
        except Exception:
            continue
        if key not in seen:
            seen[key] = []
        seen[key].append(f)

    merged: list[Fragment] = []
    for key, group in seen.items():
        first = group[0]
        total_int = sum(g.intensity for g in group)
        merged.append(Fragment(
            mol=first.mol,
            mz=first.mz,
            charge=first.charge,
            rule=first.rule,
            annotation=first.annotation,
            intensity=min(100.0, total_int),
            peak_number=0,
        ))

    # Normalize so base peak = 100
    if not merged:
        return []
    max_int = max(f.intensity for f in merged)
    if max_int <= 0:
        max_int = 1.0
    for f in merged:
        f.intensity = 100.0 * f.intensity / max_int

    # Sort by m/z
    merged.sort(key=lambda x: x.mz)
    return merged
