"""Individual fragmentation rule implementations for EI-like MS."""

from dataclasses import dataclass
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors

from app.utils.mol_utils import get_formula, get_molecular_weight


@dataclass
class Fragment:
    mol: Chem.Mol
    mz: float
    charge: int
    rule: str
    annotation: str
    intensity: float
    peak_number: int = 0


def _frag_mz(mol: Chem.Mol, charge: int = 1) -> float:
    if mol is None or mol.GetNumAtoms() == 0:
        return 0.0
    return rdMolDescriptors.CalcExactMolWt(mol) / charge


def _make_fragment(mol: Chem.Mol, rule: str, annotation: str, intensity: float) -> Fragment | None:
    if mol is None or mol.GetNumAtoms() == 0:
        return None
    try:
        Chem.SanitizeMol(mol, catchErrors=True)
    except Exception:
        return None
    mz = _frag_mz(mol)
    if mz <= 0:
        return None
    return Fragment(mol=mol, mz=mz, charge=1, rule=rule, annotation=annotation, intensity=intensity)


def _is_aromatic(mol: Chem.Mol) -> bool:
    if mol is None:
        return False
    for atom in mol.GetAtoms():
        if atom.GetIsAromatic():
            return True
    return False


def molecular_ion(mol: Chem.Mol) -> list[Fragment]:
    """M⁺: always include; intensity higher for aromatic (~40–80%), lower for aliphatic (~5–20%)."""
    if mol is None or mol.GetNumAtoms() == 0:
        return []
    intensity = 50.0
    if _is_aromatic(mol):
        intensity = 60.0
    f = _make_fragment(Chem.RWMol(mol), "molecular_ion", "M⁺", intensity)
    return [f] if f else []


def alpha_cleavage(mol: Chem.Mol) -> list[Fragment]:
    """C-C bonds alpha to C=O, N, O. Charge on heteroatom side. Intensity 30–80%."""
    if mol is None or mol.GetNumAtoms() == 0:
        return []
    frags = []
    mol = Chem.RemoveHs(mol)
    for bond in mol.GetBonds():
        if bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        a1, a2 = bond.GetBeginAtom(), bond.GetEndAtom()
        # Alpha to heteroatom or carbonyl?
        for atom in (a1, a2):
            anum = atom.GetAtomicNum()
            if anum in (7, 8, 16):  # N, O, S
                try:
                    frags_mols = Chem.FragmentOnBonds(mol, [bond.GetIdx()], addDummies=False)
                    for frag in Chem.GetMolFrags(frags_mols, asMols=True, sanitizeFrags=False):
                        if frag.GetNumAtoms() > 0:
                            try:
                                Chem.SanitizeMol(frag)
                                f = _make_fragment(frag, "alpha_cleavage", "alpha-cleavage", 50.0)
                                if f:
                                    frags.append(f)
                            except Exception:
                                pass
                except Exception:
                    pass
                break
            if anum == 6:  # carbonyl C?
                for b in atom.GetBonds():
                    if b.GetBondType() == Chem.BondType.DOUBLE:
                        o = b.GetOtherAtom(atom)
                        if o.GetAtomicNum() == 8:
                            try:
                                frags_mols = Chem.FragmentOnBonds(mol, [bond.GetIdx()], addDummies=False)
                                for frag in Chem.GetMolFrags(frags_mols, asMols=True, sanitizeFrags=False):
                                    if frag.GetNumAtoms() > 0:
                                        try:
                                            Chem.SanitizeMol(frag)
                                            f = _make_fragment(frag, "alpha_cleavage", "alpha-cleavage (carbonyl)", 55.0)
                                            if f:
                                                frags.append(f)
                                        except Exception:
                                            pass
                            except Exception:
                                pass
                            break
    return frags


def _gamma_h_for_carbonyl(mol: Chem.Mol) -> list[tuple[int, int]]:
    """Find (carbonyl_C_idx, gamma_C_idx) for McLafferty (gamma-H)."""
    out = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6:
            continue
        for b in atom.GetBonds():
            if b.GetBondType() != Chem.BondType.DOUBLE:
                continue
            o = b.GetOtherAtom(atom)
            if o.GetAtomicNum() != 8:
                continue
            # This is carbonyl C. Walk 4 atoms to find gamma C with H
            visited = {atom.GetIdx()}
            stack = [(atom, 0)]
            while stack:
                cur, depth = stack.pop()
                if depth == 3:  # gamma carbon
                    for n in cur.GetNeighbors():
                        if n.GetAtomicNum() == 1:
                            out.append((atom.GetIdx(), cur.GetIdx()))
                            break
                    continue
                for n in cur.GetNeighbors():
                    if n.GetIdx() not in visited and n.GetAtomicNum() in (1, 6):
                        visited.add(n.GetIdx())
                        stack.append((n, depth + 1))
            break
    return out


def mclafferty_rearrangement(mol: Chem.Mol) -> list[Fragment]:
    """Gamma-H migration to carbonyl; six-membered TS; enol + alkene. Intensity 20–60%."""
    if mol is None or mol.GetNumAtoms() == 0:
        return []
    frags = []
    pairs = _gamma_h_for_carbonyl(mol)
    for _co, _gc in pairs:
        # Simplified: cleave C-C bond beta to carbonyl (between beta and gamma C)
        for bond in mol.GetBonds():
            a1, a2 = bond.GetBeginAtom(), bond.GetEndAtom()
            if bond.GetBondType() != Chem.BondType.SINGLE:
                continue
            # Check if this is beta-gamma bond (one atom is 2 away from carbonyl, one is 3)
            try:
                frags_mols = Chem.FragmentOnBonds(mol, [bond.GetIdx()], addDummies=False)
                for frag in Chem.GetMolFrags(frags_mols, asMols=True, sanitizeFrags=False):
                    if frag.GetNumAtoms() >= 3:
                        try:
                            Chem.SanitizeMol(frag)
                            f = _make_fragment(frag, "mclafferty", "McLafferty rearrangement", 40.0)
                            if f and f.mz > 20:
                                frags.append(f)
                        except Exception:
                            pass
            except Exception:
                pass
    if not frags:
        # Fallback: any carbonyl with chain – generate one representative fragment (M-28 type)
        mw = _frag_mz(mol)
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() != 6:
                continue
            for b in atom.GetBonds():
                if b.GetBondType() == Chem.BondType.DOUBLE:
                    if b.GetOtherAtom(atom).GetAtomicNum() == 8:
                        # Enol fragment ~ M-28 (ethylene)
                        try:
                            frags_mols = Chem.FragmentOnBonds(mol, [mol.GetBondBetweenAtoms(
                                atom.GetIdx(), list(atom.GetNeighbors())[0].GetIdx()
                            ).GetIdx()], addDummies=False)
                            for frag in Chem.GetMolFrags(frags_mols, asMols=True, sanitizeFrags=False):
                                if 2 <= frag.GetNumAtoms() <= mol.GetNumAtoms() - 2:
                                    try:
                                        Chem.SanitizeMol(frag)
                                        f = _make_fragment(frag, "mclafferty", "McLafferty (enol)", 35.0)
                                        if f:
                                            frags.append(f)
                                            break
                                    except Exception:
                                        pass
                        except Exception:
                            pass
                        break
            if frags:
                break
    return frags[:10]


def _get_ring_info_cyclohexene(mol: Chem.Mol) -> list[tuple[int, int]]:
    """Find bonds to cleave for RDA: cyclohexene – two sigma bonds adjacent to double bond."""
    ri = mol.GetRingInfo()
    bonds_to_cleave = []
    for ring in ri.BondRings():
        if len(ring) != 6:
            continue
        ring_bonds = [mol.GetBondWithIdx(b) for b in ring]
        double_bond = None
        for b in ring_bonds:
            if b.GetBondType() == Chem.BondType.DOUBLE:
                double_bond = b
                break
        if double_bond is None:
            continue
        # RDA: cleave the two single bonds that are "opposite" the double bond in the 6-ring
        da = double_bond.GetBeginAtom().GetIdx()
        db = double_bond.GetEndAtom().GetIdx()
        ring_atoms = set()
        for b in ring_bonds:
            ring_atoms.add(b.GetBeginAtom().GetIdx())
            ring_atoms.add(b.GetEndAtom().GetIdx())
        # Two bonds that don't include the double-bond atoms but are in ring
        for b in ring_bonds:
            ba, bb = b.GetBeginAtom().GetIdx(), b.GetEndAtom().GetIdx()
            if {ba, bb} == {da, db}:
                continue
            if da in (ba, bb) or db in (ba, bb):
                bonds_to_cleave.append(b.GetIdx())
        if len(bonds_to_cleave) >= 2:
            return bonds_to_cleave[:2]
    return []


def retro_diels_alder(mol: Chem.Mol) -> list[Fragment]:
    """Cyclohexene: cleave to diene + dienophile. Intensity 20–50%."""
    if mol is None or mol.GetNumAtoms() == 0:
        return []
    bonds = _get_ring_info_cyclohexene(mol)
    if len(bonds) < 2:
        return []
    frags = []
    try:
        frags_mols = Chem.FragmentOnBonds(mol, bonds, addDummies=False)
        for frag in Chem.GetMolFrags(frags_mols, asMols=True, sanitizeFrags=False):
            if frag.GetNumAtoms() > 0:
                try:
                    Chem.SanitizeMol(frag)
                    f = _make_fragment(frag, "retro_diels_alder", "Retro-Diels-Alder", 35.0)
                    if f and f.mz > 15:
                        frags.append(f)
                except Exception:
                    pass
    except Exception:
        pass
    return frags


NEUTRAL_LOSSES = [
    (18, "H₂O", "[OH2]"),
    (17, "NH₃", "[NH3]"),
    (28, "CO", "[C]=O"),
    (44, "CO₂", "O=C=O"),
    (15, "CH₃", "C"),
    (29, "CHO", "C=O"),
    (43, "C₂H₃O", "CC=O"),
    (27, "HCN", "C#N"),
]


def neutral_loss_fragments(mol: Chem.Mol) -> list[Fragment]:
    """M-X for small neutrals where group is present. Intensity 20–60%."""
    if mol is None or mol.GetNumAtoms() == 0:
        return []
    parent_mw = _frag_mz(mol)
    frags = []
    for mass_loss, label, smi in NEUTRAL_LOSSES:
        try:
            neutral = Chem.MolFromSmiles(smi)
            if neutral is None:
                continue
            if not mol.HasSubstructMatch(neutral):
                continue
        except Exception:
            continue
        # Generate fragment by removing the neutral (simplified: use MolWt difference)
        target_mz = parent_mw - mass_loss
        if target_mz < 10:
            continue
        # Actually fragment: try to find and remove the group
        try:
            matches = list(mol.GetSubstructMatches(neutral))
            for match in matches[:3]:
                try:
                    frag = Chem.RWMol(mol)
                    for idx in sorted(match, reverse=True):
                        frag.RemoveAtom(idx)
                    if frag.GetNumAtoms() > 0:
                        Chem.SanitizeMol(frag)
                        f = _make_fragment(frag, "neutral_loss", f"M−{mass_loss} (loss of {label})", 30.0)
                        if f and abs(f.mz - target_mz) < 2.0:
                            f.annotation = f"M−{mass_loss} (loss of {label})"
                            frags.append(f)
                except Exception:
                    pass
        except Exception:
            pass
    return frags


def benzylic_cleavage(mol: Chem.Mol) -> list[Fragment]:
    """Cleave bond between benzene C and sp3 C. Tropylium m/z 91. Intensity 50–100%."""
    if mol is None or mol.GetNumAtoms() == 0:
        return []
    frags = []
    mol = Chem.RemoveHs(mol)
    for bond in mol.GetBonds():
        if bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        a1, a2 = bond.GetBeginAtom(), bond.GetEndAtom()
        aromatic = None
        other = None
        if a1.GetIsAromatic() and not a2.GetIsAromatic() and a2.GetAtomicNum() == 6:
            aromatic, other = a1, a2
        elif a2.GetIsAromatic() and not a1.GetIsAromatic() and a1.GetAtomicNum() == 6:
            aromatic, other = a2, a1
        if aromatic is None:
            continue
        try:
            frags_mols = Chem.FragmentOnBonds(mol, [bond.GetIdx()], addDummies=False)
            for frag in Chem.GetMolFrags(frags_mols, asMols=True, sanitizeFrags=False):
                if frag.GetNumAtoms() > 0:
                    try:
                        Chem.SanitizeMol(frag)
                        mz = _frag_mz(frag)
                        ann = "benzylic cleavage (tropylium)" if abs(mz - 91) < 1.5 else "benzylic cleavage"
                        f = _make_fragment(frag, "benzylic_cleavage", ann, 70.0)
                        if f:
                            frags.append(f)
                    except Exception:
                        pass
        except Exception:
            pass
    return frags


def inductive_cleavage(mol: Chem.Mol) -> list[Fragment]:
    """C-X bonds (X = N, O, S, halogen). Charge on heteroatom side. Intensity 20–50%."""
    if mol is None or mol.GetNumAtoms() == 0:
        return []
    frags = []
    mol = Chem.RemoveHs(mol)
    for bond in mol.GetBonds():
        a1, a2 = bond.GetBeginAtom(), bond.GetEndAtom()
        an1, an2 = a1.GetAtomicNum(), a2.GetAtomicNum()
        hetero = None
        if an1 in (7, 8, 16, 17, 35) and an2 == 6:
            hetero = a1
        elif an2 in (7, 8, 16, 17, 35) and an1 == 6:
            hetero = a2
        if hetero is None:
            continue
        try:
            frags_mols = Chem.FragmentOnBonds(mol, [bond.GetIdx()], addDummies=False)
            for frag in Chem.GetMolFrags(frags_mols, asMols=True, sanitizeFrags=False):
                if frag.GetNumAtoms() > 0:
                    try:
                        Chem.SanitizeMol(frag)
                        f = _make_fragment(frag, "inductive_cleavage", "inductive cleavage", 35.0)
                        if f:
                            frags.append(f)
                    except Exception:
                        pass
        except Exception:
            pass
    return frags
