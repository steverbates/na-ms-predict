"""
McLuckey fragment ions for oligonucleotides: w-series and (a-B)-series.
Singly charged negative mode [M-H]- first (Phase 1).
"""

from dataclasses import dataclass

from app.oligo.parser import OligoSequence
from app.oligo.masses import MASS_H_DEPROTONATION, MASS_3PRIME_OH, MASS_H

# Neutral base masses (loss for (a-B) ions); monoisotopic Da
BASE_MASSES = {
    "A": 135.054,
    "G": 151.049,
    "C": 111.043,
    "T": 126.043,
    "U": 112.027,
}

# 5'-terminal group for a/(a-B) ions (simplified: P + O + H)
MASS_5PRIME_TERM = 78.958


@dataclass
class OligoFragment:
    """One oligonucleotide fragment ion (McLuckey nomenclature)."""

    ion_series: str  # "w" or "a-B"
    position: int  # 1-based: w3 = 3rd from 3', (a-B)3 = 3rd from 5'
    charge: int
    mz: float
    neutral_mass: float
    sequence_covered: str  # Subsequence this ion represents
    annotation: str  # e.g. "w3", "(a-B)5"
    relative_intensity: float


def compute_oligo_fragments(
    oligo: OligoSequence,
    max_charge: int = 1,
) -> list[OligoFragment]:
    """
    Compute w-ion and (a-B)-ion series for z=1..max_charge (negative mode).
    Phase 1: max_charge=1; Phase 2 can extend to higher z.
    """
    n = oligo.length
    if n < 2:
        return []

    result: list[OligoFragment] = []

    # Cumulative masses from 3' end (for w-ions): residue 0 = 3'-terminal
    cumul_3prime: list[float] = [0.0]
    for i in range(n - 1, -1, -1):
        cumul_3prime.append(cumul_3prime[-1] + oligo.residue_mass_at(i))
    # cumul_3prime[k] = sum of residues for positions [n-1, n-2, ..., n-k] (k residues from 3')

    # Cumulative masses from 5' end (for (a-B) ions)
    cumul_5prime: list[float] = [0.0]
    for i in range(n):
        cumul_5prime.append(cumul_5prime[-1] + oligo.residue_mass_at(i))

    # w-ions: w1 .. w(n-1). w_n = full chain (precursor), often excluded or shown separately
    for k in range(1, n):
        # Neutral mass of w_k: k residues from 3' + 3'-OH - H
        neutral_w = cumul_3prime[k] + MASS_3PRIME_OH - MASS_H
        seq_covered = "".join(oligo.sequence[n - k : n])
        for z in range(1, max_charge + 1):
            mz = (neutral_w - z * MASS_H_DEPROTONATION) / z
            intensity = 80.0 - (n - k) * 2  # Slightly favor 3' fragments
            if intensity < 20:
                intensity = 20
            result.append(
                OligoFragment(
                    ion_series="w",
                    position=k,
                    charge=z,
                    mz=round(mz, 4),
                    neutral_mass=round(neutral_w, 4),
                    sequence_covered=seq_covered,
                    annotation=f"w{k}" + (f" [z={z}]" if z > 1 else ""),
                    relative_intensity=intensity,
                )
            )

    # (a-B)-ions: (a-B)1 .. (a-B)(n-1)
    for k in range(1, n):
        base_at_k = oligo.sequence[k - 1]
        base_loss = BASE_MASSES.get(base_at_k, 120.0)
        # (a-B)_k neutral = sum first k residues + 5'-term - base_k
        neutral_ab = cumul_5prime[k] + MASS_5PRIME_TERM - base_loss
        seq_covered = "".join(oligo.sequence[:k])
        for z in range(1, max_charge + 1):
            mz = (neutral_ab - z * MASS_H_DEPROTONATION) / z
            intensity = 70.0 - k * 2
            if intensity < 15:
                intensity = 15
            result.append(
                OligoFragment(
                    ion_series="a-B",
                    position=k,
                    charge=z,
                    mz=round(mz, 4),
                    neutral_mass=round(neutral_ab, 4),
                    sequence_covered=seq_covered,
                    annotation=f"(a-B){k}" + (f" [z={z}]" if z > 1 else ""),
                    relative_intensity=intensity,
                )
            )

    # Normalize intensities to base peak = 100
    if result:
        max_int = max(f.relative_intensity for f in result)
        if max_int > 0:
            for f in result:
                f.relative_intensity = round(100.0 * f.relative_intensity / max_int, 2)

    # Sort by m/z
    result.sort(key=lambda x: x.mz)
    return result
