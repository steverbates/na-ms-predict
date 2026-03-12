"""
Residue mass database for DNA and RNA (monoisotopic).
Modification mass deltas for common modifications (Unimod-style).
Nonstandard bases: I (inosine), etc.
"""

# Monoisotopic masses of nucleotide residues (phosphodiester form, 5'-P to 3'-O).
# Used for backbone cleavage; fragment = sum of residues + terminal adjustments.
# Values from standard tables (NIST/Unimod); Da.
RESIDUE_MASSES_DNA = {
    "A": 313.058,
    "G": 329.052,
    "C": 289.046,
    "T": 304.046,
    "I": 298.048,   # Deoxyinosine
    "U": 289.046,   # Deoxyuridine (dU)
}

RESIDUE_MASSES_RNA = {
    "A": 329.052,
    "G": 345.047,
    "C": 305.041,
    "U": 306.025,
    "I": 314.043,   # Inosine (ribo)
}

# 5'-terminal and 3'-terminal adjustments (neutral mass).
# Full oligonucleotide = sum(residues) + 5'_term + 3'_term - (n-1)*H2O for n residues.
# For fragment w_n (3' terminus): neutral mass = sum(residues from 3') + 3'_OH - H.
MASS_3PRIME_OH = 17.003  # O + H
MASS_H = 1.008
# For [M-H]- in negative mode: m/z = (neutral_mass - 1.00794) / z
MASS_H_DEPROTONATION = 1.00794

# Modification code -> mass delta (Da) applied to the residue.
# Sugar: 2'-position. Backbone: phosphorothioate. Base: 5-methyl, etc.
MODIFICATION_DELTAS = {
    # Backbone
    "ps": 15.977,           # Phosphorothioate (P→S)
    # 2'-sugar
    "2ome": 15.995,         # 2'-O-methyl
    "2f": 17.991,           # 2'-fluoro
    "lna": 13.979,          # LNA (locked nucleic acid)
    "2moe": 59.073,         # 2'-O-methoxyethyl
    "cet": 27.995,          # Constrained ethyl (cEt)
    "mor": -60.021,         # Morpholino (approx, backbone replacement)
    "d": -14.987,          # 2'-deoxy (in RNA: chimeric DNA base)
    # Base
    "5mc": 14.016,          # 5-methyl-dC
    "5mu": 14.016,          # 5-methyl-dU / ribothymidine
    "5ma": 14.016,          # N6-methyl-A (m6A) approx
    "5br": 77.910,          # 5-bromo-dU
    "7d": -15.995,          # 7-deaza-dG (replace N with CH)
    "2oma": 15.995,         # 2'-O-methyl A (alias for 2ome on A)
    # Termini / conjugates
    "5cap": 58.005,         # 5'-cap (m7G) approx
    "3cholesterol": 368.339,
    "3amino": 41.027,       # 3'-amino modifier (C3) approx
    "5phosphate": 79.966,  # 5'-phosphate
    "biotin": 226.077,      # Biotin conjugate approx
    "cy3": 360.146,        # Cy3 dye approx
    "cy5": 534.224,        # Cy5 dye approx
    "fam": 389.094,        # FAM approx
    "hex": 454.131,        # HEX approx
    "tamra": 430.161,      # TAMRA approx
}


def get_residue_mass(base: str, is_rna: bool) -> float:
    """Return monoisotopic residue mass for base (A/G/C/T or U for RNA)."""
    table = RESIDUE_MASSES_RNA if is_rna else RESIDUE_MASSES_DNA
    base = base.upper()
    if base not in table:
        return 0.0
    return table[base]


def get_sequence_mass(
    sequence: list[str],
    is_rna: bool,
    modifications: list[tuple[int, str]] | None = None,
) -> float:
    """
    Compute neutral monoisotopic mass of oligonucleotide.
    sequence: list of one-letter codes 5' to 3'.
    modifications: optional list of (0-based position, mod_code).
    """
    total = 0.0
    for i, base in enumerate(sequence):
        m = get_residue_mass(base, is_rna)
        if m <= 0:
            continue
        total += m
        if modifications:
            for pos, code in modifications:
                if pos == i and code in MODIFICATION_DELTAS:
                    total += MODIFICATION_DELTAS[code]
    # Phosphodiester chain: subtract (n-1)*H2O; add 2*H for 5' and 3' termini
    n = len(sequence)
    if n > 1:
        total -= (n - 1) * 18.0106
    total += 2.0 * MASS_H
    return total
