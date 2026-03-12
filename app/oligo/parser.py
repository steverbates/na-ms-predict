"""Parse oligonucleotide sequence string (DNA/RNA) and optional modifications."""

import re
from dataclasses import dataclass

from app.oligo.masses import get_residue_mass, get_sequence_mass, MODIFICATION_DELTAS


@dataclass
class OligoSequence:
    """Parsed sequence: bases 5' to 3', polymer type, optional modifications."""

    sequence: list[str]  # One-letter codes 5' -> 3'
    is_rna: bool
    modifications: list[tuple[int, str]]  # (0-based position, mod_code)
    formula: str  # Approximate formula string for display
    molecular_weight: float
    length: int

    @property
    def sequence_5_to_3(self) -> str:
        return "".join(self.sequence)

    def residue_mass_at(self, index: int) -> float:
        m = get_residue_mass(self.sequence[index], self.is_rna)
        for pos, code in self.modifications:
            if pos == index and code in MODIFICATION_DELTAS:
                m += MODIFICATION_DELTAS[code]
        return m


# Valid standard and nonstandard bases
DNA_BASES = set("ATGCIU")  # I = inosine, U = deoxyuridine
RNA_BASES = set("AUGCI")   # I = inosine

# Inline notation: prefix -> modification code. Try longest first.
PREFIX_CODES = [
    ("moe", "2moe"),
    ("cet", "cet"),
    ("mor", "mor"),
    ("5m", "5m"),   # resolved by base: C->5mc, T/U->5mu, A->5ma
    ("m", "2ome"),
    ("f", "2f"),
    ("+", "lna"),
    ("d", "d"),
]
SUFFIX_PS = "*"


def _tokenize_inline(raw: str, is_rna: bool) -> tuple[list[str], list[tuple[int, str]]]:
    """
    Parse inline notation: [m|f|+|d|moe|cet|mor|5m]? base [*]?
    Base: A,G,C,T,U,I. Returns (sequence, modifications).
    """
    seq_list: list[str] = []
    mods: list[tuple[int, str]] = []
    i = 0
    raw_lower = raw.lower()
    allowed_bases = RNA_BASES if is_rna else DNA_BASES

    while i < len(raw):
        # Optional prefix
        prefix_code: str | None = None
        for prefix, code in PREFIX_CODES:
            if raw_lower[i : i + len(prefix)] == prefix:
                prefix_code = code
                i += len(prefix)
                break
        if i >= len(raw):
            raise ValueError(f"Expected base after prefix at position {i + 1}")

        # One base
        base = raw[i].upper()
        i += 1
        if base not in allowed_bases:
            raise ValueError(f"Invalid base at position {i}: {base!r} (allowed: {''.join(sorted(allowed_bases))})")
        if is_rna and base == "T":
            base = "U"
        elif not is_rna and base == "U" and base in DNA_BASES:
            pass  # dU in DNA, keep U
        seq_list.append(base)

        pos = len(seq_list) - 1
        # Resolve 5m by base
        if prefix_code == "5m":
            if base == "C":
                mods.append((pos, "5mc"))
            elif base in ("T", "U"):
                mods.append((pos, "5mu"))
            elif base == "A":
                mods.append((pos, "5ma"))
            else:
                raise ValueError(f"5m prefix only valid for A, C, T/U; got {base}")
        elif prefix_code is not None:
            mods.append((pos, prefix_code))

        # Optional phosphorothioate suffix
        if i < len(raw) and raw[i] == SUFFIX_PS:
            mods.append((pos, "ps"))
            i += 1

    return seq_list, mods


def _is_inline_notation(raw: str) -> bool:
    """True if string contains modification notation (prefixes or *)."""
    r = raw.upper()
    if "*" in r or "+" in r:
        return True
    for prefix, _ in PREFIX_CODES:
        if len(prefix) > 1 and prefix.upper() in r:
            return True
    if re.search(r"\bm\w", r) or re.search(r"\bf\w", r) or re.search(r"\bd\w", r):
        return True
    if re.search(r"5m[ACGTUaI]", r, re.IGNORECASE):
        return True
    return False


def parse_sequence(
    sequence: str,
    polymer_type: str = "DNA",
    modifications: list[tuple[int, str]] | None = None,
) -> OligoSequence:
    """
    Parse sequence string (case-insensitive, spaces/dashes removed).
    Supports inline notation: m (2'-OMe), f (2'-F), + (LNA), d (deoxy), * (PS),
    moe, cet, mor, 5m (5-methyl). Bases: A,G,C,T,U,I.
    polymer_type: "DNA" | "RNA" | "Mixed"
    modifications: optional list of (0-based position, mod_code) when not using inline.
    """
    raw = re.sub(r"[\s\-]", "", sequence)
    if not raw:
        raise ValueError("Empty sequence")
    raw_upper = raw.upper()
    is_rna = polymer_type.upper() == "RNA"
    mixed = polymer_type.upper() == "MIXED"

    if _is_inline_notation(raw):
        seq_list, mods = _tokenize_inline(raw, is_rna)
    else:
        seq_list = []
        for i, char in enumerate(raw_upper):
            if char in DNA_BASES:
                if is_rna and char == "T":
                    seq_list.append("U")
                else:
                    seq_list.append(char)
            elif char in RNA_BASES:
                if not is_rna and not mixed and char == "U":
                    seq_list.append("T")
                else:
                    seq_list.append(char)
            else:
                raise ValueError(f"Invalid base at position {i + 1}: {char!r}")
        mods = []
        if modifications:
            for m in modifications:
                if isinstance(m, (list, tuple)) and len(m) >= 2:
                    mods.append((int(m[0]), str(m[1])))
                elif hasattr(m, "position") and hasattr(m, "code"):
                    mods.append((int(m.position), str(m.code)))
                else:
                    raise ValueError(f"Invalid modification entry: {m!r}")
        for pos, code in mods:
            if code not in MODIFICATION_DELTAS:
                raise ValueError(f"Unknown modification code: {code}")

    mw = get_sequence_mass(seq_list, is_rna, mods if mods else None)
    formula = _approximate_formula(seq_list, is_rna)
    return OligoSequence(
        sequence=seq_list,
        is_rna=is_rna,
        modifications=mods,
        formula=formula,
        molecular_weight=round(mw, 4),
        length=len(seq_list),
    )


def _approximate_formula(sequence: list[str], is_rna: bool) -> str:
    """Rough molecular formula for display (C H N O P)."""
    # Per residue approximate: C10 H12 N5 O6 P for purines, C9 H12 N3 O7 P for pyrimidines
    n = len(sequence)
    c = h = n_at = o = p = 0
    for base in sequence:
        if base in ("A", "G"):
            c += 10
            h += 12
            n_at += 5
            o += 6
            p += 1
        else:
            c += 9
            h += 12
            n_at += 3
            o += 7
            p += 1
    o += n  # backbone
    h += 2  # termini
    return f"C{c}H{h}N{n_at}O{o}P{p}"
