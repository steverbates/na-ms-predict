"""Custom exception classes."""


class MoleculeParseError(Exception):
    """Raised when molecule input cannot be parsed (invalid SMILES, SDF, or InChIKey)."""
    pass


class FragmentationError(Exception):
    """Raised when fragmentation or spectrum building fails."""
    pass


class OligoParseError(Exception):
    """Raised when oligonucleotide sequence or options cannot be parsed."""
    pass
