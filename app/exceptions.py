"""Custom exceptions for MS Predictor."""


class MoleculeParseError(Exception):
    """Raised when molecule parsing fails."""
    pass


class FragmentationError(Exception):
    """Raised when fragmentation prediction fails."""
    pass


class StructureGenerationError(Exception):
    """Raised when 2D/3D structure generation fails."""
    pass
