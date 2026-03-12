"""Application settings."""

from pathlib import Path

# Default port for development
PORT = 8000

# Temporary directory for uploads / generated files
TEMP_DIR = Path("/tmp/ms-fragpredict")

# Max molecular weight (Da) for fragmentation
MAX_MOL_WEIGHT = 2000.0

# Max number of heavy atoms
MAX_HEAVY_ATOMS = 200
