# MS-FragPredict

Mass spectrometry fragmentation prediction web application. Predicts EI-like fragment ions for small molecules and visualizes 2D/3D structures and spectra.

## Setup

```bash
# Install uv (if needed)
curl -LsSf https://astral.sh/uv/install.sh | sh

# Create environment and install dependencies
uv sync

# Optional: For high-quality PDF structure rendering
# On macOS (Apple Silicon):
brew install cairo
uv add cairosvg

# Run development server (choose one method):

# Method 1: Using the run.py script (RECOMMENDED)
uv run python run.py

# Method 2: Using the shell script
./scripts/run_dev.sh

# Method 3: Direct uvicorn command
uv run uvicorn app.main:app --reload --port 8000
```

Open http://localhost:8000 in your browser

## Tests

```bash
uv run pytest tests/ -v --cov=app --cov-report=term-missing
uv run pytest tests/unit/ -v
uv run pytest tests/integration/ -v
```

## Input formats

- **SMILES** – e.g. `Cn1cnc2c1c(=O)n(c(=O)n2C)C` (caffeine)
- **SDF** – paste or upload MOL/SDF block
- **InChIKey** – resolved via PubChem (requires network)

## Features

- Parse SMILES, SDF, or InChIKey
- 2D skeletal and 3D ball-and-stick views
- Rule-based fragmentation (alpha-cleavage, McLafferty, RDA, neutral losses, benzylic, inductive)
- Interactive spectrum; click peak to see fragment structure
- Export numbered PDF report
