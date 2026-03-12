from pydantic import BaseModel
from typing import Literal, Optional


# ----- Oligonucleotide schemas (Phase 1) -----

class OligoModification(BaseModel):
    position: int  # 0-based
    code: str  # e.g. "ps", "2ome"


class OligoInput(BaseModel):
    sequence: str
    polymer_type: Literal["DNA", "RNA", "Mixed"] = "DNA"
    modifications: list[OligoModification] = []


class OligoStructure(BaseModel):
    sequence_5_to_3: str
    length: int
    formula: str
    molecular_weight: float
    polymer_type: str
    modifications_table: list[dict]  # [{"position": 0, "code": "ps"}, ...]


class OligoPeak(BaseModel):
    mz: float
    relative_intensity: float
    ion_label: str
    ion_series: str
    position: int
    charge: int
    sequence_covered: str
    neutral_mass: float
    peak_number: int


class OligoSpectrumResponse(BaseModel):
    molecule: OligoStructure
    peaks: list[OligoPeak]
    base_peak_mz: float
    sequence_coverage_pct: Optional[float] = None  # Phase 2


class PDFOligoRequest(BaseModel):
    molecule_name: Optional[str] = None
    spectrum_response: OligoSpectrumResponse


# ----- Small molecule schemas -----

class MoleculeInput(BaseModel):
    format: Literal["smiles", "sdf", "inchikey"]
    data: str


class AtomPosition(BaseModel):
    x: float
    y: float
    z: float
    element: str


class MoleculeStructure(BaseModel):
    svg_2d: str
    mol_block_3d: str
    formula: str
    molecular_weight: float
    inchi: str
    inchikey: str | None  # Added for PDF display
    smiles_canonical: str
    input_format: str  # Track original input format
    input_data: str  # Track original input data


class Peak(BaseModel):
    mz: float
    relative_intensity: float
    fragment_smiles: str
    fragment_svg_2d: str
    fragment_mol_block_3d: str
    fragment_formula: str
    fragment_mw: float
    annotation: str
    peak_number: int


class SpectrumResponse(BaseModel):
    molecule: MoleculeStructure
    peaks: list[Peak]
    base_peak_mz: float


class PDFRequest(BaseModel):
    molecule_name: Optional[str] = None
    spectrum_response: SpectrumResponse
