import pytest
from app.core.pdf_exporter import generate_report
from app.api.schemas import MoleculeStructure, SpectrumResponse


class TestGenerateReport:
    def test_returns_bytes(self, caffeine_mol):
        from app.core.fragmenter import fragment_molecule
        from app.core.spectrum_builder import build_spectrum
        from app.core.structure_renderer import mol_to_svg, mol_to_mol_block
        from app.utils.mol_utils import get_formula, get_molecular_weight

        frags = fragment_molecule(caffeine_mol)
        peaks = build_spectrum(caffeine_mol, frags)
        mol_struct = MoleculeStructure(
            svg_2d=mol_to_svg(caffeine_mol),
            mol_block_3d=mol_to_mol_block(caffeine_mol),
            formula=get_formula(caffeine_mol),
            molecular_weight=get_molecular_weight(caffeine_mol),
            inchi="",
            inchikey=None,
            smiles_canonical="",
            input_format="smiles",
            input_data="CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
        )
        spectrum = SpectrumResponse(
            molecule=mol_struct,
            peaks=peaks,
            base_peak_mz=max(peaks, key=lambda p: p.relative_intensity).mz if peaks else 0.0,
        )
        pdf_bytes = generate_report(spectrum, molecule_name="Caffeine")
        assert isinstance(pdf_bytes, bytes)
        assert len(pdf_bytes) > 1000

    def test_pdf_starts_with_header(self, caffeine_mol):
        from app.core.fragmenter import fragment_molecule
        from app.core.spectrum_builder import build_spectrum
        from app.core.structure_renderer import mol_to_svg, mol_to_mol_block
        from app.utils.mol_utils import get_formula, get_molecular_weight

        frags = fragment_molecule(caffeine_mol)
        peaks = build_spectrum(caffeine_mol, frags)
        mol_struct = MoleculeStructure(
            svg_2d=mol_to_svg(caffeine_mol),
            mol_block_3d=mol_to_mol_block(caffeine_mol),
            formula=get_formula(caffeine_mol),
            molecular_weight=get_molecular_weight(caffeine_mol),
            inchi="",
            inchikey=None,
            smiles_canonical="",
            input_format="smiles",
            input_data="CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
        )
        spectrum = SpectrumResponse(
            molecule=mol_struct,
            peaks=peaks,
            base_peak_mz=max(peaks, key=lambda p: p.relative_intensity).mz if peaks else 0.0,
        )
        pdf_bytes = generate_report(spectrum, molecule_name="Caffeine")
        assert pdf_bytes[:4] == b"%PDF"
