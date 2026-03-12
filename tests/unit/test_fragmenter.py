import pytest
from app.core.fragmenter import fragment_molecule


class TestFragmentMolecule:
    def test_caffeine_produces_fragments(self, caffeine_mol):
        frags = fragment_molecule(caffeine_mol)
        assert len(frags) >= 3

    def test_molecular_ion_always_present(self, caffeine_mol):
        frags = fragment_molecule(caffeine_mol)
        mzs = [f.mz for f in frags]
        assert any(abs(mz - 194.08) < 0.5 for mz in mzs)

    def test_all_fragments_have_valid_mol(self, caffeine_mol):
        from rdkit import Chem
        frags = fragment_molecule(caffeine_mol)
        for f in frags:
            assert f.mol is not None

    def test_intensities_normalized(self, caffeine_mol):
        from app.core.spectrum_builder import build_spectrum
        frags = fragment_molecule(caffeine_mol)
        peaks = build_spectrum(caffeine_mol, frags)
        intensities = [p.relative_intensity for p in peaks]
        assert max(intensities) == pytest.approx(100.0, abs=0.1)

    def test_gaba_fragmentation(self):
        from app.core.molecule_parser import parse_smiles
        mol = parse_smiles("NCCCC(O)=O")
        frags = fragment_molecule(mol)
        assert len(frags) >= 2

    def test_testosterone_fragmentation(self):
        from app.core.molecule_parser import parse_smiles
        mol = parse_smiles("CC34CCC1C(C3CCC4=O)CCC2=CC(=O)CCC12C")
        frags = fragment_molecule(mol)
        assert len(frags) >= 3
