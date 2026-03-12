import pytest
from rdkit import Chem
from app.core.molecule_parser import parse_smiles, parse_sdf, parse_molecule
from app.utils.exceptions import MoleculeParseError


class TestParseSmiles:
    def test_valid_caffeine(self, caffeine_smiles):
        mol = parse_smiles(caffeine_smiles)
        assert mol is not None
        assert isinstance(mol, Chem.Mol)

    def test_adds_hydrogens(self, caffeine_smiles):
        mol = parse_molecule("smiles", caffeine_smiles)
        mol_no_h = Chem.MolFromSmiles(caffeine_smiles)
        assert mol.GetNumAtoms() > mol_no_h.GetNumAtoms()

    def test_generates_3d_conformer(self, caffeine_smiles):
        mol = parse_molecule("smiles", caffeine_smiles)
        assert mol.GetNumConformers() >= 1

    def test_invalid_smiles_raises(self):
        with pytest.raises(MoleculeParseError):
            parse_smiles("not_a_smiles_string!!!!")

    def test_empty_smiles_raises(self):
        with pytest.raises(MoleculeParseError):
            parse_smiles("")

    def test_gaba(self, gaba_smiles):
        mol = parse_smiles(gaba_smiles)
        assert mol is not None

    def test_testosterone(self, testosterone_smiles):
        mol = parse_smiles(testosterone_smiles)
        assert mol is not None

    def test_molecular_formula_caffeine(self, caffeine_smiles):
        from app.utils.mol_utils import get_formula
        mol = parse_smiles(caffeine_smiles)
        formula = get_formula(mol)
        assert formula == "C8H10N4O2"


class TestParseSdf:
    def test_valid_sdf(self, caffeine_sdf):
        mol = parse_sdf(caffeine_sdf)
        assert mol is not None

    def test_invalid_sdf_raises(self):
        with pytest.raises(MoleculeParseError):
            parse_sdf("garbage_sdf_data")


class TestParseMolecule:
    def test_dispatch_smiles(self, caffeine_smiles):
        mol = parse_molecule("smiles", caffeine_smiles)
        assert mol is not None

    def test_dispatch_sdf(self, caffeine_sdf):
        mol = parse_molecule("sdf", caffeine_sdf)
        assert mol is not None

    def test_unknown_format_raises(self, caffeine_smiles):
        with pytest.raises(MoleculeParseError):
            parse_molecule("xyz_format", caffeine_smiles)

    @pytest.mark.skip(reason="InChIKey requires network")
    def test_inchikey_requires_network(self, caffeine_inchikey):
        pytest.importorskip("pubchempy")
        mol = parse_molecule("inchikey", caffeine_inchikey)
        assert mol is not None
