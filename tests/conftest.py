import pytest
from fastapi.testclient import TestClient
from rdkit import Chem
from rdkit.Chem import AllChem

from app.main import create_app


@pytest.fixture(scope="session")
def client():
    app = create_app()
    with TestClient(app) as c:
        yield c


@pytest.fixture
def caffeine_smiles():
    return "Cn1cnc2c1c(=O)n(c(=O)n2C)C"


@pytest.fixture
def caffeine_mol(caffeine_smiles):
    from app.core.molecule_parser import parse_molecule
    return parse_molecule("smiles", caffeine_smiles)


@pytest.fixture
def gaba_smiles():
    return "NCCCC(O)=O"


@pytest.fixture
def testosterone_smiles():
    return "CC34CCC1C(C3CCC4=O)CCC2=CC(=O)CCC12C"


@pytest.fixture
def caffeine_sdf():
    # Valid MOL block: generate once with RDKit (ethanol) for SDF parse tests
    mol = Chem.MolFromSmiles("CCO")
    mol = Chem.AddHs(mol)
    AllChem.Compute2DCoords(mol)
    return Chem.MolToMolBlock(mol)


@pytest.fixture
def caffeine_inchikey():
    return "RYYVLZVUVIJVGH-UHFFFAOYSA-N"
