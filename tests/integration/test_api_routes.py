import pytest
from httpx import ASGITransport, AsyncClient

from app.main import create_app


@pytest.fixture
async def async_client():
    app = create_app()
    async with AsyncClient(
        transport=ASGITransport(app=app),
        base_url="http://test",
    ) as client:
        yield client


class TestParseEndpoint:
    async def test_parse_valid_smiles(self, async_client, caffeine_smiles):
        resp = await async_client.post("/api/parse", json={
            "format": "smiles",
            "data": caffeine_smiles,
        })
        assert resp.status_code == 200
        data = resp.json()
        assert "svg_2d" in data
        assert "mol_block_3d" in data
        assert data["formula"] == "C8H10N4O2"
        assert abs(data["molecular_weight"] - 194.19) < 0.5

    async def test_parse_invalid_smiles_returns_422(self, async_client):
        resp = await async_client.post("/api/parse", json={
            "format": "smiles",
            "data": "INVALID!!!",
        })
        assert resp.status_code == 422

    async def test_parse_unknown_format_returns_422(self, async_client, caffeine_smiles):
        resp = await async_client.post("/api/parse", json={
            "format": "xyz",
            "data": caffeine_smiles,
        })
        assert resp.status_code == 422


class TestPredictEndpoint:
    async def test_predict_returns_peaks(self, async_client, caffeine_smiles):
        resp = await async_client.post("/api/predict", json={
            "format": "smiles",
            "data": caffeine_smiles,
        })
        assert resp.status_code == 200
        data = resp.json()
        assert "peaks" in data
        assert len(data["peaks"]) >= 3
        assert "molecule" in data

    async def test_predict_base_peak_100(self, async_client, caffeine_smiles):
        resp = await async_client.post("/api/predict", json={
            "format": "smiles",
            "data": caffeine_smiles,
        })
        data = resp.json()
        intensities = [p["relative_intensity"] for p in data["peaks"]]
        assert max(intensities) == pytest.approx(100.0, abs=0.01)

    async def test_predict_peaks_have_structures(self, async_client, caffeine_smiles):
        resp = await async_client.post("/api/predict", json={
            "format": "smiles",
            "data": caffeine_smiles,
        })
        data = resp.json()
        for peak in data["peaks"]:
            assert "<svg" in peak["fragment_svg_2d"]
            assert "M  END" in peak["fragment_mol_block_3d"]
            assert peak["peak_number"] > 0

    async def test_predict_gaba(self, async_client, gaba_smiles):
        resp = await async_client.post("/api/predict", json={
            "format": "smiles",
            "data": gaba_smiles,
        })
        assert resp.status_code == 200

    async def test_predict_testosterone(self, async_client, testosterone_smiles):
        resp = await async_client.post("/api/predict", json={
            "format": "smiles",
            "data": testosterone_smiles,
        })
        assert resp.status_code == 200
        data = resp.json()
        assert len(data["peaks"]) >= 3


class TestExportPdfEndpoint:
    async def test_export_returns_pdf(self, async_client, caffeine_smiles):
        pred_resp = await async_client.post("/api/predict", json={
            "format": "smiles",
            "data": caffeine_smiles,
        })
        spectrum = pred_resp.json()
        resp = await async_client.post("/api/export-pdf", json={
            "molecule_name": "Caffeine",
            "spectrum_response": spectrum,
        })
        assert resp.status_code == 200
        assert "application/pdf" in resp.headers.get("content-type", "")
        assert resp.content[:4] == b"%PDF"


class TestOligoParseEndpoint:
    async def test_parse_oligo_dna(self, async_client):
        resp = await async_client.post("/api/parse-oligo", json={
            "sequence": "ATCGAT",
            "polymer_type": "DNA",
            "modifications": [],
        })
        assert resp.status_code == 200
        data = resp.json()
        assert data["sequence_5_to_3"] == "ATCGAT"
        assert data["length"] == 6
        assert data["polymer_type"] == "DNA"
        assert data["molecular_weight"] > 1700

    async def test_parse_oligo_invalid_base_422(self, async_client):
        resp = await async_client.post("/api/parse-oligo", json={
            "sequence": "ATCX",
            "polymer_type": "DNA",
            "modifications": [],
        })
        assert resp.status_code == 422


class TestOligoPredictEndpoint:
    async def test_predict_oligo_returns_peaks(self, async_client):
        resp = await async_client.post("/api/predict-oligo", json={
            "sequence": "ATCGAT",
            "polymer_type": "DNA",
            "modifications": [],
        })
        assert resp.status_code == 200
        data = resp.json()
        assert "peaks" in data
        assert len(data["peaks"]) >= 5
        assert data["molecule"]["sequence_5_to_3"] == "ATCGAT"
        w_peaks = [p for p in data["peaks"] if p["ion_series"] == "w"]
        ab_peaks = [p for p in data["peaks"] if p["ion_series"] == "a-B"]
        assert len(w_peaks) >= 1
        assert len(ab_peaks) >= 1
        for p in data["peaks"]:
            assert "ion_label" in p
            assert "sequence_covered" in p
            assert p["charge"] == 1


class TestExportPdfOligoEndpoint:
    async def test_export_oligo_returns_pdf(self, async_client):
        pred_resp = await async_client.post("/api/predict-oligo", json={
            "sequence": "ATCGAT",
            "polymer_type": "DNA",
            "modifications": [],
        })
        spectrum = pred_resp.json()
        resp = await async_client.post("/api/export-pdf-oligo", json={
            "molecule_name": "Test 6-mer",
            "spectrum_response": spectrum,
        })
        assert resp.status_code == 200
        assert "application/pdf" in resp.headers.get("content-type", "")
        assert resp.content[:4] == b"%PDF"
