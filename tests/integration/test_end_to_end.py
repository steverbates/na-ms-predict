"""Full pipeline tests from raw input to PDF."""

import pytest
import time


class TestFullPipeline:
    def test_caffeine_full_pipeline(self, client):
        parse_resp = client.post("/api/parse", json={
            "format": "smiles",
            "data": "Cn1cnc2c1c(=O)n(c(=O)n2C)C",
        })
        assert parse_resp.status_code == 200
        mol_data = parse_resp.json()
        assert mol_data["formula"] == "C8H10N4O2"

        pred_resp = client.post("/api/predict", json={
            "format": "smiles",
            "data": "Cn1cnc2c1c(=O)n(c(=O)n2C)C",
        })
        assert pred_resp.status_code == 200
        spectrum = pred_resp.json()
        assert len(spectrum["peaks"]) >= 3
        assert spectrum["base_peak_mz"] > 0

        export_resp = client.post("/api/export-pdf", json={
            "molecule_name": "Caffeine",
            "spectrum_response": spectrum,
        })
        assert export_resp.status_code == 200
        assert export_resp.content[:4] == b"%PDF"

    def test_aspartame_full_pipeline(self, client):
        smiles = "COC(=O)C(Cc1ccccc1)NC(=O)C(N)CC(O)=O"
        pred_resp = client.post("/api/predict", json={"format": "smiles", "data": smiles})
        assert pred_resp.status_code == 200
        data = pred_resp.json()
        mzs = [p["mz"] for p in data["peaks"]]
        assert any(abs(mz - 91) < 1.0 for mz in mzs) or len(mzs) >= 3


class TestEdgeCases:
    def test_very_small_molecule(self, client):
        resp = client.post("/api/predict", json={"format": "smiles", "data": "C"})
        assert resp.status_code == 200

    def test_molecule_with_only_neutral_losses(self, client):
        resp = client.post("/api/predict", json={"format": "smiles", "data": "CC(O)=O"})
        assert resp.status_code == 200
        data = resp.json()
        assert len(data["peaks"]) >= 2

    def test_large_molecule_performance(self, client):
        smiles = "CCC1OC(=O)C(CC(CC(C(C(C(C(=O)OC(CC(=O)C(C(C1OC2CC(CC(O2)C)N(C)C)O)C)C)C)O)OC3C(C(CC(O3)C)O)(C)OC)C)C)O"
        start = time.time()
        resp = client.post("/api/predict", json={"format": "smiles", "data": smiles})
        elapsed = time.time() - start
        assert resp.status_code == 200
        assert elapsed < 30.0

    def test_unicode_molecule_name_in_pdf(self, client):
        pred_resp = client.post("/api/predict", json={
            "format": "smiles",
            "data": "NCCCC(O)=O",
        })
        spectrum = pred_resp.json()
        export_resp = client.post("/api/export-pdf", json={
            "molecule_name": "γ-Aminobutyric acid (GABA)",
            "spectrum_response": spectrum,
        })
        assert export_resp.status_code == 200


class TestErrorConditions:
    def test_empty_smiles(self, client):
        resp = client.post("/api/predict", json={"format": "smiles", "data": ""})
        assert resp.status_code in (400, 422)

    def test_smiles_with_invalid_valence(self, client):
        resp = client.post("/api/predict", json={"format": "smiles", "data": "C(C)(C)(C)(C)C"})
        assert resp.status_code != 500

    def test_missing_format_field(self, client):
        resp = client.post("/api/predict", json={"data": "CCC"})
        assert resp.status_code == 422

    def test_missing_data_field(self, client):
        resp = client.post("/api/predict", json={"format": "smiles"})
        assert resp.status_code == 422

    def test_malformed_json(self, client):
        resp = client.post(
            "/api/predict",
            content=b"not json",
            headers={"Content-Type": "application/json"},
        )
        assert resp.status_code == 422

    def test_sdf_with_no_atoms(self, client):
        resp = client.post("/api/predict", json={
            "format": "sdf",
            "data": "\n\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n",
        })
        assert resp.status_code in (400, 422)
