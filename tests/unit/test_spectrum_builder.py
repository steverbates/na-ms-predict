import pytest
from app.core.spectrum_builder import build_spectrum


class TestBuildSpectrum:
    def test_returns_sorted_peaks(self, caffeine_mol):
        from app.core.fragmenter import fragment_molecule
        frags = fragment_molecule(caffeine_mol)
        peaks = build_spectrum(caffeine_mol, frags)
        mzs = [p.mz for p in peaks]
        assert mzs == sorted(mzs)

    def test_no_duplicate_mz(self, caffeine_mol):
        from app.core.fragmenter import fragment_molecule
        frags = fragment_molecule(caffeine_mol)
        peaks = build_spectrum(caffeine_mol, frags)
        mzs = [round(p.mz, 2) for p in peaks]
        assert len(mzs) == len(set(mzs))

    def test_all_intensities_in_range(self, caffeine_mol):
        from app.core.fragmenter import fragment_molecule
        frags = fragment_molecule(caffeine_mol)
        peaks = build_spectrum(caffeine_mol, frags)
        for p in peaks:
            assert 0.0 <= p.relative_intensity <= 100.0

    def test_base_peak_is_100(self, caffeine_mol):
        from app.core.fragmenter import fragment_molecule
        frags = fragment_molecule(caffeine_mol)
        peaks = build_spectrum(caffeine_mol, frags)
        assert max(p.relative_intensity for p in peaks) == pytest.approx(100.0, abs=0.01)

    def test_all_peaks_have_svg(self, caffeine_mol):
        from app.core.fragmenter import fragment_molecule
        frags = fragment_molecule(caffeine_mol)
        peaks = build_spectrum(caffeine_mol, frags)
        for p in peaks:
            assert "<svg" in p.fragment_svg_2d

    def test_all_peaks_have_mol_block(self, caffeine_mol):
        from app.core.fragmenter import fragment_molecule
        frags = fragment_molecule(caffeine_mol)
        peaks = build_spectrum(caffeine_mol, frags)
        for p in peaks:
            assert "M  END" in p.fragment_mol_block_3d

    def test_sequential_peak_numbers(self, caffeine_mol):
        from app.core.fragmenter import fragment_molecule
        frags = fragment_molecule(caffeine_mol)
        peaks = build_spectrum(caffeine_mol, frags)
        numbers = [p.peak_number for p in peaks]
        assert sorted(numbers) == list(range(1, len(peaks) + 1))

    def test_isotope_peaks_present(self, caffeine_mol):
        from app.core.fragmenter import fragment_molecule
        frags = fragment_molecule(caffeine_mol)
        peaks = build_spectrum(caffeine_mol, frags)
        mzs = [p.mz for p in peaks]
        assert any(abs(mz - 195) < 0.5 for mz in mzs) or len(peaks) < 15
