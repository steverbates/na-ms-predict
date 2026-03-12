from app.core.structure_renderer import mol_to_svg, mol_to_mol_block


class TestMolToSvg:
    def test_returns_svg_string(self, caffeine_mol):
        svg = mol_to_svg(caffeine_mol)
        assert isinstance(svg, str)
        assert "<svg" in svg
        assert "</svg>" in svg

    def test_custom_dimensions(self, caffeine_mol):
        svg = mol_to_svg(caffeine_mol, width=400, height=300)
        assert "400" in svg
        assert "300" in svg

    def test_fragment_svg(self, caffeine_mol):
        from rdkit import Chem
        fragment = Chem.MolFromSmiles("c1cncnc1")
        svg = mol_to_svg(fragment)
        assert "<svg" in svg


class TestMolToMolBlock:
    def test_returns_string(self, caffeine_mol):
        block = mol_to_mol_block(caffeine_mol)
        assert isinstance(block, str)

    def test_contains_mol_markers(self, caffeine_mol):
        block = mol_to_mol_block(caffeine_mol)
        assert "M  END" in block

    def test_has_3d_coordinates(self, caffeine_mol):
        block = mol_to_mol_block(caffeine_mol)
        lines = block.split("\n")
        coord_lines = [l for l in lines if l.count(".") >= 3 and len(l.strip()) > 20]
        assert len(coord_lines) > 0
