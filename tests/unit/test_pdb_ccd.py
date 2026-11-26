"""CCD streaming parser, on real CCD blocks (STI, ZN, CAU, HOH)."""

import gzip

from bioactivity_linker.ingestion.sources.pdb import ccd


def test_iter_components_parses_real_blocks(fixtures_dir):
    components = {c.row["comp_id"]: c for c in ccd.iter_components(
        fixtures_dir / "pdb" / "components_sample.cif")}
    assert set(components) == {"STI", "ZN", "CAU", "HOH"}

    sti = components["STI"].row
    assert sti["type"] == "NON-POLYMER"
    assert sti["formula"] == "C29 H31 N7 O"
    assert sti["n_heavy_atoms"] == 37
    assert sti["inchikey"] == "KTUFNOKKBVMGRW-UHFFFAOYSA-N"
    assert sti["smiles"].startswith("Cc1ccc")
    assert sti["formula_weight"] > 490
    assert sti["cif_block"].startswith("data_STI")

    zn = components["ZN"].row
    assert zn["formal_charge"] == 2
    assert zn["n_atoms"] == 1 and zn["n_heavy_atoms"] == 1

    cau_descriptors = components["CAU"].descriptors
    assert {d["type"] for d in cau_descriptors} >= {"SMILES", "SMILES_CANONICAL", "InChI",
                                                     "InChIKey"}
    assert all(d["comp_id"] == "CAU" for d in cau_descriptors)


def test_iter_cif_blocks_handles_gzip_and_text_fields(tmp_path):
    text = (
        "data_AAA\n_chem_comp.id AAA\n_chem_comp.name\n;\ndata_NOT_A_BLOCK inside text\n;\n"
        "data_BBB\n_chem_comp.id BBB\n_chem_comp.name 'second one'\n"
    )
    path = tmp_path / "c.cif.gz"
    path.write_bytes(gzip.compress(text.encode()))
    blocks = list(ccd.iter_cif_blocks(path))
    assert len(blocks) == 2
    rows = [ccd.parse_component(b).row for b in blocks]
    assert [r["comp_id"] for r in rows] == ["AAA", "BBB"]
    assert rows[0]["name"].strip() == "data_NOT_A_BLOCK inside text"
    assert rows[1]["name"] == "second one"
    assert rows[1]["smiles"] is None and rows[1]["n_atoms"] == 0
