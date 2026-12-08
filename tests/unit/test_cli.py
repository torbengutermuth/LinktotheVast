"""CLI wiring: download → load → status, without network access."""

import json
from pathlib import Path

from typer.testing import CliRunner

from linktothevast.cli import app
from linktothevast.ingestion.http import RetryPolicy, make_client
from linktothevast.ingestion.sources import chembl
from linktothevast.ingestion.sources.pdb import download as pdb_download

runner = CliRunner()


def test_help():
    result = runner.invoke(app, ["--help"])
    assert result.exit_code == 0
    assert "download" in result.output and "load" in result.output


def test_pdb_download_load_status(tmp_path, monkeypatch, pdb_transport):
    monkeypatch.setattr(pdb_download, "make_client", lambda: make_client(transport=pdb_transport))
    data_dir = str(tmp_path)

    result = runner.invoke(
        app, ["download", "pdb", "--data-dir", data_dir, "--release", "r1", "--no-progress"]
    )
    assert result.exit_code == 0, result.output
    assert "ligands: complete" in result.output

    result = runner.invoke(app, ["load", "pdb", "--data-dir", data_dir, "--sqlite"])
    assert result.exit_code == 0, result.output
    assert "ligand_instances:" in result.output
    assert (tmp_path / "pdb" / "r1" / "pdb.sqlite").is_file()

    result = runner.invoke(app, ["status", "--data-dir", data_dir])
    assert result.exit_code == 0
    assert "pdb r1: complete" in result.output
    assert "database: complete" in result.output


def test_pdb_download_exits_nonzero_when_incomplete(tmp_path, monkeypatch):
    import httpx

    failing = httpx.MockTransport(
        lambda request: (
            httpx.Response(200, json=["1ABC"]) if request.method == "GET" else httpx.Response(500)
        )
    )
    monkeypatch.setattr(pdb_download, "make_client", lambda: make_client(transport=failing))
    monkeypatch.setattr(
        "linktothevast.ingestion.sources.pdb.ligands.GRAPHQL_RETRY",
        RetryPolicy(attempts=1, sleep=lambda _s: None),
    )
    result = runner.invoke(
        app,
        [
            "download",
            "pdb",
            "--data-dir",
            str(tmp_path),
            "--release",
            "r1",
            "--part",
            "ligands",
            "--no-progress",
        ],
    )
    assert result.exit_code == 1
    assert "1 entries failed" in result.output


def test_load_without_download_fails(tmp_path):
    result = runner.invoke(app, ["load", "pdb", "--data-dir", str(tmp_path), "--sqlite"])
    assert result.exit_code == 1
    assert "No PDB release found" in result.output


def test_load_pdb_needs_a_database(tmp_path):
    result = runner.invoke(app, ["load", "pdb", "--data-dir", str(tmp_path)])
    assert result.exit_code == 1
    assert "DATABASE_URL" in result.output


def test_load_pdb_uses_database_url_from_environment(tmp_path, monkeypatch):
    from linktothevast.ingestion.sources import pdb

    (tmp_path / "pdb" / "r1").mkdir(parents=True)
    (tmp_path / "pdb" / "r1" / "manifest.json").write_text("{}")
    seen = {}

    def fake_load(release_dir, *, database_url):
        seen.update(release_dir=release_dir, database_url=database_url)
        return "somewhere", {"entries": 3}

    monkeypatch.setattr(pdb, "load_pdb", fake_load)
    monkeypatch.setenv("DATABASE_URL", "postgresql+psycopg://u:p@localhost/linker")
    result = runner.invoke(app, ["load", "pdb", "--data-dir", str(tmp_path)])
    assert result.exit_code == 0, result.output
    assert seen == {
        "release_dir": tmp_path / "pdb" / "r1",
        "database_url": "postgresql+psycopg://u:p@localhost/linker",
    }


def test_load_chembl_without_dump_fails(tmp_path, monkeypatch):
    monkeypatch.setenv("DATABASE_URL", "postgresql+psycopg://u:p@localhost/linker")
    result = runner.invoke(app, ["load", "chembl", "--data-dir", str(tmp_path)])
    assert result.exit_code == 1
    assert "download chembl" in result.output


def test_chembl_download_defaults_to_postgresql_dump(tmp_path, monkeypatch):
    seen = {}

    def fake(data_dir, version, *, keep_archive, progress):
        seen.update(data_dir=data_dir, version=version)
        directory = Path(data_dir) / "chembl" / "37"
        return chembl.ChemblDump("37", directory, directory / "chembl_37_postgresql.dmp")

    monkeypatch.setattr(chembl, "download_chembl_dump", fake)
    result = runner.invoke(app, ["download", "chembl", "--data-dir", str(tmp_path)])
    assert result.exit_code == 0, result.output
    assert "chembl_37_postgresql.dmp" in result.output
    assert seen == {"data_dir": tmp_path, "version": None}


def test_chembl_command_uses_data_dir(tmp_path, monkeypatch):
    seen = {}

    def fake(data_dir, version, *, keep_archive, progress):
        seen.update(data_dir=data_dir, version=version, keep_archive=keep_archive)
        return chembl.ChemblRelease(
            "37",
            Path(data_dir) / "chembl" / "37",
            Path(data_dir) / "chembl" / "37" / "chembl_37.db",
        )

    monkeypatch.setattr(chembl, "download_chembl", fake)
    result = runner.invoke(
        app,
        [
            "download",
            "chembl",
            "--data-dir",
            str(tmp_path),
            "--version",
            "37",
            "--format",
            "sqlite",
            "--keep-archive",
        ],
    )
    assert result.exit_code == 0, result.output
    assert seen == {"data_dir": tmp_path, "version": "37", "keep_archive": True}


def test_data_dir_defaults_to_environment(tmp_path, monkeypatch):
    monkeypatch.setenv("DATA_DIR", str(tmp_path / "from-env"))
    (tmp_path / "from-env" / "chembl" / "37").mkdir(parents=True)
    (tmp_path / "from-env" / "chembl" / "37" / "manifest.json").write_text(
        json.dumps(
            {
                "source": "chembl",
                "release": "37",
                "complete": True,
                "items": {"sqlite": {"status": "complete"}},
            }
        )
    )
    result = runner.invoke(app, ["status"])
    assert result.exit_code == 0
    assert "chembl 37: complete" in result.output


def test_cli_defaults_match_the_modules():
    """The CLI duplicates some defaults so that `--help` needs no heavy imports."""
    from linktothevast import cli
    from linktothevast.ingestion.sources.pdbbind import download as pdbbind_download
    from linktothevast.molecules.scaffolds import DEFAULT_MIN_SCAFFOLD_ATOMS
    from linktothevast.sequences import rules, search

    assert cli.DEFAULT_MIN_SCAFFOLD_ATOMS == DEFAULT_MIN_SCAFFOLD_ATOMS
    assert cli.DEFAULT_CHUNK_SIZE == search.DEFAULT_CHUNK_SIZE
    assert cli.STORE_MIN_IDENTITY == rules.STORE_MIN_IDENTITY
    assert cli.STORE_MIN_COVERAGE == rules.STORE_MIN_COVERAGE
    assert cli.DEFAULT_PDBBIND_RELEASE == pdbbind_download.DEFAULT_RELEASE


def test_pdbbind_download_and_status(tmp_path, fixtures_dir):
    """`download pdbbind` registers a hand-downloaded folder; `status` lists it."""
    source = fixtures_dir / "pdbbind"
    result = runner.invoke(
        app, ["download", "pdbbind", "--data-dir", str(tmp_path), "--from", str(source)]
    )
    assert result.exit_code == 0, result.output
    assert "INDEX_general_PL_data: INDEX_general_PL_data.2020" in result.output
    result = runner.invoke(app, ["status", "--data-dir", str(tmp_path)])
    assert "pdbbind 2020: complete" in result.output

    result = runner.invoke(
        app, ["download", "pdbbind", "--data-dir", str(tmp_path), "--from", str(tmp_path / "x")]
    )
    assert result.exit_code == 1 and "does not exist" in result.output


def test_bindingdb_download_from_file_and_status(tmp_path, fixtures_dir):
    """`download bindingdb --from` registers a hand-downloaded archive; `status` lists it."""
    import zipfile

    source = tmp_path / "BindingDB_All_202612_tsv.zip"
    with zipfile.ZipFile(source, "w") as z:
        z.write(fixtures_dir / "bindingdb" / "BindingDB_excerpt.tsv", "BindingDB_All.tsv")
    data = tmp_path / "data"
    result = runner.invoke(
        app, ["download", "bindingdb", "--data-dir", str(data), "--from", str(source)]
    )
    assert result.exit_code == 0, result.output
    assert "BindingDB 202612 downloaded" in result.output
    result = runner.invoke(app, ["status", "--data-dir", str(data)])
    assert "bindingdb 202612: complete" in result.output

    result = runner.invoke(
        app, ["download", "bindingdb", "--data-dir", str(data), "--from", str(tmp_path / "x.zip")]
    )
    assert result.exit_code == 1 and "BindingDB_All_<YYYYMM>_tsv.zip" in result.output


def test_load_bindingdb_without_a_download(tmp_path):
    result = runner.invoke(
        app,
        ["load", "bindingdb", "--data-dir", str(tmp_path), "--database-url", "postgresql://x/y"],
    )
    assert result.exit_code == 1 and "download bindingdb" in result.output
