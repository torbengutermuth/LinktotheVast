"""About: what the data are, where they come from, and under which licences."""

from __future__ import annotations

import streamlit as st

from common import has_table, licensed, public_mode, query, scalar, sidebar

db = sidebar()
st.title("About LinktotheVast")

st.markdown(
    """
LinktotheVast links **activity entries** (measured affinities from ChEMBL, BindingDB and
PDBbind) to **structure entries** (ligands in PDB structures). A pair is linked when the
molecules are linked (identical, processed identical, stereo subset, stereo-different, shared
scaffold, or similar: a Tanimoto coefficient of at least 0.5) **and** the targets are
linked (BLAST, at least 90 % identity over 70 % of the shorter sequence). For each link
the binding site is compared residue by residue, so mutations near the ligand are visible.
"""
)

info = query(db, "SELECT side, key, value FROM core.build_info")
get = {(r.side, r.key): r.value for r in info.itertuples()}
versions = {
    "PDB": get.get(("structure", "pdb_release")),
    "ChEMBL": get.get(("activity", "chembl_version")),
    "BindingDB": get.get(("activity", "bindingdb_release")),
    "PDBbind": get.get(("activity", "pdbbind_release")) if licensed() else None,
    "UniProt": None,
}
if has_table(db, "uniprot_staging", "load_info"):
    versions["UniProt"] = scalar(
        db, "SELECT value FROM uniprot_staging.load_info WHERE key = 'release'"
    )

st.subheader("Data sources and licences")
rows = [
    (
        "PDB",
        versions["PDB"],
        "[CC0 1.0](https://www.wwpdb.org/about/usage-policies)",
        "Ligands, chains and sequences of the wwPDB archive, ligand–chain contacts from "
        "the [RCSB PDB](https://www.rcsb.org) API.",
    ),
    (
        "ChEMBL",
        versions["ChEMBL"],
        "[CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/)",
        "Activities, assays, documents, molecules and targets from "
        "[ChEMBL](https://www.ebi.ac.uk/chembl/) (EMBL-EBI). Data derived from ChEMBL are "
        "shared under the same licence.",
    ),
    (
        "BindingDB",
        versions["BindingDB"],
        "[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)",
        "Measurements from [BindingDB](https://www.bindingdb.org) that ChEMBL did not "
        "import (BindingDB's ChEMBL rows are left out; their source is ChEMBL).",
    ),
    (
        "UniProt",
        versions["UniProt"],
        "[CC BY 4.0](https://www.uniprot.org/help/license)",
        "Sequences of the UniProt entries annotated to targets (by ChEMBL, BindingDB, and "
        "[SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/) for PDB chains), from "
        "[UniProt](https://www.uniprot.org) (The UniProt Consortium), for the differences "
        "in UniProt numbering on the PDB entry page.",
    ),
    (
        "PDBbind",
        versions["PDBbind"] or "–",
        "[not redistributable](http://www.pdbbind.org.cn)",
        "Affinities of PDB complexes. Shown only to registered users who may use PDBbind."
        if public_mode()
        else "Affinities of PDB complexes. Not to be shared outside the licence.",
    ),
]
st.markdown(
    "| Source | Version | Licence | Used for |\n|---|---|---|---|\n"
    + "\n".join(f"| {s} | {v or '–'} | {lic} | {use} |" for s, v, lic, use in rows)
)
st.markdown(
    """
If you use data from this site, cite the original sources as their websites ask, and keep the
licence terms: attribution for ChEMBL and BindingDB, share-alike for ChEMBL-derived data.

Software: [RDKit](https://www.rdkit.org) (BSD), the
[ChEMBL structure pipeline](https://github.com/chembl/ChEMBL_Structure_Pipeline) (MIT),
[BLAST+](https://blast.ncbi.nlm.nih.gov) (public domain), [Streamlit](https://streamlit.io),
[PostgreSQL](https://www.postgresql.org). The 3D view on the PDB entry page is
[PDBe Mol*](https://github.com/molstar/pdbe-molstar) (Apache-2.0), built on
[Mol*](https://molstar.org) (MIT; D. Sehnal et al., *Nucleic Acids Res.* 2021, 49, W431),
served from this site; the coordinates come from [PDBe](https://www.ebi.ac.uk/pdbe/).
"""
)

if public_mode():
    st.subheader("PDBbind and logins")
    st.markdown(
        """
PDBbind's licence does not allow redistribution, so everything that comes from PDBbind
(its affinities, the molecules and targets made from them, and their links) is hidden from
anonymous visitors: they read a copy of the tables without those rows. Registered users who
may use PDBbind see them after logging in (sidebar). Everything else is open to all.
"""
    )

st.subheader("No warranty")
st.markdown(
    "The links are computed automatically and can be wrong. Check the original entries "
    "before relying on a link, and report problems to the maintainers."
)
