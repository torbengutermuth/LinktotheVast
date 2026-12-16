"""Write paper/numbers.tex: every number of the manuscript as a LaTeX command.

Usage: uv run python paper/make_numbers.py [build_dir]   (default data/builds/paper_2026-12-15)

Reads the JSON files the scripts in paper/analysis/ write into the build directory:

- run_numbers_linker.json        run_numbers.py: core.build_info, derived.run_info, counts
- compare_sources_linker.json    compare_sources.py: source-independent units, X-ray subset,
                                 BioChemGraph pairs
- compare_triplets_linker.json   compare_triplets.py: ActivityFinder and BioChemGraph triplets
- validation_linker.json         validation.py: PDBbind and BindingDB as validation sets
- pdbbind_chembl_values/summary.json   pdbbind_chembl_values.py: value agreement
- diversity.json                 diversity.py: the d* macros of the Diversity section
- venn_five_linker.json          venn_five.py: the five-set Venn diagram (vn* macros)

Numbers that come from outside a script (parameters in src/linktothevast, the ActivityFinder
paper, timings from the run log, historical runs) are set in this file, each with its source.
numbers-diversity.tex is written by make_diversity_numbers.py.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

BUILD = Path(sys.argv[1] if len(sys.argv) > 1 else "data/builds/paper_2026-12-15")
OUT = Path(__file__).with_name("numbers.tex")


def load(name: str) -> dict:
    return json.loads((BUILD / name).read_text())


def n(value: int | float) -> str:
    """12345 -> 12{,}345 (integers with a thin thousands separator)."""
    return f"{round(value):,}".replace(",", "{,}")


def pct(part: float, whole: float, digits: int = 0) -> str:
    return f"{100 * part / whole:.{digits}f}\\,\\%"


def gain(after: float, before: float, digits: int = 0) -> str:
    return f"+{100 * (after - before) / before:.{digits}f}\\,\\%"


def row(rows: list[dict], **match) -> dict:
    found = [r for r in rows if all(r.get(k) == v for k, v in match.items())]
    if len(found) != 1:
        raise KeyError(f"{match}: {len(found)} rows")
    return found[0]


def main() -> None:
    run = load("run_numbers_linker.json")
    cmp_ = load("compare_sources_linker.json")
    tri = load("compare_triplets_linker.json")
    val = load("validation_linker.json")
    pcv = load("pdbbind_chembl_values/summary.json")
    bi = {(r["side"], r["key"]): r["value"] for r in run["build_info"]}
    ri = {(r["component"], r["key"]): r["value"] for r in run["run_info"]}
    act = lambda key: int(bi[("activity", key)])  # noqa: E731
    st = lambda key: int(bi[("structure", key)])  # noqa: E731

    m: dict[str, str] = {}
    sec: list[tuple[str, list[str]]] = []

    def section(title: str) -> None:
        sec.append((title, []))

    def put(name: str, value: str, note: str = "") -> None:
        if name in m:
            raise ValueError(f"{name} twice")
        m[name] = value
        sec[-1][1].append(name + (f"  % {note}" if note else ""))

    # ------------------------------------------------------------------ inputs
    section("inputs [run: core.build_info, pdb_staging.load_info, uniprot_staging.load_info]")
    put("pdbRelease", bi[("structure", "pdb_release")])
    put("chemblVersion", bi[("activity", "chembl_version")].removeprefix("ChEMBL_"))
    put("bindingdbRelease", bi[("activity", "bindingdb_release")])
    put("pdbbindRelease", "v2020.R1")
    put("siftsRelease", "2026-12-06", "SIFTS file of the download day (load_info.sifts_release)")
    put("uniprotRelease", "2026\\_04")
    put("dataRelease", bi[("activity", "data_release")])
    put("rdkitVersion", "2026.09.2")
    put("blastVersion", ri[("sequence_alignments", "blast_version")])
    put("nPdbEntries", n(run["pdb_entries"]))
    put("nPdbEntriesWithLigand", n(run["pdb_entries_with_ligand"]), "RCSB non-polymer instance")
    put("nStructurePdbEntries", n(run["structure_pdb_entries"]))
    put("nStructureMolecules", n(st("n_structure_molecules")))
    put("nStructureCcdCodes", n(st("n_structure_molecule_sources")))
    put("nStructureSequences", n(st("n_structure_sequences")))
    put("nStructureTargets", n(st("n_structure_targets")))
    put("nStructureEntries", n(st("n_structure_entries")))
    put("nLigandCopies", n(st("n_structure_ligand_instances")))
    put("nActivityMolecules", n(act("n_activity_molecules")))
    put("nActivitySourceMolecules", n(act("n_activity_molecule_sources")))
    put("nActivityTargets", n(act("n_activity_targets")))
    put("nActivitySequences", n(act("n_activity_sequences")))
    put("nActivityEntries", n(act("n_activity_entries")))
    put("nChemblEntries", n(run["chembl_entries"]))
    put("nChemblMolecules", n(run["chembl_molecules"]))
    put("nChemblTargets", n(run["chembl_targets"]))
    put("nChemblVariantTargets", n(run["chembl_variant_targets"]))
    put(
        "nChemblRacemicCompounds",
        n(316),
        "chembl_37: molecule_dictionary.chirality = 0 with '@' in canonical_smiles (D19)",
    )
    put("nCounterionParts", n(act("counterion_parts")))
    put("nUnwantedParts", n(act("unwanted_parts")))
    put("nSaltList", "168", "chembl_structure_pipeline 1.2.4 salts.smi + solvents.smi (D12)")
    put("nCaseNineteenGroups", "14", "docs/cases.md case 19, D19 fourth step")
    put("nPdbbindLines", n(act("n_pdbbind_lines")))
    put("nPdbbindEntries", n(act("n_pdbbind_activity_entries")))
    put("nPdbbindMolecules", n(act("n_pdbbind_activity_molecules")))
    put("nPdbbindTargets", n(act("n_pdbbind_activity_targets")))
    put("nPdbbindPeptides", n(act("n_pdbbind_skipped_peptide")))
    kept = act("n_bindingdb_lines")
    left_out = act("n_bindingdb_chembl_lines_left_out")
    put("nBindingdbLines", n(kept + left_out))
    put("nBindingdbChemblLines", n(left_out))
    put("nBindingdbKeptLines", n(kept))
    put("nBindingdbEntries", n(act("n_bindingdb_activity_entries")))
    put("nBindingdbMolecules", n(act("n_bindingdb_activity_molecules")))
    put("nBindingdbTargets", n(act("n_bindingdb_activity_targets")))
    put("nBindingdbStereoLines", n(637366), "[bdb] report section 6, release 202612")
    put("nBindingdbRelLines", n(216992), "[bdb] report section 6")

    # ------------------------------------------------------------------ linking
    section("linking [run: derived.run_info]")
    put("nBlastStructureSeqs", n(int(ri[("sequence_alignments", "n_structure_sequences")])))
    put("nBlastActivitySeqs", n(int(ri[("sequence_alignments", "n_activity_sequences")])))
    put("nBlastHits", n(int(ri[("sequence_alignments", "n_hits")])))
    put("nSequenceMatches", n(int(ri[("sequence_alignments", "n_matches")])))
    put("nLinkedSequencePairs", n(int(ri[("target_links", "n_linked_sequence_pairs")])))
    put("nLinkedPairsChained", n(run["linked_pairs_chained"]), "more than one HSP")
    put("nLinkedPairsOnlyChained", n(run["linked_pairs_only_chained"]), "not with the best HSP")
    # [run 2026-12-10] compare_triplets.py before the D3 amendment (best single HSP):
    # BioChemGraph triplets missed with identity >= 90 % and coverage < 70 %.
    put("bcgMissCoverageBestHsp", n(860), "best single HSP, data/builds/paper_2026-12-10")
    put("nTargetLinks", n(int(ri[("target_links", "n_target_links")])))
    put("nLinkedStructureTargets", n(int(ri[("target_links", "n_linked_structure_targets")])))
    put("nLinkedActivityTargets", n(int(ri[("target_links", "n_linked_activity_targets")])))
    ml = {r["name"]: r["pairs"] for r in run["molecule_links_by_type"]}
    put("nMolLinks", n(run["molecule_links"]))
    put("nMolLinkIdentical", n(ml["identical"]))
    put("nMolLinkProcessedIdentical", n(ml["processed_identical"]))
    put("nMolLinkStereoSubset", n(ml["stereo_subset"]))
    put("nMolLinkStereoDifferent", n(ml["stereo_different"]))
    put("nMolLinkScaffold", n(ml["scaffold"]))
    # Level 6 (2026-12-15): Tanimoto over Morgan fingerprints (molecules/similarity.py).
    put("nMolLinkSimilar", n(ml["similar"]))
    put("thrTanimoto", ri[("molecule_links", "min_tanimoto")])
    put("nFingerprintsStructure", n(int(ri[("molecule_links", "n_fingerprints_structure")])))
    put("nFingerprintsActivity", n(int(ri[("molecule_links", "n_fingerprints_activity")])))
    put("nSimilarPartPairs", n(run["similar_part_pairs"]), "part pairs >= floor, any level")
    put("nTautomericStereoOnly", n(run["tautomeric_stereo_only"]))
    put("nSharedScaffolds", n(run["shared_scaffolds"]))
    put("nCopiesWithMolLink", n(run["copies_with_molecule_link"]))
    put("nCandidatePairs", n(int(ri[("entry_links", "n_candidate_pairs")])))
    put("nSites", n(int(ri[("entry_links", "n_sites")])))
    put("nSitesWithMutation", n(int(ri[("entry_links", "n_sites_with_mutation")])))
    el = {r["name"]: r for r in run["entry_links_by_type"]}
    put("nEntryLinks", n(run["entry_links"]))
    put("nEntryLinksMutation", n(run["entry_links_mutation"]))
    put("nSiteOutsideMatch", n(run["site_outside_match_links"]), "site coverage 0")
    put("nSiteOutsideMatchBest", n(run["site_outside_match_best"]))
    put("nEntryLinkIdentical", n(el["identical"]["links"]))
    put("nEntryLinkProcessedIdentical", n(el["processed_identical"]["links"]))
    put("nEntryLinkStereoSubset", n(el["stereo_subset"]["links"]))
    put("nEntryLinkStereoDifferent", n(el["stereo_different"]["links"]))
    put("nEntryLinkScaffold", n(el["scaffold"]["links"]))
    put("nEntryLinkSimilar", n(el["similar"]["links"]))
    bands = {round(float(r["band"]), 1): r for r in run["similar_by_band"] if r["band"] is not None}
    similar_from = lambda t: sum(r["similar_links"] for b, r in bands.items() if b >= t)  # noqa: E731
    put("nEntryLinkSimilarSeven", n(similar_from(0.7)), "similar entry links, Tanimoto >= 0.7")
    put("pctEntryLinkSimilarSeven", pct(similar_from(0.7), el["similar"]["links"]))
    put("nEntryLinkSimilarNine", n(similar_from(0.9)), "Tanimoto >= 0.9")
    put("nCopiesOnlySimilar", n(run["copies_only_similar"]), "best level of the copy is 6")
    put("nPdbOnlySimilar", n(run["pdb_only_similar"]))
    put("nCopiesBestSimilar", n(run["copies_best_similar"]))
    best = {r["activity_source"]: r for r in run["best_by_source"]}
    put("nBestLinks", n(run["best_links"]))
    put("nBestLinkCopies", n(run["best_link_copies"]))
    put("nTiedCopies", n(run["tied_copies"]))
    put("nBestLinksChembl", n(best["chembl"]["links"]))
    put("nBestLinksPdbbind", n(best["pdbbind"]["links"]))
    put("nBestLinksBindingdb", n(best["bindingdb"]["links"]))
    put("nBestCopiesChembl", n(best["chembl"]["copies"]))
    put("nBestCopiesPdbbind", n(best["pdbbind"]["copies"]))
    put("nBestCopiesBindingdb", n(best["bindingdb"]["copies"]))
    # Best targets with several sequences, per source (run_numbers best_multi_*).
    reasons = {
        "site_coverage": "Site",
        "no_mutation": "Mutation",
        "matched_sequences": "Matched",
        "bit_score": "BitScore",
        "identity": "Identity",
        "type": "Type",
    }
    for src, tag in (("chembl", "Chembl"), ("bindingdb", "Bindingdb"), ("pdbbind", "Pdbbind")):
        bm = row(run["best_multi_sequence"], activity_source=src)
        put(f"nBmCopies{tag}", n(bm["copies"]), "copies with a best link of this source")
        put(f"nBmMulti{tag}", n(bm["multi"]), "best target with > 1 sequence")
        put(f"pctBmMulti{tag}", pct(bm["multi"], bm["copies"], 1))
        put(f"nBmSeveral{tag}", n(bm["several"]), "contact chains match > 1 of its sequences")
        put(f"pctBmSeveral{tag}", pct(bm["several"], bm["multi"], 0), "of nBmMulti")
        put(f"nBmCopiesSpecific{tag}", n(bm["copies_l14"]), "levels 1-4")
        put(f"nBmMultiSpecific{tag}", n(bm["multi_l14"]))
        put(f"pctBmMultiSpecific{tag}", pct(bm["multi_l14"], bm["copies_l14"], 1))
        put(f"nBmSeveralSpecific{tag}", n(bm["several_l14"]))
        put(
            f"nBmMultiOverSingle{tag}", n(bm["multi_over_single"]), "single-sequence candidate lost"
        )
        put(f"nBmSingleOverMulti{tag}", n(bm["single_over_multi"]), "several-sequence lost")
        why = {
            r["reason"]: r["copies"]
            for r in run["best_multi_over_single_reason"]
            if r["activity_source"] == src
        }
        for key, name in reasons.items():
            put(f"nBmWhy{name}{tag}", n(why.get(key, 0)), "first criterion that differs")
    types = {
        "PROTEIN COMPLEX": "Complex",
        "PROTEIN COMPLEX GROUP": "ComplexGroup",
        "PROTEIN FAMILY": "Family",
        "PROTEIN-PROTEIN INTERACTION": "Ppi",
        "PROTEIN NUCLEIC-ACID COMPLEX": "NucleicAcid",
    }
    bt = [r for r in run["best_multi_by_type"] if r["activity_source"] == "chembl"]
    for t_, name in types.items():
        r_ = row(bt, target_type=t_)
        put(f"nBmType{name}Chembl", n(r_["copies"]))
        put(f"nBmType{name}SeveralChembl", n(r_["several"]))
    rest = [r for r in bt if r["target_type"] not in types]
    put(
        "nBmTypeOtherChembl",
        n(sum(r["copies"] for r in rest)),
        ", ".join(r["target_type"] for r in rest),
    )
    put("nBmTypeOtherSeveralChembl", n(sum(r["several"] for r in rest)))
    put("nVastMol", n(run["public_molecules"]))
    put("nVastTar", n(run["public_targets"]))
    put("nVastAct", n(run["public_activities"]))
    put("nUniprotAccessions", n(run["uniprot_accessions_loaded"]))
    put("nCovalentCopies", n(run["covalent_copies"]), "levels 1-4")
    put("nCovalentPdb", n(run["covalent_pdb"]))

    # ------------------------------------------------------------------ runtime
    section(
        "runtime [D19 'Full run with the fourth step', 2026-12-10; BLAST search 2026-12-09; "
        "link molecules and link entries with level 6, 2026-12-15]"
    )
    put("tLoadPdb", "4\\,min")
    put("tBuildStructure", "3.7\\,min")
    put("tBuildActivity", "3\\,h\\,53\\,min")
    put("tRegistration", "2\\,h\\,55\\,min")
    put("nWorkers", "10")
    put("tLinkMolecules", "70\\,min", "2026-12-15, with the Tanimoto search")
    put("tTanimotoSearch", "60\\,min", "10 threads, 45,508 x 2,059,826 parts")
    put("tLinkSequences", "28\\,min", "new search of 2026-12-09")
    put("tBlastp", "26\\,min")
    put("tLinkSequencesReload", "2\\,min")
    put("tLinkTargets", "22\\,s")
    put("tLinkEntries", "47\\,min", "2026-12-15, 10.8 million entry links")
    put("tUniprot", "2\\,min")
    put("tTotal", "6\\,h\\,3\\,min", "4 h 43 min of 2026-12-10, link steps of 2026-12-15")
    put("tAF", "123.5\\,h", "[af]")
    put("nUnitTests", "338", "uv run pytest tests/unit --collect-only (2026-12-15)")
    put("nIntegrationTests", "18", "uv run pytest --collect-only -m postgres")

    # ------------------------------------------------------------------ dataset
    section("dataset, all methods [cmp: compare_sources]")
    af = cmp_["af"]
    for key, prefix in [("levels_1_4", "s"), ("xray_levels_1_4", "x"), ("high_quality", "h")]:
        for src, suffix in [("chembl", "C"), ("chembl+bindingdb", "CB"), ("chembl+pdbbind", "CP")]:
            r = af[f"{key}/{src}"]
            put(f"{prefix}Pdb{suffix}", n(r["pdb"]))
            put(f"{prefix}Ccd{suffix}", n(r["ccd"]))
            put(f"{prefix}Mol{suffix}", n(r["molecules"]))
            put(f"{prefix}Stargets{suffix}", n(r["structure_targets"]))
            put(f"{prefix}Triplets{suffix}", n(r["triplets"]))
            put(f"{prefix}Act{suffix}", n(r["activities"]))
    for src, suffix in [("chembl", "C"), ("chembl+bindingdb", "CB"), ("chembl+pdbbind", "CP")]:
        put(f"aPdb{suffix}", n(af[f"all_levels/{src}"]["pdb"]))
    s_all, x_all, h_all, a_all = (
        af["levels_1_4/all"],
        af["xray_levels_1_4/all"],
        af["high_quality/all"],
        af["all_levels/all"],
    )
    put("nPdbSpecific", n(s_all["pdb"]))
    put("nCcdSpecific", n(s_all["ccd"]))
    put("nMolSpecific", n(s_all["molecules"]))
    put("nTripletsSpecific", n(s_all["triplets"]))
    put("nActSpecific", n(s_all["activities"]))
    put("nActSpecificPchembl", n(s_all["pchembl_activities"]))
    put("nActSpecificNoDup", n(s_all["activities_without_q12_duplicates"]))
    put("nPdbHq", n(h_all["pdb"]))
    put("nCcdHq", n(h_all["ccd"]))
    put("nMolHq", n(h_all["molecules"]))
    put("nTripletsHq", n(h_all["triplets"]))
    put("nActHq", n(h_all["activities"]))
    put("nPdbAll", n(a_all["pdb"]))
    put("nActAll", n(a_all["activities"]))
    only = cmp_["only_new_sources_levels_1_4"][0]
    put("nPdbOnlyNew", n(only["pdb"]))
    put("nCcdOnlyNew", n(only["ccd"]))
    put("nTripletsOnlyNew", n(only["triplets"]))
    by_only = {r["s"]: r["pdb"] for r in cmp_["only_new_sources_by_source_levels_1_4"]}
    put("nPdbOnlyPdbbind", n(by_only["pdbbind"]))
    put("nPdbOnlyBindingdb", n(by_only["bindingdb"]))
    put("nPdbOnlyBoth", n(by_only["bindingdb+pdbbind"]))
    meth = {r["method"]: r for r in cmp_["by_method_levels_1_4"]}
    put("nPdbEm", n(meth["EM"]["pdb"]))
    put("nPdbNmr", n(meth["NMR"]["pdb"]))
    put("xPdbAll", n(x_all["pdb"]))
    put("xCcdAll", n(x_all["ccd"]))
    put("xMolAll", n(x_all["molecules"]))
    put("xStargetsAll", n(x_all["structure_targets"]))
    put("xTripletsAll", n(x_all["triplets"]))
    put("xActAll", n(x_all["activities"]))
    put("xChemblTargets", n(af["xray_levels_1_4/chembl"]["chembl_targets"]))
    put("xUniprotC", n(af["xray_levels_1_4/chembl"]["uniprot_accessions"]))
    put("xUniprotCB", n(af["xray_levels_1_4/chembl+bindingdb"]["uniprot_accessions"]))
    put("sChemblTargets", n(af["levels_1_4/chembl"]["chembl_targets"]))

    # ------------------------------------------------------------------ ActivityFinder
    section("ActivityFinder [af: paper; tri: compare_triplets on its reconstructed links]")
    put("afPdb", n(20197))
    put("afCcd", n(13734))
    put("afMol", n(17829))
    put("afTargets", n(2585))
    put("afQuadruplets", n(51330))
    put("afTriplets", n(46287), "as published; not reproducible from the dump")
    put("afBcgTriplets", n(19333))
    put("afBcgFound", n(14771))
    put("afBcgFoundPct", "76\\,\\%")
    put("afIdentity", "80\\,\\%")
    put("afBlastVersion", "2.10.0")
    put("afSite", "6.5\\,\\AA")
    put("afThreads", "28")
    put("afChemblVersion", "35")
    put("afLevels", "five")
    put("xPdbAllGain", gain(x_all["pdb"], 20197))
    put("xCcdAllGain", gain(x_all["ccd"], 13734))
    put("xMolAllGain", gain(x_all["molecules"], 17829))
    put("xTripletsChemblUnits", n(tri["ltv_beyond_af"][0]["ltv_xray_specific"]))
    triplets_af(tri, put)

    # ------------------------------------------------------------------ BioChemGraph
    section("BioChemGraph [bcg: report of 2026-11-29; cmp; tri]")
    biochemgraph(cmp_, tri, put)

    # ------------------------------------------------------------------ PDBbind
    section("PDBbind [val: validation.py; pcv: pdbbind_chembl_values.py; cmp]")
    pdbbind(val, pcv, af, cmp_, put)

    # ------------------------------------------------------------------ BindingDB
    section("BindingDB [val; cmp; bdb: docs/reports/bindingdb-integration-report-2026-12-08.md]")
    bindingdb(val, af, cmp_, put)

    section("five-set Venn diagram [venn: venn_five.py; unit (PDB entry, ligand code)]")
    venn(load("venn_five_linker.json"), put)

    section("diversity [div: diversity.py; the rest in numbers-diversity.tex]")
    diversity(load("diversity.json"), put)

    # ------------------------------------------------------------------ parameters
    section("parameters (src/linktothevast)")
    for name, value in [
        ("thrIdentity", "90\\,\\%"),
        ("thrCoverage", "70\\,\\%"),
        ("thrEvalue", "$10^{-10}$"),
        ("thrMinLength", "30"),
        ("thrSearchEvalue", "$10^{-5}$"),
        ("thrStoreIdentity", "70\\,\\%"),
        ("thrStoreCoverage", "50\\,\\%"),
        ("blastDbsize", "$10^{9}$"),
        ("blastMaxTargets", "5{,}000"),
        ("blastMaxHsps", "10"),
        ("hspMaxOverlap", "50"),  # sequences/hsp_chain.py MAX_OVERLAP
        ("blastChunk", "2{,}000"),
        ("thrContact", "5\\,\\AA"),
        ("thrScaffoldAtoms", "7"),
        ("thrStereoCap", "1{,}024"),
        ("thrTautomers", "100"),
        ("thrHqIdentity", "95\\,\\%"),
        ("thrConfidence", "8"),
        ("nCpus", "12"),
        ("nCores", "6"),
        ("nRamGb", "15"),
        ("bdbIdentity", "85\\,\\%"),
        ("nScaffoldUncut", "93.3~million"),  # [D2] unrestricted ChEMBL run, 2026-12-03
        ("nScaffoldBenzene", "84.5~million"),
    ]:
        put(name, value)

    lines = [
        f"% Generated by paper/make_numbers.py from {BUILD} (do not edit; rerun the script).",
        "\\usepackage{xspace}",
        "\\xspaceaddexceptions{]}",
    ]
    for title, names in sec:
        lines += ["", f"% {'-' * 64} {title}"]
        for entry in names:
            name, _, note = entry.partition("  % ")
            comment = f"  % {note}" if note else ""
            lines.append(f"\\newcommand{{\\{name}}}{{{m[name]}\\xspace}}{comment}")
    OUT.write_text("\n".join(lines) + "\n")
    print(f"wrote {OUT}: {len(m)} commands")


def triplets_af(tri: dict, put) -> None:
    """ActivityFinder's reconstructed triplets against every resource (compare_triplets)."""
    totals = row(tri["ref_totals"], ref="af")
    cov = row(tri["coverage"], ref="af")
    t = cov["triplets"]
    put("tAfTriplets", n(t))
    put("tAfPdb", n(totals["pdb"]))
    put("tAfPairs", n(totals["pdb_ligand_pairs"]))
    for key, name in [
        ("ltv_chembl_any", "FoundAny"),
        ("ltv_chembl_specific", "FoundSpecific"),
        ("ltv_chembl_hq", "FoundHq"),
        ("ltv_pair_any", "FoundPairAll"),
        ("ltv_pair_specific", "FoundPairSpecific"),
        ("ltv_pair_specific_cb", "FoundPairSpecificCB"),
        ("ltv_pair_hq", "FoundPairHq"),
        ("bcg_triplet", "Bcg"),
        ("bcg_pair", "BcgPair"),
        ("bindingdb_pair", "BdbPair"),
        ("bindingdb_triplet", "BdbTriplet"),
        ("bindingdb_triplet_own_curation", "BdbTripletOwn"),
        ("pdbbind_pair", "Pdbbind"),
        ("af_only", "OnlyAf"),
    ]:
        put(f"tAf{name}", n(cov[key]))
        put(f"tAf{name}Pct", pct(cov[key], t, 1))
    # The same per ActivityFinder ligand level, grouped as in its paper's Table 9.
    groups = {
        "GId": ("a identical (InChIKey)", "b identical (canonical SMILES)"),
        "GAc": ("c stereo-free SMILES",),
        "GPo": ("d InChI connection + H layer", "e InChI connection layer"),
    }
    for g, levels in groups.items():
        rows_ = [r for r in tri["af_by_level"] if r["af_level"] in levels]
        gt = sum(r["triplets"] for r in rows_)
        put(f"tAf{g}Triplets", n(gt))
        for key, name in [
            ("ltv_chembl_any", "FoundAny"),
            ("ltv_chembl_specific", "FoundSpecific"),
            ("ltv_chembl_hq", "FoundHq"),
            ("ltv_pair_specific", "FoundPairSpecific"),
            ("ltv_pair_specific_cb", "FoundPairSpecificCB"),
            ("bcg_triplet", "Bcg"),
            ("bindingdb_pair", "BdbPair"),
            ("pdbbind_pair", "Pdbbind"),
            ("af_only", "OnlyAf"),
        ]:
            put(f"tAf{g}{name}Pct", pct(sum(r[key] for r in rows_), gt, 1))
    # Why LinktotheVast's ChEMBL links miss ActivityFinder triplets.
    classes = {r["class"]: r["triplets"] for r in tri["classes"] if r["ref"] == "af"}
    missed = sum(v for k, v in classes.items() if k != "found")
    tnl = {r["why"]: r["count"] for r in tri["target_not_linked_detail"] if r["ref"] == "af"}
    by_level = {(r["class"], r["af_level"]): r["count"] for r in tri["af_classes_by_level"]}
    layers = sum(by_level.get(("molecule_not_linked", lv), 0) for lv in groups["GPo"])
    identical = sum(by_level.get(("molecule_not_linked", lv), 0) for lv in groups["GId"])
    eighty = tnl["identity 80-90"]
    coverage = tnl["identity >= 90, coverage < 70 (or E-value)"]
    low = tnl["identity 70-80"] + tnl["no stored alignment (<70 % identity or <50 % coverage)"]
    put("tAfMissed", n(missed))
    put("tAfMissTargetEighty", n(eighty))
    put("tAfMissTargetCoverage", n(coverage))
    put("tAfMissTargetLow", n(low))
    put("tAfMissMoleculeLayers", n(layers))
    put("tAfMissMoleculeIdentical", n(identical))
    put("tAfMissOther", n(missed - eighty - coverage - layers - identical))
    other_ligand = sum(
        r["triplets"]
        for r in tri["af_molecule_not_linked_vs_ccd"]
        if r["af_level"] in groups["GId"] and r["why"].startswith("AF ligand is another")
    )
    put("tAfMissMoleculeIdenticalOtherLigand", n(other_ligand))
    mp = row(tri["missed_pair_linked"], ref="af")
    put("tAfMissedPairPct", pct(mp["pair_specific_any_source"], mp["missed"], 1))
    beyond = tri["ltv_beyond_af"][0]
    put("tLtvNotInAf", n(beyond["not_in_af"]))
    put("tLtvPdbNotInAf", n(beyond["pdb_entries_not_in_af"]))
    put("tLtvPdbAfterAf", n(beyond["pdb_released_after_af"]))
    put("tBcgInAf", n(tri["af_bcg_overlap"][0]["both_"]))


def biochemgraph(cmp_: dict, tri: dict, put) -> None:
    put("bcgTriplets", n(cmp_["bcg_totals"][0]["triplets"]))
    put("bcgPdb", n(cmp_["bcg_totals"][0]["pdb"]))
    put("bcgPdbXray", n(15159), "[bcg] report")
    put("bcgCcd", n(10939))
    put("bcgCcdXray", n(10410))
    put("bcgMol", n(10927))
    put("bcgTargets", n(1959))
    found = cmp_["chembl_triplets_found"][0]
    put("bcgFound", n(found["found"]))
    put("bcgFoundPct", pct(found["found"], found["bcg_triplets"], 1))
    put("bcgMissed", n(found["bcg_triplets"] - found["found"]))
    pairs = cmp_["bcg_pairs_linked"][0]
    put("bcgPairs", n(pairs["pairs"]))
    put("bcgPairsChembl", n(pairs["chembl_any"]))
    put("bcgPairsChemblPct", pct(pairs["chembl_any"], pairs["pairs"], 1))
    put("bcgPairsAll", n(pairs["all_any"]))
    put("bcgPairsAllPct", pct(pairs["all_any"], pairs["pairs"], 1))
    put("bcgPairsChemblSpecific", n(pairs["chembl_specific"]))
    put("bcgPairsAllSpecific", n(pairs["all_specific"]))
    put("bcgPairsChemblHq", n(pairs["chembl_hq"]))
    put("bcgPairsCBHq", n(pairs["chembl_bindingdb_hq"]))
    put("bcgPairsAllHq", n(pairs["all_hq"]))
    put("bcgPairsOnlyNew", n(pairs["only_new_any"]))
    missed = cmp_["missed_triplets_new_sources"][0]
    put("bcgMissedNewAny", n(missed["new_any"]))
    put("bcgMissedNewSpecific", n(missed["new_specific"]))
    put("bcgMissedNewHq", n(missed["new_hq"]))
    put("bcgMissedNewPdbbind", n(missed["pdbbind_specific"]))
    put("bcgMissedNewBindingdb", n(missed["bindingdb_specific"]))
    extra = {r["name"]: r for r in cmp_["extra_hq"]}
    put("bcgExtraPdbHqC", n(extra["chembl"]["pdb_absent_from_bcg"]))
    put("bcgExtraPdbHqCB", n(extra["chembl+bindingdb"]["pdb_absent_from_bcg"]))
    put("bcgExtraPdbHqCP", n(extra["chembl+pdbbind"]["pdb_absent_from_bcg"]))
    put("bcgExtraPdbHqAll", n(extra["all"]["pdb_absent_from_bcg"]))
    spec = {r["name"]: r for r in cmp_["extra_specific"]}
    put("bcgExtraPdbSpecificC", n(spec["chembl"]["pdb_absent_from_bcg"]))
    put("bcgExtraPdbSpecificAll", n(spec["all"]["pdb_absent_from_bcg"]))
    # Quality of the shared triplets and the miss classes (compare_triplets).
    q = row(tri["found_quality"], ref="bcg")
    put("bcgShared", n(q["found"]))
    put("bcgSharedClean", n(q["clean"]))
    put("bcgSharedCleanPct", pct(q["clean"], q["found"], 1))
    put("bcgSharedMutated", n(q["always_mutated"]))
    put("bcgSharedLowIdentity", n(q["identity_below_95"]))
    put("bcgSharedNotIdentical", n(q["found"] - q["identical"]))
    put("bcgSharedHq", n(q["hq"]))
    lv = {r["ltv_level"]: r["triplets"] for r in tri["found_by_level"] if r["ref"] == "bcg"}
    for level, name in [
        ("identical", "Identical"),
        ("processed_identical", "ProcessedIdentical"),
        ("stereo_subset", "StereoSubset"),
        ("stereo_different", "StereoDifferent"),
        ("scaffold", "Scaffold"),
        ("similar", "Similar"),
    ]:
        put(f"bcgShared{name}", n(lv.get(level, 0)))
    classes = {r["class"]: r["triplets"] for r in tri["classes"] if r["ref"] == "bcg"}
    tnl = {r["why"]: r["count"] for r in tri["target_not_linked_detail"] if r["ref"] == "bcg"}
    put("bcgClassMissed", n(sum(v for k, v in classes.items() if k != "found")))
    put(
        "bcgMissNonTarget",
        n(sum(v for k, v in classes.items() if k not in ("found", "target_not_linked"))),
    )
    same = tri["same_inchikey_not_specific"]
    put("nSameKeyPairs", n(sum(r["pairs"] for r in same)))
    put("nSameKeyNotLinked", n(sum(r["scaffold_only"] + r["not_linked"] for r in same)))
    for key, name in [
        ("pdb_not_in_release", "PdbNotInRelease"),
        ("bird_or_cluster_ligand", "Bird"),
        ("not_a_nonpolymer_instance", "Instance"),
        ("ligand_excluded", "Unwanted"),
        ("molecule_not_on_activity_side", "MoleculeAbsent"),
        ("target_not_on_activity_side", "TargetAbsent"),
        ("no_activity_for_pair", "NoActivity"),
        ("molecule_not_linked", "Molecule"),
        ("target_not_linked", "Target"),
        ("ligand_not_touching_linked_chain", "Contact"),
    ]:
        put(f"bcgMiss{name}", n(classes.get(key, 0)))
    for key, name in [
        ("identity >= 90, coverage < 70 (or E-value)", "Coverage"),
        ("identity 80-90", "IdentityEighty"),
        ("identity 70-80", "IdentitySeventy"),
        ("no stored alignment (<70 % identity or <50 % coverage)", "NoAlignment"),
    ]:
        put(f"bcgMiss{name}", n(tnl.get(key, 0)))


def pdbbind(val: dict, pcv: dict, af: dict, cmp_: dict, put) -> None:
    self_ = val["pb_self"][0]
    put("pbSelfLinked", n(self_["self_linked"]))
    put("pbSelfLinkedPct", pct(self_["self_linked"], self_["pdbbind_entries"], 1))
    put("pbSelfIdentical", n(self_["identical"]))
    put("pbSelfMissed", n(self_["pdbbind_entries"] - self_["self_linked"]))
    rec = val["pb_chembl_recovers"][0]
    c = rec["with_structure_entry"]
    put("pbComplexes", n(c))
    put("pbRecoveredAny", n(rec["chembl_any"]))
    put("pbRecoveredAnyPct", pct(rec["chembl_any"], c))
    put("pbChemblSpecific", n(rec["chembl_levels_1_4"]))
    put("pbChemblSpecificPct", pct(rec["chembl_levels_1_4"], c))
    put("pbChemblHq", n(rec["chembl_hq"]))
    put("pbChemblHqPct", pct(rec["chembl_hq"], c))
    put("pbNotRecovered", n(c - rec["chembl_levels_1_4"]))
    nr = {r["reason"]: r["count"] for r in val["pb_not_recovered"]}
    put("pbLigandsNotInChembl", n(nr["ligand not in ChEMBL"]))
    put("pbSameKeyOtherTarget", n(nr["same InChIKey in ChEMBL, no linked target"]))
    put("pbOtherForm", n(nr["other stereo, charge or isotope form in ChEMBL"]))
    u = pcv["universe_complex_level"]
    put("pbOverlapPairs", n(u["complexes"]))
    put("pbValueExactPct", pct(u["exact_nm"], u["complexes"]))
    put("pbValuePrecisionPct", pct(u["within_precision"], u["complexes"]))
    put("pbWithCitation", n(pcv["with_citation"]))
    put("pbPapersInChembl", n(pcv["paper_in_chembl"]))
    put("pbPapersInChemblPct", pct(pcv["paper_in_chembl"], pcv["with_citation"]))
    dis = pcv["q1"]["by_category_disagreeing_in_universe"]
    different = [
        "same paper: one ChEMBL value, a different one",
        "same paper: several ChEMBL values, none PDBbind's",
        "same paper: off by 1000x (unit)",
        "same paper: different number and qualifier",
        "same paper: ChEMBL has only other endpoints, other numbers",
    ]
    put("pbDisagree", n(pcv["q1"]["disagreeing_in_universe"]))
    put("pbDisagreeOtherPaper", n(dis["paper not in ChEMBL (values from other papers)"]))
    put("pbSamePaperDisagree", n(sum(dis.get(k, 0) for k in different)))
    put("pbUnitErrors", n(dis["same paper: off by 1000x (unit)"]))
    put("pbAgreeWeakLink", n(pcv["q2"]["complexes"]))
    # PDBbind's gain over ChEMBL (all levels and high quality, all methods).
    for key, name in [("all_levels", "All"), ("high_quality", "Hq")]:
        before, after = af[f"{key}/chembl"]["pdb"], af[f"{key}/chembl+pdbbind"]["pdb"]
        put(f"pbGainPdb{name}", "+" + n(after - before))
        put(f"pbGainPdb{name}Pct", gain(after, before))
    src = {r["src"]: r for r in cmp_["by_source_levels_1_4"]}
    put("pbSpecificPdb", n(src["pdbbind"]["pdb"]))
    put("pbSpecificTriplets", n(src["pdbbind"]["triplets"]))
    # PDBbind activities linked to PDB entries other than their own complex.
    o = val["pb_other_overview"][0]
    put("pbOtherAct", n(o["act_other"]))
    put("pbOtherActSpecific", n(o["act_other_specific"]))
    put("pbOtherActSpecificPct", pct(o["act_other_specific"], self_["pdbbind_entries"]))
    put("pbOtherLinksSpecific", n(o["links_other_specific"]))
    put("pbOtherPdbSpecific", n(o["pdb_other_specific"]))
    q = val["pb_other_quality"][0]
    put("pbOtherCleanPct", pct(q["clean"], q["links"]))
    put("pbOtherMutationPct", pct(q["site_mutation"], q["links"]))
    put("pbOtherMax", n(max(r["max"] for r in val["pb_other_per_activity"])))
    per = {r["other_entries"][0]: r["activities"] for r in val["pb_other_per_activity"]}
    put("pbOtherOneToFive", n(per["b"] + per["c"]))
    cx = {(r["own_value"], r["other_source"]): r for r in val["pb_other_complexes"]}
    put("pbOtherComplexes", n(sum(r["complexes"] for r in cx.values())))
    put("pbOtherComplexesOwnValue", n(sum(r["complexes"] for k, r in cx.items() if k[0])))
    put("pbOtherComplexesNew", n(cx[(False, False)]["complexes"]))
    put("pbOtherComplexesNewPdb", n(cx[(False, False)]["pdb"]))
    only = af["levels_1_4/all"]["pdb"] - af["levels_1_4/chembl+bindingdb"]["pdb"]
    transferred = val["pb_other_only_pdb"][0]["pdb_only_transferred"]
    put("pbOnlyPdbSpecific", n(only))
    put("pbOtherOnlyPdb", n(transferred))
    put("pbOtherOnlyPdbPct", pct(transferred, only))
    # Historical (D4 step 4, 2026-12-03): ranked together with ChEMBL, PDBbind displaced
    # the ChEMBL best link of these copies; best links have been ranked per source since.
    put("pbDisplacedCopies", n(16641), "[pb] 2026-12-03, joint ranking")
    put("pbDisplacedPerfect", n(7289), "[pb] 2026-12-03, joint ranking")


def bindingdb(val: dict, af: dict, cmp_: dict, put) -> None:
    v = val["bdb_validation"][0]
    put("bdbComplexLists", n(v["with_ligand_pdb_ids"]))
    put("bdbComplexes", n(v["with_complex"]))
    put("bdbSelfLinked", n(v["linked"]))
    put("bdbSelfLinkedPct", pct(v["linked"], v["with_complex"], 1))
    put("bdbSelfIdentical", n(v["identical"]))
    misses = val["bdb_misses"]
    put(
        "bdbSelfMissTarget",
        n(sum(r["count"] for r in misses if r["molecule_linked"] and not r["target_linked"])),
    )
    linked = {r["source"]: r for r in val["linked_activities_by_source"]}
    b, c = linked["bindingdb"], linked["chembl"]
    put("bdbLinkedAct", n(b["linked"]))
    put("bdbLinkedActPct", pct(b["linked"], b["activities"], 1))
    put("chemblLinkedActPct", pct(c["linked"], c["activities"], 1))
    cur = {r["data_source"]: r["activities"] for r in val["bdb_curation"]}
    patents = cur.get("US Patent", 0) + cur.get("WIPO", 0)
    put("bdbPatentPct", pct(patents, sum(cur.values())))
    mol = val["bdb_molecules"][0]
    put("bdbSpecificMolecules", n(mol["specific_link"]))
    put("bdbSpecificMoleculesPct", pct(mol["specific_link"], mol["molecules"], 1))
    put("bdbScaffoldMolecules", n(mol["any_link"]))
    put("bdbScaffoldMoleculesPct", pct(mol["any_link"], mol["molecules"]))
    st = {r["status"][0]: r["activities"] for r in val["bdb_unlinked"]}
    total = sum(st.values())
    for key, name in [
        ("1", "UnlinkedNoMol"),
        ("0", "UnlinkedNeither"),
        ("2", "UnlinkedNoTarget"),
        ("3", "UnlinkedApart"),
        ("4", "ScaffoldOnly"),
        ("5", "SpecificAct"),
    ]:
        put(f"bdb{name}", n(st[key]))
        put(f"bdb{name}Pct", pct(st[key], total, 1))
    src = {r["src"]: r for r in cmp_["by_source_levels_1_4"]}
    put("bdbSpecificActNoDup", n(src["bindingdb"]["activities_without_q12_duplicates"]))
    put("bdbSpecificPdb", n(src["bindingdb"]["pdb"]))
    put("bdbSpecificTriplets", n(src["bindingdb"]["triplets"]))
    for key, name in [("all_levels", "All"), ("high_quality", "Hq")]:
        before, after = af[f"{key}/chembl+pdbbind"]["pdb"], af[f"{key}/all"]["pdb"]
        put(f"bdbGainPdb{name}", "+" + n(after - before))
        put(f"bdbGainPdb{name}Pct", gain(after, before, 1))
    put(
        "bdbNewUniprot",
        n(
            af["levels_1_4/chembl+bindingdb"]["uniprot_accessions"]
            - af["levels_1_4/chembl"]["uniprot_accessions"]
        ),
    )
    # Q12 duplicates and stereo: from the BindingDB report (inputs unchanged by D19).
    put("bdbDuplicates", n(875240), "[bdb] patent_overlap.sql, Q12")
    put("bdbDuplicatesPct", "55\\,\\%")
    put("bdbCipRelPct", "98.3\\,\\%", "[bdb] cip_names.py")
    put("bdbCipAbsPct", "98.5\\,\\%")


def venn(v: dict, put) -> None:
    """Figure venn_five: complexes per resource and how many LinktotheVast also has."""
    short = {
        "ActivityFinder": "Af",
        "BioChemGraph": "Bcg",
        "BindingDB": "Bdb",
        "PDBbind": "Pb",
        "LinktotheVast": "Ltv",
    }
    regions = {frozenset(k.split(" & ")): c for k, c in v["regions"].items()}
    for name, tag in short.items():
        total = v["totals"][name]
        put(f"vn{tag}", n(total))
        put(f"vn{tag}Only", n(regions[frozenset([name])]))
        if name != "LinktotheVast":
            shared = sum(c for k, c in regions.items() if name in k and "LinktotheVast" in k)
            put(f"vn{tag}InLtv", n(shared))
            put(f"vn{tag}InLtvPct", pct(shared, total, 1))
    put("vnUnion", n(v["union"]))
    put("vnAllFive", n(regions[frozenset(short)]))
    put("vnBdbLigandList", n(v["bindingdb_ligand_list_pairs"]))


def diversity(div: dict, put) -> None:
    """The d* macros of the Diversity section (make_diversity_numbers.py writes the dv* ones)."""
    tot = div["totals"][0]
    put("dProteins", n(tot["proteins"]))
    put("dOrganisms", n(div["n_organisms"][0]["count"]))
    no_acc = row(div["class_l1"], **{"class": "No UniProt match"})
    put("dPdbNoUniprot", n(no_acc["pdb"]))
    put("dPdbNoUniprotPdbbind", n(no_acc["pdb_pdbbind"]))
    human = row(div["organism"], organism="Homo sapiens")
    put("dPdbHuman", n(human["pdb"]))
    put("dProteinsHuman", n(human["proteins"]))
    put("dProteinsSingle", n(row(div["protein_pdb_counts"], n=1)["proteins"]))
    sc = div["scaffolds"][0]
    put("dScaffoldMolecules", n(sc["molecules"]))
    put("dScaffolds", n(sc["scaffolds"]))
    put("dScaffoldSingletons", n(sc["singleton_scaffolds"]))
    put("dScaffoldSingletonPct", pct(sc["singleton_scaffolds"], sc["scaffolds"]))
    put("dAcyclic", n(sc["acyclic_parts_molecules"]))
    props = div["properties"]
    put("dPropN", n(props["all"]["mw"]["n"]))
    bins = props["mw_bins"]
    put("dMwBelowTwoHundred", n(bins["a <200"]))
    put("dMwAboveFiveHundred", n(bins["e 500-700"] + bins["f >=700"]))
    ro5 = props["ro5"]
    put("dRoFiveOkPct", pct(ro5["ro5_ok"], ro5["ro5_ok"] + ro5["ro5_violated"]))
    put("dResMedian", f"{div['resolution_median'][0]['percentile_cont']:.2f}\\,\\AA")
    q1, median, q3 = div["pchembl_stats"][0]["q"]
    put("dPchemblMedian", f"{median:.2f}")
    put("dPchemblQone", f"{q1:.2f}")
    put("dPchemblQthree", f"{q3:.2f}")
    years = {r["bin"]: r["pdb"] for r in div["year"]}
    after = sum(v for k, v in years.items() if k[0] in "efg")
    put("dPdbAfterTwentyFourteen", n(after))
    put("dPdbAfterTwentyFourteenPct", pct(after, tot["pdb"]))


if __name__ == "__main__":
    main()
