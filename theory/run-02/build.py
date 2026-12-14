"""Build run 02 (bottom-up) of the entropy-age theory project with asta-theorizer, Workflow 5 (no model calls).

Run from the theorizer's own checkout environment, with this directory as the project:

    cd <asta-theorizer checkout> && uv run python <this dir>/build.py --fresh

Evidence is the project's own measured results only. `papers/` receives, at build time, copies of
docs/RUN_LOG.md, docs/CHANGELOG.md and docs/extension.md, and `results_tables.md`, which holds every tracked
result table (data/output/*/*.csv) that a record cites. Records are in records_[A-G].py, keyed by the
document their numbers were copied from. Theories are in theories_<query>.py, one module per theory query
(QUERY, ACCURACY, NOVELTY), and are stored per query and objective with to_theorystore(); they cite records
by tag.

`--fresh` removes what an earlier build wrote here, because add_extraction_result() and to_theorystore() add
again on every call. The build refuses: a tag cited by no record, a law with fewer than two distinct
supporting records, a record whose result table does not exist, and a duplicate tag.
"""

import importlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
sys.path.insert(0, str(HERE))

import theorizer as th  # noqa: E402

from schema import EXTRACTION_QUERY, SCHEMA  # noqa: E402
from theory_shapes import QUERY_TITLES, display_name  # noqa: E402

RECORD_MODULES = ["records_A", "records_B", "records_C", "records_D", "records_E", "records_F", "records_G"]
# Delivery order the coordinator asked for: (d) shield, (b) clocks, (a) rates, (c) interventions, (e) anomalies.
QUERY_MODULES = ["theories_d", "theories_b", "theories_a", "theories_c", "theories_e"]


def load_theories():
    """[(query id, query text, objective, [theories])] for every query module present, in delivery order."""
    groups = []
    for name in QUERY_MODULES:
        if not (HERE / f"{name}.py").exists():
            continue
        module = importlib.import_module(name)
        for objective, theories in (("accuracy", module.ACCURACY), ("novelty", module.NOVELTY)):
            if theories:
                groups.append((name.split("_")[1], module.QUERY, objective, theories))
    return groups
SOURCES = {"run_log": "docs/RUN_LOG.md", "changelog": "docs/CHANGELOG.md", "extension": "docs/extension.md"}
# Records two slices wrote for the same result, or a first build later withdrawn: dropped tag -> the tag kept.
DROPPED = {
    "B_mouse_hearts": "A_mouse_hearts", "B_mouse_liver_field": "A_mouse_liver_field",
    "D_ext_r71_global_fdr": "C_global_fdr", "D_csv_placebo": "C_placebo_random",
    "D_ext_r66_satsa_rebuild": "C_satsa_idats", "D_r35_tet1": "C_tet1_ko", "D_r37_dnmt3a": "C_dnmt3a_w326r",
    "D_r25_clonal_haematopoiesis": "C_ch_null", "D_r18_syndromes": "C_syndrome_drift_shield",
    "D_ext_muscle_fibres": "C_muscle_fibres", "D_csv_tms": "C_rna_tms", "D_cl_r202_sjlife_b": "A_b_death_cells",
    "D_cl_r168_r166_breast": "D_r46_epic_italy_breast", "A_neurons_series": "B_neurons_sorted_hk",
    "A_bxd_control": "C_bxd_aging", "D_r9_bxd_liver": "C_bxd_aging",
    "B_bj_mortal_earlier_batch": "B_bj_mortal_earlier_current",  # first build withdrawn (R180/R181)
    "B_lung_adjacent_reversal": "B_lung_450k_current",          # first build withdrawn (R180/R181)
    "B_lung_rebuilt_cl": "B_lung_450k_current", "B_myometrium_rebuilt_cl": "B_myometrium_current",
}

# Records whose numbers were computed by the extractor, not copied from a document or table: excluded.
EXCLUDED = {"F_sim_bulk_transfer", "F_sim_sc_em_transfer"}

GENERATED = ["theorystore.json", "paperstore.json", "html", "prompts", "theorizer-verbose.log", "evidence_index.json",
             "checkpoints", "papers"]
TABLE_LINES = 80


def repo_relative_paths():
    """The engine writes absolute source paths; rewrite them relative to the repository root."""
    for p in HERE.rglob("*"):
        if p.is_file() and p.suffix in {".json", ".jsonl", ".html", ".txt", ".log"}:
            text = p.read_text(errors="replace")
            if str(HERE) in text:
                p.write_text(text.replace(str(HERE), "theory/run-02"))


def clean():
    for name in GENERATED:
        p = HERE / name
        if p.is_dir():
            shutil.rmtree(p)
        elif p.exists():
            p.unlink()
    for p in HERE.glob("[0-9][0-9]-*.json"):
        p.unlink()


def load_records():
    """All records, by source stem, with their tags; refuses duplicate tags across modules."""
    by_source, seen = {}, set()
    for name in RECORD_MODULES:
        if not (HERE / f"{name}.py").exists():
            continue
        module = importlib.import_module(name)
        for source, tagged in module.RECORDS.items():
            if source not in SOURCES and source != "results_tables":
                raise SystemExit(f"{name}: unknown source {source}")
            for tag, record in tagged:
                if tag in DROPPED or tag in EXCLUDED:
                    continue
                if tag in seen:
                    raise SystemExit(f"duplicate tag {tag}")
                seen.add(tag)
                by_source.setdefault(source, []).append((tag, record))
    lost = sorted(t for t in DROPPED.values() if t not in seen)
    if lost:
        raise SystemExit(f"a dropped record's kept counterpart is missing: {lost}")
    return by_source


def cited_tables(by_source):
    """Result tables named in records' file_path slots; refuses a named table that does not exist."""
    tables, missing = set(), []
    for tagged in by_source.values():
        for tag, record in tagged:
            for part in record["file_path"].replace(";", ",").split(","):
                part = part.strip().split(" ")[0]
                if part.startswith("data/output/") and part.endswith(".csv"):
                    if (REPO / part).exists():
                        tables.add(part)
                    else:
                        missing.append(f"{tag}: {part}")
    if missing:
        raise SystemExit("records name result tables that do not exist:\n  " + "\n  ".join(missing))
    return sorted(tables)


def write_papers(by_source):
    """Copy the evidence documents as they stand at HEAD's working tree, and the cited tables into one file."""
    papers = HERE / "papers"
    papers.mkdir()
    commit = subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"], capture_output=True,
                            text=True, check=True).stdout.strip()
    for stem, rel in SOURCES.items():
        (papers / f"{stem}.md").write_text((REPO / rel).read_text())
    parts = [f"# Result tables cited by run 02\n\nCopied from data/output at commit {commit} (first {TABLE_LINES} "
             f"lines of each table).\n"]
    for rel in cited_tables(by_source):
        lines = (REPO / rel).read_text().splitlines()
        shown = lines[:TABLE_LINES]
        more = f"\n... {len(lines) - TABLE_LINES} more lines" if len(lines) > TABLE_LINES else ""
        parts.append(f"## {rel}\n\n```\n" + "\n".join(shown) + more + "\n```\n")
    (papers / "results_tables.md").write_text("\n".join(parts))
    return commit


def resolve(obj, tag_to_uuid, used):
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            if k == "uuids":
                missing = [t for t in v if t not in tag_to_uuid]
                if missing:
                    raise SystemExit(f"unknown evidence tags: {missing}")
                used.update(v)
                out[k] = [tag_to_uuid[t] for t in v]
            else:
                out[k] = resolve(v, tag_to_uuid, used)
        return out
    if isinstance(obj, list):
        return [resolve(x, tag_to_uuid, used) for x in obj]
    return obj


def check_laws(theories):
    """Every law is supported by at least two distinct records."""
    thin = []
    for theory in theories:
        for s in theory["theory_statements"]:
            law = s["law"]
            tags = {t for e in law["supporting_evidence"] for t in e["uuids"]}
            if len(tags) < 2:
                thin.append(f"{theory['theory_name']} / {law['statement_name']}: {sorted(tags)}")
    if thin:
        raise SystemExit("laws with fewer than two supporting records:\n  " + "\n  ".join(thin))


def main():
    if "--fresh" in sys.argv:
        clean()
    if (HERE / "theorystore.json").exists():
        raise SystemExit("theorystore.json exists: rerun with --fresh to rebuild from scratch")

    by_source = load_records()
    groups = load_theories()
    THEORIES = [t for g in groups for t in g[3]]
    check_laws(THEORIES)
    commit = write_papers(by_source)

    th.Config.init(project_dir=str(HERE))
    store = th.Project.get_theory_store()
    papers = th.PaperImport.import_papers([str(HERE / "papers")], read_metadata=False)["papers"]
    by_stem = {}
    for paper in papers:
        stem = paper["paper_id"][len("paper-"):].rsplit("-", 1)[0].replace("-", "_")
        by_stem[stem] = paper["paper_id"]
    missing = sorted(set(by_source) - set(by_stem))
    if missing:
        raise SystemExit(f"records for documents not imported: {missing}")

    store.add_extraction_schema(th.Legacy.ExtractionQuerySchema(
        schema=SCHEMA, extraction_query=EXTRACTION_QUERY, supporting_theory_ids=[], id="schema-1", model_str="written"))
    tag_to_uuid, tag_to_source = {}, {}
    for stem, tagged in by_source.items():
        result_id = store.add_extraction_result(th.Legacy.ExtractionQueryResult(
            paper_id=by_stem[stem], extraction_schema_id="schema-1", extracted_data=[r for _, r in tagged],
            potentially_relevant_new_papers=[], model_str="written"))
        uuids = [r["uuid"] for r in store.extraction_results[result_id].extracted_data]
        for (tag, _), uuid in zip(tagged, uuids):
            tag_to_uuid[tag] = uuid
            tag_to_source[tag] = stem
    th.Project.save_theory_store()

    used = set()
    stored_ids, theories = [], []
    for query_id, query, objective, group in groups:
        resolved = resolve(group, tag_to_uuid, used)
        for theory in resolved:
            theory["query_id"], theory["objective"] = query_id, objective
            theory["theory_name"] = display_name(query_id, objective, theory["theory_name"])
            # The novelty shape puts a discriminating experiment and a falsifier on each law; the exporter shows
            # theory-level negative experiments, so each is copied there by law.
            theory["negative_experiments"] = theory.get("negative_experiments", []) + [
                f"Law '{s['law']['statement_name']}': {s['law']['discriminating_experiment']} Falsified if: "
                f"{s['law']['falsifies_if']}" for s in theory["theory_statements"] if "falsifies_if" in s["law"]]
        theories += resolved
    # The HTML exporter renders a theory's `unaccounted_for` list but not a law's `conflicting_evidence` or
    # `unaccounted_for` (the accuracy-focused prompt puts them on the law), so each is also listed there by law.
    for theory in theories:
        extra = []
        for s in theory["theory_statements"]:
            law = s["law"]
            for key, label in (("conflicting_evidence", "Conflicts with"), ("unaccounted_for", "Not explained by")):
                extra += [{"text": f"{label} the law '{law['statement_name']}': {e['text']}", "uuids": e["uuids"]}
                          for e in law.get(key, [])]
        theory["unaccounted_for"] = theory.get("unaccounted_for", []) + extra
    for query_id, query, objective, group in groups:
        mine = [t for t in theories if t["query_id"] == query_id and t["objective"] == objective]
        stored = th.Pipeline.to_theorystore(
            mine, f"{QUERY_TITLES[query_id]}: {query}", model_str="written",
            method=f"written by hand in the {objective}-focused prompt's shape (Workflow 5, bottom-up from own results)")
        stored_ids += list(stored["theories"])

    known = {r["uuid"] for res in store.extraction_results.values() for r in res.extracted_data}
    cited = {u for t in theories for u in json.dumps(t).split('"') if u in tag_to_uuid.values()}
    assert cited <= known, cited - known

    support = {}
    for theory in THEORIES:
        tags = {t for s in theory["theory_statements"] for e in s["law"]["supporting_evidence"] for t in e["uuids"]}
        support[display_name(theory["query_id"], theory["objective"], theory["theory_name"])] = len(tags)
    records = {stem: len(v) for stem, v in by_source.items()}
    index = {"commit": commit, "records": len(tag_to_uuid), "records_by_source": records,
             "theories": stored_ids, "theory_groups": [[g[0], g[2], len(g[3])] for g in groups], "supporting_records_per_theory": support,
             "uncited_tags": sorted(set(tag_to_uuid) - used),
             "tags": {t: {"uuid": tag_to_uuid[t], "source": tag_to_source[t]} for t in sorted(tag_to_uuid)}}
    (HERE / "evidence_index.json").write_text(json.dumps(index, indent=1))
    html = th.Export.export_html()
    repo_relative_paths()
    print(f"{index['records']} records {records}; {len(index['theories'])} theories in {len(groups)} query-objective groups; "
          f"{len(index['uncited_tags'])} records uncited; support {support}; html: {html}")


if __name__ == "__main__":
    main()
