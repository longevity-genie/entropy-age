"""Build run 01 of the entropy-age theory project with asta-theorizer, Workflow 5 (no model calls).

Run from the theorizer's own checkout environment, with this directory as the project:

    cd <asta-theorizer checkout> && uv run python <this dir>/build.py --fresh

`--fresh` removes what an earlier build wrote here (stores, numbered saves, html/), because
add_extraction_result() and to_theorystore() add again on every call. Papers: papers/*.md (the
project's own documents) and literature/md/*.md (made by fetch_literature.py).
"""

import json
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import theorizer as th  # noqa: E402

from records_lit import LIT_RECORDS  # noqa: E402
from records_own import OWN_RECORDS  # noqa: E402
from schema import EXTRACTION_QUERY, QUERY, SCHEMA  # noqa: E402
from theories import THEORIES  # noqa: E402

GENERATED = ["theorystore.json", "paperstore.json", "html", "prompts", "theorizer-verbose.log", "evidence_index.json",
             "checkpoints"]


def repo_relative_paths():
    """The engine writes absolute source paths; rewrite them relative to the repository root."""
    for p in HERE.rglob("*"):
        if p.is_file() and p.suffix in {".json", ".jsonl", ".html", ".txt", ".log"}:
            text = p.read_text(errors="replace")
            if str(HERE) in text:
                p.write_text(text.replace(str(HERE), "theory/run-01"))


def clean():
    for name in GENERATED:
        p = HERE / name
        if p.is_dir():
            shutil.rmtree(p)
        elif p.exists():
            p.unlink()
    for p in HERE.glob("[0-9][0-9]-*.json"):
        p.unlink()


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


def main():
    if "--fresh" in sys.argv:
        clean()
    if (HERE / "theorystore.json").exists():
        raise SystemExit("theorystore.json exists: rerun with --fresh to rebuild from scratch")

    th.Config.init(project_dir=str(HERE))
    store = th.Project.get_theory_store()

    papers = th.PaperImport.import_papers([str(HERE / "papers"), str(HERE / "literature" / "md")],
                                          read_metadata=False)["papers"]
    by_stem = {}
    for paper in papers:
        stem = paper["paper_id"][len("paper-"):].rsplit("-", 1)[0]
        by_stem[stem] = paper["paper_id"]

    store.add_extraction_schema(th.Legacy.ExtractionQuerySchema(
        schema=SCHEMA, extraction_query=EXTRACTION_QUERY, supporting_theory_ids=[], id="schema-1", model_str="written"))

    tag_to_uuid, tag_to_paper = {}, {}
    all_records = {**OWN_RECORDS, **LIT_RECORDS}
    by_stem = {k.replace("-", "_"): v for k, v in by_stem.items()}  # the importer writes '_' as '-'
    missing_papers = sorted(set(all_records) - set(by_stem))
    if missing_papers:
        raise SystemExit(f"records for papers not imported: {missing_papers}")
    for stem, tagged in all_records.items():
        tags = [t for t, _ in tagged]
        dup = set(tags) & set(tag_to_uuid)
        if dup or len(set(tags)) != len(tags):
            raise SystemExit(f"duplicate tags in {stem}: {dup}")
        result_id = store.add_extraction_result(th.Legacy.ExtractionQueryResult(
            paper_id=by_stem[stem], extraction_schema_id="schema-1", extracted_data=[r for _, r in tagged],
            potentially_relevant_new_papers=[], model_str="written"))
        uuids = [r["uuid"] for r in store.extraction_results[result_id].extracted_data]
        for tag, uuid in zip(tags, uuids):
            tag_to_uuid[tag] = uuid
            tag_to_paper[tag] = stem
    th.Project.save_theory_store()

    used = set()
    theories = resolve(THEORIES, tag_to_uuid, used)
    # The HTML exporter renders a theory's `unaccounted_for` list but not a law's `contradicting_evidence`,
    # so each law's contradicting evidence is also listed there, named by its law.
    for theory in theories:
        extra = [{"text": f"Against the law '{s['law']['statement_name']}': {e['text']}", "uuids": e["uuids"]}
                 for s in theory["theory_statements"] for e in s["law"].get("contradicting_evidence", [])]
        theory["unaccounted_for"] = theory.get("unaccounted_for", []) + extra
    stored = th.Pipeline.to_theorystore(theories, QUERY, model_str="written", method="written (Workflow 5)")

    # Check the chain: every cited uuid exists among the stored records.
    known = {r["uuid"] for res in store.extraction_results.values() for r in res.extracted_data}
    cited = {u for t in theories for u in json.dumps(t).split('"') if u in tag_to_uuid.values()}
    assert cited <= known, cited - known

    index = {"records": len(tag_to_uuid), "papers": len(by_stem), "papers_with_records": len(all_records),
             "theories": list(stored["theories"]), "uncited_tags": sorted(set(tag_to_uuid) - used),
             "tags": {t: {"uuid": tag_to_uuid[t], "paper": tag_to_paper[t]} for t in sorted(tag_to_uuid)}}
    (HERE / "evidence_index.json").write_text(json.dumps(index, indent=1))
    html = th.Export.export_html()
    repo_relative_paths()
    print(f"{index['records']} records from {index['papers_with_records']} of {index['papers']} papers; "
          f"{len(index['theories'])} theories; {len(index['uncited_tags'])} records uncited; html: {html}")


if __name__ == "__main__":
    main()
