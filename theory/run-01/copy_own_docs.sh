#!/usr/bin/env bash
# Copy the project's own documents into papers/ as markdown papers for the theorizer (run 01).
# Run from the repository root: bash theory/run-01/copy_own_docs.sh
# GitHub logins are replaced by the first name; nothing else is changed.
set -euo pipefail
P=theory/run-01/papers
mkdir -p "$P"
REV=$(git rev-parse --short HEAD)
head_md(){ echo "# $2"; echo; echo "*entropy-age repository, file \`$1\` at commit $REV, copied 2026-12-11.*"; echo; }
cp_md(){ { head_md "$1" "$2"; cat "$1"; } | sed 's/anton[k]ulaga/Anton/g' > "$P/$3.md"; }
cp_csv(){ { head_md "$1" "$2"; echo '```csv'; cat "$1"; echo '```'; } > "$P/$3.md"; }
cp_md manuscript/paper.md "Own paper: Active promoters drift less with age across human tissues and mammals (manuscript)" own_paper
cp_md manuscript/supplement_results.md "Own supplement: Supplementary results (Notes 5-16)" own_supplement_results
cp_md manuscript/supplement.md "Own supplement: Supplementary information (Notes 1-4, tables)" own_supplement
cp_md docs/CLAIMS.md "Own claims ledger (CLAIMS.md)" own_claims
cp_md docs/model.md "Own model notes: the simulation models in equations (model.md)" own_model
cp_md docs/BEYOND_SHIELD.md "Own ideas beyond the shield (BEYOND_SHIELD.md)" own_beyond_shield
cp_md docs/extension.md "Own extension log: is stochasticity gene- and cell-type-specific because of selection? (extension.md)" own_extension
cp_md docs/NOVELTY_REVIEW.md "Own novelty review (NOVELTY_REVIEW.md)" own_novelty_review
cp_md docs/CHANGELOG.md "Own changelog (CHANGELOG.md, newest first)" own_changelog
cp_csv docs/evidence_matrix.csv "Own evidence matrix (evidence_matrix.csv): results scored against hypotheses" own_evidence_matrix
cp_csv docs/forest_series.csv "Own forest of series (forest_series.csv): housekeeping gap per series" own_forest_series
cp_csv docs/planned_tests.csv "Own planned tests (planned_tests.csv)" own_planned_tests
{ echo "# Own recent git history (subjects of commits since 2026-11-20)"; echo
  echo "*entropy-age repository, \`git log --since=2026-11-20 --format='%h %ad %s' --date=short\` at $REV.*"; echo
  git log --since=2026-11-20 --format='- %h %ad %s' --date=short "$REV"; } | sed 's/anton[k]ulaga/Anton/g' > "$P/own_git_log.md"
