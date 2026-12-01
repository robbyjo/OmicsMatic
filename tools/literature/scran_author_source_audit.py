"""Read pinned P082 figure notebooks as provenance; never execute or copy author code."""
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import re
import sys
import urllib.error
import urllib.request


ROOT = Path(__file__).resolve().parents[2]
REPOSITORY = 'amleppa/scNOVA-CITE_paper'
COMMIT = '34dba322b1be72b40ca4c0e76fe31fada5668f66'
INITIAL_COMMIT = '3d64172fccd7cb8082d2e33fcb9edc779ab502f3'
NOTEBOOKS = {
    'RScripts/Figure1.Rmd': 'f2dec3645f7526662095fac6e78e57b2eabbccc0',
    'RScripts/Figure2.Rmd': '4da327a2aa727d8e1730cb89a32dc642867f358a',
    'RScripts/Figure3.Rmd': '686157fd8cc8aaea66145efe5bb005eb93c33e19',
    'RScripts/Figure4.Rmd': '4461645b4dbeac310bef78846c1def067921a7cf',
    'RScripts/Figure5.Rmd': '4d60c8af80df8a87f7db123b62b51e6bf2d7040b',
    'RScripts/Figure6_7_celltype.Rmd': '68204d4883413baa684a181fbbd40460be6adbe4',
    'RScripts/Figure6_CITE-seq.Rmd': '20bc7cb8baa86822850b59d8047e1431a7fc6f41',
    'RScripts/Figure7_CITE-seq.Rmd': 'da8278ad6bbe4499d7da8603d2c00150737a9167',
}
PATTERN = re.compile(r'\bscran\b|\b(?:findMarkers|pairwiseTTests|buildSNNGraph|modelGeneVar|getTopHVGs|model\.matrix)\s*\(')


def require(value, message):
    if not value:
        raise ValueError(message)


def pin(raw):
    return dict(bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())


def fetch(url, maximum=4000000):
    request = urllib.request.Request(url, headers={'User-Agent': 'OmicsMatic-read-only-author-source-review',
                                                  'Accept': 'application/vnd.github+json'})
    with urllib.request.urlopen(request, timeout=45) as response:
        raw = response.read(maximum + 1)
    require(len(raw) <= maximum, 'Pinned author-source response exceeds inspection capacity')
    return raw


def collect(root):
    base = 'https://api.github.com/repos/' + REPOSITORY
    trees = {}
    for commit in [COMMIT, INITIAL_COMMIT]:
        tree = json.loads(fetch(base + '/git/trees/' + commit + '?recursive=1'))
        require(not tree['truncated'] and len(tree['tree']) < 1000, 'Complete pinned author tree required')
        notebooks = {x['path']: x for x in tree['tree'] if x['type'] == 'blob' and x['path'].lower().endswith('.rmd')}
        require({path: value['sha'] for path, value in notebooks.items()} == NOTEBOOKS, 'Pinned complete notebook population differs')
        trees[commit] = dict(tree_sha=tree['sha'], entries=len(tree['tree']), notebook_git_blobs=NOTEBOOKS,
                             top_level_license_files=[x['path'] for x in tree['tree'] if '/' not in x['path']
                                 and re.match(r'(?i)^(licen[sc]e|copying)(\.|$)', x['path'])])

    def inspect(item):
        path, blob = item
        raw = fetch('https://raw.githubusercontent.com/' + REPOSITORY + '/' + COMMIT + '/' + path, 2000000)
        require(hashlib.sha1(b'blob ' + str(len(raw)).encode() + b'\0' + raw).hexdigest() == blob, 'Original notebook Git blob differs')
        text = raw.decode('utf8');lines = text.splitlines()
        sites = [i + 1 for i, line in enumerate(lines) if PATTERN.search(line)]
        require(not sites, 'Previously absent upstream scran/model call appears in a pinned notebook')
        findings = []
        for i, line in enumerate(lines):
            if 'markers.df <- readxl::read_excel(' in line:
                require("'./data/Supplementary_tables.xlsx'" in line, 'Original marker-table source differs')
                findings.append(dict(line=i + 1, kind='loads_precomputed_supplementary_marker_table', line_sha256=pin(line.encode())['sha256']))
            if 'filter(FDR < 0.05 & summary.logFC > 0.25 & Group' in line:
                findings.append(dict(line=i + 1, kind='downstream_pathway_input_filter', FDR_comparison='LT', FDR_threshold='0.05',
                                     effect_column='summary.logFC', effect_comparison='GT', effect_threshold='0.25',
                                     line_sha256=pin(line.encode())['sha256']))
        expected = [dict(line=x['line'], kind=x['kind']) for x in findings]
        if path.endswith('Figure6_CITE-seq.Rmd'):
            require(expected == [dict(line=248, kind='loads_precomputed_supplementary_marker_table'),
                                 dict(line=251, kind='downstream_pathway_input_filter'), dict(line=255, kind='downstream_pathway_input_filter')],
                    'Original Figure6 downstream marker context differs')
        elif path.endswith('Figure7_CITE-seq.Rmd'):
            require(expected == [dict(line=165, kind='loads_precomputed_supplementary_marker_table'),
                                 dict(line=168, kind='downstream_pathway_input_filter'), dict(line=172, kind='downstream_pathway_input_filter')],
                    'Original Figure7 downstream marker context differs')
        else:
            require(not findings, 'Unreviewed additional downstream marker context')
        return dict(path=path, url='https://github.com/' + REPOSITORY + '/blob/' + COMMIT + '/' + path,
                    git_blob=blob, file=pin(raw), upstream_scran_or_model_call_sites=sites, reviewed_downstream_contexts=findings)

    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        notebooks = list(pool.map(inspect, NOTEBOOKS.items()))
    primary = root / 'docs/literature/scran-source-audit/SOURCE-REVIEW.json'
    releases = root / 'docs/literature/scran-source-audit/RELEASE-SOURCE-REVIEW.json'
    require(json.loads(primary.read_bytes())['paper_roles']['P082']['reported_edition'] == '1.28.2', 'Primary scran edition role differs')
    return dict(schema_version=1, status='PASS_READ_ONLY_PINNED_P082_FIGURE_NOTEBOOK_REVIEW_ONLY',
        repository=REPOSITORY, source_commit=COMMIT, initial_code_commit=INITIAL_COMMIT, trees=trees, notebooks=notebooks,
        all8_notebook_blobs_identical_in_both_pinned_trees=True, notebook_source_calls_found=0,
        primary_review=pin(primary.read_bytes()), original_release_review=pin(releases.read_bytes()),
        findings=['The eight source figure notebooks do not contain the reviewed scran entry points or a model.matrix call.',
            'Figure6 and Figure7 load precomputed Supplementary Table10 marker results before pathway analysis.',
            'Their pathway filters use strict FDR<0.05 and summary.logFC>0.25. Preserve these stage-specific criteria separately from the primary Methods FDR/effect criteria.',
            'The complete upstream author model matrix, two-sided/upregulated-selection interaction and literal Methods effect notation remain unresolved.'],
        author_recipe_reproduced=False, exact_upstream_author_design_known=False, historical_execution_authenticated=False,
        licensing='Read-only provenance inspection. No repository-level license file was found in the pinned trees. No author notebook source is copied into this project or executed.',
        source_code_redistributed=False, author_code_executed=False, study_data_downloaded=False, download_caches_created=False,
        review_script=pin((root / 'tools/literature/scran_author_source_audit.py').read_bytes()),
        runtime_qualified=False, catalog_modified=False, catalog_credit=0, whole_goal_complete=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--allow-download', action='store_true', required=True)
    outputs = parser.add_mutually_exclusive_group(required=True)
    outputs.add_argument('--out', type=Path)
    outputs.add_argument('--check', type=Path)
    args = parser.parse_args()
    try:
        report = collect(args.root.resolve())
        if args.out is not None:
            with args.out.open('xb') as stream:
                stream.write((json.dumps(report, indent=2) + '\n').encode())
        else:
            require(json.loads(args.check.read_bytes()) == report, 'Pinned author-source review differs')
        print(json.dumps(dict(status=report['status'], source_notebooks_checked=8, exact_author_design_known=False, catalog_credit=0)))
    except Exception as error:
        unavailable = isinstance(error, (urllib.error.URLError, TimeoutError, PermissionError, FileNotFoundError))
        print(('SKIP3' if unavailable else 'FAIL2') + ' - AUTHOR SOURCE REVIEW INCOMPLETE: ' + str(error)
              + '\nNo author recipe or runtime qualification. Supply permitted read-only source access or diagnose the pinned source failure; do not refresh identities.', file=sys.stderr)
        sys.exit(3 if unavailable else 2)
