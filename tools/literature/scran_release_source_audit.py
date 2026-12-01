"""Inspect exact official scran sources without extraction, installation or execution."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import sys
import tarfile
import urllib.error
import urllib.request


ROOT = Path(__file__).resolve().parents[2]
PACKAGES = {
    '1.28.2': ('3.17', 1802312, 'adcae27f5a2411c86b5781c9d3d8fef4ecfd675e4e004fd1957a6747822e45d1'),
    '1.30.2': ('3.18', 1802446, '7adf3d32a8dabecc4ebe08bc076604d98a372a5330b8cef5eac8a2d63c296419'),
    '1.34.0': ('3.20', 1849559, '3b7b4e1d827e79f063aed2c79b58f54106e059008c9dac4bcac89fb5cad625be'),
}
CHECKS = {
    'R/findMarkers.R': ['fit <- FUN(x, groups, ..., log.p=TRUE, BPPARAM=BPPARAM)', 'output <- combineMarkers('],
    'R/pairwiseTTests.R': ['if (!is.null(block) && !is.null(design))', 'else if (!is.null(design))',
        '.fit_lm_internal(x, subset.row, groups, design=design', 'full.design <- model.matrix(~0 + groups)',
        'full.design <- cbind(full.design, design)', 'stats <- fitLinearModel(x, full.design',
        'sigma2 <- stats$variance', 'no residual d.f. in design matrix for variance estimation'],
    'R/buildSNNGraph.R': ['makeSNNGraph(input, ..., BPPARAM=BPPARAM)',
        '.buildSNNGraph(reducedDim(x, use.dimred), d=NA, transposed=TRUE, ...)'],
}


def require(value, message):
    if not value:
        raise ValueError(message)


def pin(raw):
    return dict(bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())


def collect(root, offline):
    review_path = root / 'docs/literature/scran-source-audit/SOURCE-REVIEW.json'
    primary = json.loads(review_path.read_bytes())
    require(primary['status'] == 'PASS_FROZEN_PRIMARY_XML_SCRAN_ROLE_CENSUS_ONLY'
            and {key: role['reported_edition'] for key, role in primary['paper_roles'].items()}
            == dict(P051='1.34.0', P082='1.28.2', P087='1.30.2'), 'Exact primary source edition roles required')
    releases = {}
    for edition, (release, length, sha) in PACKAGES.items():
        filename = 'scran_' + edition + '.tar.gz'
        url = 'https://bioconductor.org/packages/' + release + '/bioc/src/contrib/' + filename
        if offline is None:
            request = urllib.request.Request(url, headers={'User-Agent': 'OmicsMatic-source-review'})
            with urllib.request.urlopen(request, timeout=45) as response:
                raw = response.read(length + 1)
        else:
            with (offline / filename).open('rb') as stream:
                raw = stream.read(length + 1)
        require(pin(raw) == dict(bytes=length, sha256=sha), 'Complete original source archive differs: ' + edition)
        selected = {}
        with tarfile.open(fileobj=io.BytesIO(raw), mode='r:gz') as archive:
            require(len(archive.getmembers()) < 5000 and sum(x.size for x in archive.getmembers()) < 64000000,
                    'Original source archive exceeds bounded inspection capacity')
            for name in ['DESCRIPTION', *CHECKS]:
                member = archive.getmember('scran/' + name)
                require(member.isfile() and 0 < member.size < 2000000, 'Expected regular original source member: ' + name)
                content = archive.extractfile(member).read()
                text = content.decode('utf8')
                require(len(content) == member.size, 'Incomplete original source member')
                if name == 'DESCRIPTION':
                    require(re.search(r'^Version: ' + re.escape(edition) + r'$', text, re.M)
                            and re.search(r'^License: GPL-3$', text, re.M), 'Original version/license declaration differs')
                else:
                    require(all(token in text for token in CHECKS[name]), 'Reviewed original API branch changed: ' + edition + ':' + name)
                selected[name] = pin(content)
        releases[edition] = dict(url=url, archive=pin(raw), bioconductor_release=release,
                                 declared_license='GPL-3', selected_source_members=selected)
    return dict(schema_version=1, status='PASS_PINNED_ORIGINAL_SCRAN_STATIC_SOURCE_REVIEW_ONLY',
        primary_source_review=pin(review_path.read_bytes()), releases=releases,
        findings=[
            dict(id='marker-dispatch', source='R/findMarkers.R', lines=[121, 146],
                 finding='findMarkers forwards additional arguments to the chosen pairwise test and combines its statistics through combineMarkers.'),
            dict(id='design-branch', source='R/pairwiseTTests.R', lines=[97, 115, 176, 189, 339, 405],
                 finding='A supplied design selects the fitted linear-model path rather than the default Welch path. Source code creates group terms itself, appends the supplied design and uses gene-wise residual variance and residual degrees of freedom.'),
            dict(id='design-integrity', source='R/pairwiseTTests.R', lines=[176, 189, 344, 377],
                 finding='block and design are mutually exclusive. The combined group/design matrix must have independent columns and residual degrees of freedom. The original removes a named intercept with a warning and floors residual variance at1e-8; these are upstream behaviors, not native repairs.'),
            dict(id='graph-reduction', source='R/buildSNNGraph.R', lines=[71, 75, 125, 130],
                 finding='buildSNNGraph delegates graph construction to bluster. The named reduced-dimension path uses that complete reduction with d=NA and transposed=TRUE, rather than applying a second default50-component PCA.')],
        paper_compatibility=dict(P082=dict(design_argument_supported_by_reported_release=True,
            design_branch_is_default_Welch_test=False, exact_author_model_matrix_known=False,
            note='The paper describes both Welch tests and a cell-type/structural-variant-group design. Do not assert that a simple covariate-adjusted Welch calculation or duplicated group columns reproduce it. Inspect the author notebook and preserve any actual source refusal.')),
        limitations=['Static source inspection only; no R package was installed or executed.',
            'Matched API tokens and source identities do not prove numerical equivalence, runtime compatibility or an author recipe.',
            'Dependency versions, full-rank author designs, graph settings and original complete inputs still require qualification.'],
        review_script=pin((root / 'tools/literature/scran_release_source_audit.py').read_bytes()),
        archives_extracted_to_filesystem=False, download_caches_created=False,
        runtime_installation_attempted=False, runtime_qualified=False, author_recipe_reproduced=False,
        catalog_modified=False, catalog_credit=0, whole_goal_complete=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--allow-download', action='store_true')
    inputs.add_argument('--offline-files', type=Path)
    outputs = parser.add_mutually_exclusive_group(required=True)
    outputs.add_argument('--out', type=Path)
    outputs.add_argument('--check', type=Path)
    args = parser.parse_args()
    try:
        report = collect(args.root.resolve(), None if args.offline_files is None else args.offline_files.resolve())
        if args.out is not None:
            with args.out.open('xb') as stream:
                stream.write((json.dumps(report, indent=2) + '\n').encode())
        else:
            require(json.loads(args.check.read_bytes()) == report, 'Pinned original static source review differs')
        print(json.dumps(dict(status=report['status'], original_releases=list(report['releases']), runtime_qualified=False, catalog_credit=0)))
    except Exception as error:
        unavailable = isinstance(error, (urllib.error.URLError, TimeoutError, PermissionError, FileNotFoundError))
        print(('SKIP3' if unavailable else 'FAIL2') + ' - SOURCE REVIEW INCOMPLETE: ' + str(error)
              + '\nNo runtime qualification or catalog credit. Supply the exact permitted offline source archives or diagnose the source identity/API failure; do not refresh saved hashes.', file=sys.stderr)
        sys.exit(3 if unavailable else 2)
