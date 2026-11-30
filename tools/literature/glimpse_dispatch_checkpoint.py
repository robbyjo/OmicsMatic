"""Literal GLIMPSE public dispatch with the complete 201-family catalog preserved.

This checkpoint adds no imputation qualification, family credit or paper review.
The exact prior dispatcher remains available to every historical verifier.
"""
import argparse
import json
import os
from pathlib import Path

import whatshap_workflow_catalog as prior
from whatshap_dispatch_checkpoint import delta, identity

ROOT = Path(__file__).resolve().parents[2]
CLI = prior.dispatch.CLI
BEFORE = 'docs/literature/glimpse-dispatch-validation'
COMPAT = prior.DATA + '/glimpse-dispatch-shared-source-compatibility.json'
EDITS = [
    ('        if (arguments.length > 0 && arguments[0].equals("genomic-signal"))',
     '        if (arguments.length > 0 && arguments[0].equals("glimpse-tools"))\n'
     '            return GlimpseToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
     '        if (arguments.length > 0 && arguments[0].equals("genomic-signal"))'),
    ('              java -jar omicsmatic-<version>.jar whatshap-tools --help\n',
     '              java -jar omicsmatic-<version>.jar whatshap-tools --help\n'
     '              java -jar omicsmatic-<version>.jar glimpse-tools --help\n')]


class PriorRoot:
    def __init__(self, root):
        self.root = root

    def __truediv__(self, name):
        return self.root / (BEFORE + '/JLinAlgCli-before.java.txt' if str(name) == CLI else name)

    def resolve(self):
        return self.root.resolve()


def changed(before):
    after = before
    for old, new in EDITS:
        old, new = old.encode(), new.encode()
        prior.require(after.count(old) == 1, 'Public GLIMPSE dispatch insertion is not unique')
        after = after.replace(old, new, 1)
    return after


def compatibility(root):
    before = (root / BEFORE / 'JLinAlgCli-before.java.txt').read_bytes()
    after = (root / CLI).read_bytes()
    prior.require(after == changed(before), 'Only literal GLIMPSE dispatch/help additions are permitted')
    record = prior.read(root / BEFORE / 'CHECKPOINT.json')
    prior.require(record['before'] == identity(before) and record['after'] == identity(after)
                  and record['scientific_source_modified'] is False and record['catalog_credit'] == 0,
                  'Public GLIMPSE interface checkpoint differs')
    baseline = prior.read(root / prior.FOLDER / 'BASELINE.json')
    prior.require(baseline['sources'][CLI] == identity(before), 'Complete201-family dispatcher predecessor differs')
    return dict(schema_version=1, status='passed-dispatch-catalog-only-source-deltas', tool_ids=['glimpse'],
                scope='Literal GLIMPSE command/help additions only; no scientific code, old identity refresh, family credit or paper-review credit.',
                paths=[delta(CLI, before, after)])


def check(root):
    prior.require(prior.read(root / COMPAT) == compatibility(root), 'Literal GLIMPSE dispatcher inverse differs')
    totals = prior.check(PriorRoot(root))
    prior.require(totals == prior.totals(), 'Complete201-family catalog or historical qualifications differ')
    return dict(status='PASS_LITERAL_GLIMPSE_DISPATCH_AND_COMPLETE_201_FAMILY_PREDECESSOR', totals=totals,
                catalog_credit=0, whole_workflow_qualified=False, whole_goal_complete=False)


def apply(root, private):
    prior.require(private.is_dir() and private.is_relative_to(root / 'build'), 'Require existing task-owned private build directory')
    prior.require(not (root / BEFORE).exists() and not (root / COMPAT).exists(), 'Public dispatch checkpoint must use new paths')
    prior.require(prior.check(root) == prior.totals(), 'The complete201-family catalog must pass before public source mutation')
    before = (root / CLI).read_bytes()
    after = changed(before)
    stage = private / 'glimpse-dispatch-stage.java'
    prior.require(not stage.exists(), 'Unique private dispatcher staging path required')
    folder = root / BEFORE
    folder.mkdir()
    (folder / '.gitattributes').write_bytes(b'* -text whitespace=cr-at-eol\n')
    (folder / 'JLinAlgCli-before.java.txt').write_bytes(before)
    (folder / 'CHECKPOINT.json').write_bytes(prior.encoded(dict(status='LITERAL_ARGUMENT_DISPATCH_AND_HELP_ONLY',
        before=identity(before), after=identity(after), source_before=BEFORE+'/JLinAlgCli-before.java.txt',
        scientific_source_modified=False, catalog_credit=0, paper_review_credit=0, whole_workflow_qualified=False)))
    prior.require((root / CLI).read_bytes() == before, 'Concurrent public dispatcher edit')
    stage.write_bytes(after)
    os.replace(stage, root / CLI)
    (root / COMPAT).write_bytes(prior.encoded(compatibility(root)))
    return check(root)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--private', type=Path)
    parser.add_argument('--apply', action='store_true')
    arguments = parser.parse_args()
    if arguments.apply:
        prior.require(arguments.private is not None, 'Apply requires a private staging directory')
        result = apply(arguments.root.resolve(), arguments.private.resolve())
    else:
        result = check(arguments.root.resolve())
    print(json.dumps(result, indent=2))
