"""Literal scran command and status-copy changes, preserving original evidence.

No scientific implementation, runtime binding or historical identity is changed.
Historical checks see the exact original sources through the explicit inverse.
"""
import argparse
import json
import os
from pathlib import Path

import glimpse_workflow_catalog as prior
from whatshap_dispatch_checkpoint import delta, identity

ROOT=Path(__file__).resolve().parents[2]
CLI=prior.dispatch.CLI
ENTRY='src/main/java/org/jlinalg/cli/ScranToolsCli.java'
SETUP='src/main/resources/org/jlinalg/omics/scran/SETUP.md'
BEFORE='docs/literature/scran-dispatch-validation'
COMPAT=prior.DATA+'/scran-dispatch-shared-source-compatibility.json'
Q='docs/literature/scran-editions-validation/QUALIFICATION.json'
ORIGINALS={CLI:'JLinAlgCli-before.java.txt',ENTRY:'ScranToolsCli-before.java.txt',SETUP:'SETUP-before.md.txt'}
EDITS={
    CLI:[
        ('        if (arguments.length > 0 && arguments[0].equals("genomic-signal"))',
         '        if (arguments.length > 0 && arguments[0].equals("scran-tools"))\n'
         '            return ScranToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
         '        if (arguments.length > 0 && arguments[0].equals("genomic-signal"))'),
        ('              java -jar omicsmatic-<version>.jar glimpse-tools --help\n',
         '              java -jar omicsmatic-<version>.jar glimpse-tools --help\n'
         '              java -jar omicsmatic-<version>.jar scran-tools --help\n')],
    ENTRY:[
        ('Original scran workflow integration under qualification.',
         'Original scran scoped workflow integration.'),
        ('Integration under qualification; no whole scran family credit yet.',
         'Scoped operations qualified; unsupported options remain under qualification.')],
    SETUP:[
        ('**Under qualification:** no whole scran family or author workflow is credited.',
         '**Scoped original workflows:** consult the current edition-specific qualification.'),
        ('historical author environments. The multi-edition execution qualification is',
         'historical author environments. Execution qualification is recorded separately;'),
        ("pending; consult the project's current qualification record before analysis.",
         "consult the project's current qualification record for the selected edition.")]
}


class PriorRoot:
    def __init__(self,root):self.root=root

    def __truediv__(self,name):
        name=str(name)
        return self.root/(BEFORE+'/'+ORIGINALS[name] if name in ORIGINALS else name)

    def resolve(self):return self.root.resolve()


def changed(name,before):
    prior.require(name in EDITS,'Only declared scran interface/status paths are eligible')
    after=before
    for old,new in EDITS[name]:
        old,new=old.encode(),new.encode()
        prior.require(after.count(old)==1,'Literal scran interface/status edit is not unique: '+name)
        after=after.replace(old,new,1)
    return after


def exact_delta(name,before,after):
    prior.require(after==changed(name,before),'Only the declared literal scran command/status changes are permitted: '+name)
    return delta(name,before,after)


def compatibility(root):
    record=prior.read(root/BEFORE/'CHECKPOINT.json')
    baseline=prior.read(root/prior.FOLDER/'BASELINE.json')
    qualification=prior.read(root/Q)
    prior.require(set(record['paths'])==set(ORIGINALS) and record['scientific_source_modified'] is False
                  and record['catalog_credit']==record['paper_review_credit']==0,'Exact scran interface checkpoint required')
    rows=[]
    for name,archive in ORIGINALS.items():
        before=(root/BEFORE/archive).read_bytes();after=(root/name).read_bytes()
        rows.append(exact_delta(name,before,after))
        prior.require(record['paths'][name]==dict(before=identity(before),after=identity(after),source_before=BEFORE+'/'+archive),
                      'Scran interface checkpoint identity differs: '+name)
        expected=baseline['sources'][CLI] if name==CLI else qualification['scientific_sources'][name]
        prior.require(identity(before)==expected,'Historical qualified source must remain exact: '+name)
    return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_ids=['scran'],
                scope='Literal common-command dispatch and current status copy only. Scientific statements, arguments, algorithms, original runtime/source checks and saved identities remain unchanged.',
                paths=rows)


def check(root):
    prior.require(prior.read(root/COMPAT)==compatibility(root),'Exact scran interface inverse differs')
    totals=prior.check(PriorRoot(root))
    prior.require(totals==prior.totals(),'Complete202-family predecessor must remain unchanged')
    return dict(status='PASS_LITERAL_SCRAN_INTERFACE_AND_COMPLETE_202_FAMILY_PREDECESSOR',totals=totals,
                catalog_credit=0,whole_goal_complete=False)


def apply(root,private):
    prior.require(private.is_dir() and private.is_relative_to(root/'build'),'Existing task-owned staging directory required')
    prior.require(not(root/BEFORE).exists() and not(root/COMPAT).exists(),'New scran interface checkpoint paths required')
    prior.require(prior.check(root)==prior.totals(),'Complete202-family predecessor must pass before interface mutation')
    before={name:(root/name).read_bytes() for name in ORIGINALS}
    after={name:changed(name,data) for name,data in before.items()}
    folder=root/BEFORE;folder.mkdir()
    (folder/'.gitattributes').write_bytes(b'* -text whitespace=cr-at-eol\n')
    for name,archive in ORIGINALS.items():(folder/archive).write_bytes(before[name])
    (folder/'CHECKPOINT.json').write_bytes(prior.encoded(dict(schema_version=1,status='LITERAL_SCRAN_COMMAND_AND_STATUS_COPY_ONLY',
        paths={name:dict(before=identity(before[name]),after=identity(after[name]),source_before=BEFORE+'/'+ORIGINALS[name]) for name in ORIGINALS},
        scientific_source_modified=False,catalog_credit=0,paper_review_credit=0,whole_goal_complete=False)))
    prior.require(all((root/name).read_bytes()==data for name,data in before.items()),'Concurrent source change before scran interface mutation')
    for index,(name,data) in enumerate(after.items()):
        stage=private/('scran-interface-'+str(index));prior.require(not stage.exists(),'New interface staging file required')
        stage.write_bytes(data);os.replace(stage,root/name)
    (root/COMPAT).write_bytes(prior.encoded(compatibility(root)))
    return check(root)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=ROOT);parser.add_argument('--private',type=Path);parser.add_argument('--apply',action='store_true')
    args=parser.parse_args()
    if args.apply:
        prior.require(args.private is not None,'Apply requires a task-owned staging directory')
        value=apply(args.root.resolve(),args.private.resolve())
    else:value=check(args.root.resolve())
    print(json.dumps(value,indent=2))
