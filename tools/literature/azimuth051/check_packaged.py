# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise the actual packaged marker surface and prerequisite refusals, not RNA fitting."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def require(value,message):
    if not value:raise ValueError(message)


def check(jar,java,panel,out):
    require(not out.exists() and out.parent.is_dir(),'NEW output required');out.mkdir()
    queries=['EGRI1','KLRB1','IGKC','FCER1A','IL7R','il7r','EGR1','Vascual source label']
    genes=out/'genes.txt';genes.write_text('\n'.join(queries)+'\n',encoding='utf8')
    with panel.open(encoding='utf8',newline='') as stream:rows=list(csv.DictReader(stream,delimiter='\t'))
    commands=[]
    def run(label,entry,args,expected):
        argv=[str(java),'-cp',str(jar),'org.jlinalg.cli.'+entry]+[str(x)for x in args]
        process=subprocess.run(argv,capture_output=True,text=True,encoding='utf8',errors='strict',timeout=180)
        (out/(label+'.stdout')).write_text(process.stdout,encoding='utf8')
        (out/(label+'.stderr')).write_text(process.stderr,encoding='utf8')
        require(process.returncode==expected,label+': unexpected exit '+str(process.returncode)+' '+process.stderr)
        commands.append(dict(label=label,argv=argv,exit=process.returncode,expected_exit=expected,
            stderr_sha256=hashlib.sha256(process.stderr.encode()).hexdigest()))
    groups=[('human_pbmc','celltype.l1'),('human_pbmc','celltype.l2'),('human_pbmc','celltype.l3'),('human_liver','celltype.l1'),('human_liver','celltype.l2')]
    total=0
    for reference,level in groups:
        name=reference+'-'+level;target=out/name
        run(name,'AzimuthMarkersCli',['--panel',panel,'--genes',genes,'--reference',reference,'--level',level,'--out',target],0)
        with (target/'membership.tsv').open(encoding='utf8',newline='') as stream:actual=list(csv.DictReader(stream,delimiter='\t'))
        expected=[dict(row,query_gene_present=str(row['gene'] in queries).lower()) for row in rows if row['reference']==reference and row['annotation_level']==level]
        require(actual==expected,'Complete source fields/order/membership differ: '+name);total+=len(actual)
        run(name+'-verify','AzimuthMarkersCli',['--verify',target],0)
    require(total==1246,'Complete two-reference/five-level source population required')
    empty=out/'empty.txt';empty.write_bytes(b'')
    run('empty-query','AzimuthMarkersCli',['--panel',panel,'--genes',empty,'--reference','human_pbmc','--level','celltype.l3','--out',out/'empty-query'],0)
    with (out/'empty-query/membership.tsv').open(encoding='utf8',newline='') as stream:empty_rows=list(csv.DictReader(stream,delimiter='\t'))
    require(len(empty_rows)==566 and all(row['query_gene_present']=='false' for row in empty_rows),'Empty query must preserve all566 original rows as nonmatches')
    duplicate=out/'duplicates.txt';duplicate.write_text('IL7R\nIL7R\n',encoding='utf8')
    run('duplicate-genes','AzimuthMarkersCli',['--panel',panel,'--genes',duplicate,'--reference','human_pbmc','--level','celltype.l2','--out',out/'duplicate-genes'],2)
    require(not (out/'duplicate-genes/COMPLETED.json').exists() and (out/'duplicate-genes/FAILURE.json').exists(),'Invalid duplicate input must not leave a completed prefix')
    run('missing-panel','AzimuthMarkersCli',['--panel',out/'missing.tsv','--genes',genes,'--reference','human_pbmc','--level','celltype.l2','--out',out/'missing-panel'],3)
    run('setup-export','AzimuthToolsCli',['--export-preparation',out/'preparation'],0)
    run('RNA-help','AzimuthToolsCli',['--help'],0)
    result=dict(status='PASS_ACTUAL_PACKAGED_MARKER_COMPONENTS_ONLY_NOT_RNA_MAPPING',
        producing_jar=dict(bytes=jar.stat().st_size,sha256=hashlib.sha256(jar.read_bytes()).hexdigest()),
        commands=commands,complete_marker_rows_checked=1246,all_five_levels_compared=True,empty_query_rows_checked=566,
        new_family_credit=0,whole_goal_complete=False)
    (out/'CONTRACTS.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['jar','java','panel','out']:parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args()
    result=check(args.jar.resolve(strict=True),args.java.resolve(strict=True),args.panel.resolve(strict=True),args.out.absolute())
    print(json.dumps(dict(status=result['status'],commands=len(result['commands']),complete_marker_rows_checked=1246)))
