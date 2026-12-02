"""Build the DEPICT qualification from observed upstream, packaged and portable checks."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from prepare_release import SHA, hashfile

SOURCES=['src/main/java/org/jlinalg/cli/DepictToolsCli.java','src/main/java/org/jlinalg/cli/DepictEnrichment.java',
         'src/main/resources/org/jlinalg/omics/depict194/runtime-reference.tsv','src/test/java/org/jlinalg/cli/DepictToolsCliTest.java']
SOURCES+=['tools/literature/depict/'+n+'.py' for n in ['prepare_release','mirror_references','source_roles','original_control','compare_enrichment','verify_saved_control','qualify_release']]


def read(path):
    return json.loads(path.read_bytes())


def qualify(work):
    compiled=work/'compiled'
    jar=hashfile(compiled/'cli/omicsmatic-0.4.1.jar')
    xml=ET.parse(compiled/'test-results/test/TEST-org.jlinalg.cli.DepictToolsCliTest.xml').getroot()
    tests={n:int(xml.attrib[n]) for n in ('tests','failures','errors','skipped')}
    if tests!=dict(tests=3,failures=0,errors=0,skipped=0):
        raise ValueError('Incomplete Java regression run')
    refusals=read(work/'REFUSALS.json')
    if [(r['case'],r['exit']) for r in refusals]!=[('missing release',3),('existing output',2),('background name mismatches 49 loci',2)] or not all(r['action_present'] for r in refusals):
        raise ValueError('Incomplete prerequisite or failure controls')
    qualification=dict(status='PASS_DEPICT_REL194_PREPARED_LOCI_ENRICHMENT',jar_sha256=jar,source_archive_sha256=SHA,
        gcs_reference=read(ROOT/'docs/literature/depict-rel194/REFERENCE-GCS.json'),focused_java_tests=tests,linux_refusals=refusals,comparisons={},
        portable_saved_verification={},original_runs={},packaged_runs={},
        workflow_source_sha256_lf={p:hashlib.sha256((ROOT/p).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in SOURCES},
        published_reference_loci=49,original_background_files=495,configured_null_draws=500,configured_fdr_repetitions=50,
        validation_scope='Public LDL software control on prepared loci. Author GWAS cohorts and their downstream analyses remain untested.')
    for mode,size in [('tissues',209),('gene-sets',10968)]:
        audit=read(work/('comparison-'+mode+'.json'))
        upstream=read(work/('original-'+mode+'.json'))
        portable=read(work/('windows-'+mode)/'PORTABLE.json')
        fit=work/('windows-'+mode)/('packaged-'+mode)
        marker=read(fit/'COMPLETED.json')
        inputs=read(fit/'request.json')
        table='enrichment_'+('tissueenrichment' if mode=='tissues' else 'genesetenrichment')+'.txt'
        if not (audit['complete_unique_terms']==upstream['expected']==upstream['observed']==marker['audit']['rows']==size
                and upstream['exit']==0 and inputs['background_files']==495 and inputs['prepared_loci']==49
                and upstream['scientific_sha256']==audit['original_sha256'] and audit['packaged_sha256']==hashfile(fit/table)
                and portable['jar_sha256']==jar and [r['exit'] for r in portable['checks']]==[0,2,2,0]
                and audit['all_term_annotations_and_top_gene_values_equal']):
            raise ValueError('Incomplete or inconsistent '+mode+' evidence')
        if not (inputs['command'][10:13]==(['0','0','1'] if mode=='tissues' else ['0','1','0'])):
            raise ValueError('Wrong provider role selected')
        qualification['comparisons'][mode]=audit
        qualification['portable_saved_verification'][mode]=portable
        qualification['original_runs'][mode]={k:v for k,v in upstream.items() if k!='command'}
        qualification['packaged_runs'][mode]=dict(threads=inputs['threads'],completed_profile=marker['profile'],audit=marker['audit'],
            captured_background_files=inputs['background_files'],release_files=len(inputs['release_files']),
            completion_sha256=hashfile(fit/'COMPLETED.json'))
    return qualification


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('new_report',type=Path)
    args=p.parse_args()
    report=qualify(args.work)
    with args.new_report.open('x',encoding='utf8') as stream:
        json.dump(report,stream,indent=2)
        stream.write('\n')
    print(report['status'])
