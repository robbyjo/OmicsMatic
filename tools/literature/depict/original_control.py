"""Run the original rel194 Java enrichment entry point on its published 49-locus example."""
import argparse
import configparser
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import time

from prepare_release import BACKGROUND


def run(release,mode,out,threads):
    cfg=configparser.ConfigParser()
    cfg.read(release/'example/ldl_teslovich_nature2010.cfg')
    misc=cfg['MISC SETTINGS']
    def path(key):
        return str(release/misc[key])
    out.mkdir(mode=0o700)
    jar=release/'src/java/dist/Depict.jar'
    loci=release/'example/ldl_teslovich_nature2010_loci.txt'
    background=release/'data/backgrounds'/BACKGROUND
    if len(list(background.glob('permutation*.txt.gz')))!=495:
        raise ValueError('Expected all 495 original LDL background files.')
    # The source config uses a four-set example. The full release matrix is
    # explicitly selected for the 10,968-set control.
    cofunc=(str(release/'data/reconstituted_genesets/reconstituted_genesets_150901.binary')
            if mode=='gene-sets' else path('reconstituted_genesets_file'))
    args=[shutil.which('java'),'-Xms512M','-Xmx'+misc['heap_size_in_mb']+'M','-XX:+UseParallelGC','-XX:ParallelGCThreads=3',
          '-jar',str(jar),str(background)+'/',str(loci),'enrichment','0',str(int(mode=='gene-sets')),str(int(mode=='tissues')),
          str(threads),str(out),cofunc,path('depict_gene_annotation_file'),path('tissue_expression_file')]
    args += [misc[name] for name in ['max_top_genes_for_gene_set','nr_repititions','nr_permutations','mhc_start_bp','mhc_end_bp']]
    args += [path(name) for name in ['go_mapping_file','mgi_mapping_file','inweb_mapping_file','tissue_mapping_file','eqtl_mapping_file','eqtl_file']]
    args += ['0',misc['leave_out_chr']]
    started=time.monotonic()
    with (out/'stdout.txt').open('xb') as stdout,(out/'stderr.txt').open('xb') as stderr:
        result=subprocess.run(args,cwd=out,stdout=stdout,stderr=stderr)
    scientific=out/('enrichment_genesetenrichment.txt' if mode=='gene-sets' else 'enrichment_tissueenrichment.txt')
    expected=10968 if mode=='gene-sets' else 209
    raw=scientific.read_bytes() if scientific.is_file() else b''
    report=dict(mode=mode,command=args,exit=result.returncode,elapsed_seconds=time.monotonic()-started,
                expected=expected,observed=len(raw.splitlines())-1 if raw else 0,scientific_sha256=hashlib.sha256(raw).hexdigest(),
                upstream_random_seed='Not configurable in the original Java model',author_cohort=False)
    (out/'control.json').write_text(json.dumps(report,indent=2)+'\n')
    if result.returncode or report['observed']!=expected:
        raise ValueError('Incomplete original enrichment. Inspect stdout.txt, stderr.txt and control.json.')
    print(json.dumps({k:v for k,v in report.items() if k!='command'}))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('release',type=Path)
    parser.add_argument('mode',choices=['gene-sets','tissues'])
    parser.add_argument('new_output',type=Path)
    parser.add_argument('--threads',type=int,default=4)
    args=parser.parse_args()
    if args.threads<1: parser.error('threads must be positive')
    run(args.release.resolve(strict=True),args.mode,args.new_output.resolve(),args.threads)
