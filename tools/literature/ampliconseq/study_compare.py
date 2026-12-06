"""Replay the original and Java panel grouping and check the published study numerators."""
import argparse
from collections import Counter,defaultdict
import csv
from decimal import Decimal
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess
from zipfile import ZipFile

from study_tables import sheet


def frequency_check(refs,prepared,read_analysis):
    with ZipFile(next(refs.glob('P056*MOESM3_ESM.zip'))) as z:
        member=next(x for x in z.namelist() if x.endswith('/Sup_Info_Fig_5_all_panels.xlsx'))
        vaf=sheet(BytesIO(z.read(member)),'Sup_Info_Fig_5b')
        amplicons=sheet(BytesIO(z.read(member)),'Sup_Info_Fig_5a')
    values=[Decimal(r['VAF']) for r in vaf]
    avg=sum(values)/len(values)
    assert len(values)==1122 and round(avg,3)==Decimal('0.078')
    ids={r['Donor_ID'] for r in vaf}
    by=defaultdict(list)
    for r in vaf:by[r['Donor_ID']].append(float(r['VAF']))
    with (refs/'P056-runs.tsv').open() as fp:runs={r['run_accession']:r['sample_alias'] for r in csv.DictReader(fp,delimiter='\t')}
    with (read_analysis/'site-level.tsv').open() as fp:sites=[r for r in csv.DictReader(fp,delimiter='\t') if r['study']=='P056']
    per_sample=Counter(r['run'] for r in sites)
    unique=[(float(r['observed_vaf']),by[runs[r['run']]][0]) for r in sites
            if per_sample[r['run']]==1 and len(by[runs[r['run']]])==1]
    assert len(unique)==1
    return dict(rows=len(vaf),unique_samples=len(ids),minimum=float(min(values)),mean=float(avg),
        printed_mean=0.078,printed_count=1122,all_baf_at_least_0_01=all(v>=Decimal('0.01') for v in values),
        supplement_5a_gene_position_rows=len(amplicons),
        unambiguously_linked_selected_vaf_observations=len(unique),
        absolute_difference_for_unambiguously_linked_observation=abs(unique[0][0]-unique[0][1]),
        linkage='The VAF workbook identifies donors but omits variant identities. A comparison uses only a single VAF and single tested site in the same selected donor.')


def grouping(a):
    panels={}
    for panel in ['Inflammation_1','Inflammation_2','all-panels']:
        inputs=a.prepared/(panel+'.tsv')
        original=a.original_root/('original-'+panel)
        if a.original_script:
            original.mkdir(mode=0o700)
            cmd=[a.rscript,'--vanilla',str(a.original_script),'--amplicons',str(inputs),
                 '--reference-sequence-index',str(a.reference_index),'--output',str(original/'amplicon_groups.tsv'),
                 '--amplicon-bed-prefix',str(original/'amplicons'),'--target-bed-prefix',str(original/'targets')]
            subprocess.run(cmd,check=True)
        target=a.out/panel
        subprocess.run(['java','-jar',str(a.jar),'ampliconseq','group-targets','--amplicons',str(inputs),
                        '--reference-index',str(a.reference_index),'--out',str(target)],check=True)
        expected={p.name for p in original.glob('*.bed')}|{'amplicon_groups.tsv'}
        observed={p.name for p in target.glob('*.bed')}|{'amplicon_groups.tsv'}
        assert expected==observed
        for name in expected:
            assert (original/name).read_bytes()==(target/name).read_bytes(),name
        with (target/'amplicon_groups.tsv').open() as fp:groups=list(csv.DictReader(fp,delimiter='\t'))
        with inputs.open() as fp:design={r['ID']:r for r in csv.DictReader(fp,delimiter='\t')}
        assert {r['ID'] for r in groups}==set(design)
        counts=Counter(r['Group'] for r in groups)
        for group in counts:
            for kind in ['amplicons','targets']:
                with (target/(kind+'.'+group+'.bed')).open() as fp:bed=list(csv.reader(fp,delimiter='\t'))
                assert len(bed)==counts[group]
                by_chr=defaultdict(list)
                for chrom,first,last,identifier in bed:
                    r=design[identifier]
                    prefix='Target' if kind=='targets' else 'Amplicon'
                    assert chrom==r['Chromosome'] and int(first)+1==int(r[prefix+'Start']) and last==r[prefix+'End']
                    by_chr[chrom].append((int(first),int(last)))
                for pairs in by_chr.values():
                    ordered=sorted(pairs)
                    assert all(left[1]<=right[0] for left,right in zip(ordered,ordered[1:]))
        panels[panel]=dict(assays=len(groups),groups=len(counts),matched_files=len(expected),
                           complete_ordered_bytes_equal=True,all_bed_coordinates_verified=True)
    return panels


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['refs','prepared','read-analysis','primer-analysis','reference-index','jar','out','original-root']:
        p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--original-script',type=Path)
    p.add_argument('--secondary-run-record',type=Path,
                   help='Optional private evidence describing an additional whole-genome attempt outside the P165 primer comparison.')
    p.add_argument('--rscript',default='Rscript')
    a=p.parse_args();a.out.mkdir(mode=0o700)
    report=json.loads((a.prepared/'tables.json').read_bytes())
    data=json.loads((a.read_analysis/'read-comparison.json').read_bytes())
    for pid in data:report[pid]['read_comparison']=data[pid]
    report['P165']['read_comparison']=json.loads((a.primer_analysis/'primer-comparison.json').read_bytes())
    if a.secondary_run_record:
        record=json.loads(a.secondary_run_record.read_bytes())
        assert record['scope']=='P165 optional whole-genome mapping only'
        report['P165']['additional_whole_genome_attempt']=record
    report['P165']['grouping']=grouping(a)
    report['P056']['reported_vafs']=frequency_check(a.refs,a.prepared,a.read_analysis)
    receipt=dict(status='PASS',schema_version=1,jar_sha256=sha256(a.jar.read_bytes()).hexdigest(),**report)
    (a.out/'STUDY-COMPARISON.json').write_text(json.dumps(receipt,indent=2)+'\n')
