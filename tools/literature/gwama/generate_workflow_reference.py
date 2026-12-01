"""Run complete unmodified GWAMA cohorts; retain literal input/output controls, never C++ binaries."""
import argparse
import base64
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys


def pin(path):
    with path.open('rb') as stream:
        return dict(bytes=path.stat().st_size, sha256=hashlib.file_digest(stream, 'sha256').hexdigest())


def b64(raw):
    return base64.b64encode(raw).decode('ascii')


def dataset(header, rows, reader='plain', newline='\n'):
    raw=(newline.join([' '.join(header)]+[' '.join(map(str, row)) for row in rows])+newline).encode('ascii')
    return dict(reader=reader, raw=gzip.compress(raw,mtime=0) if reader=='gz' else raw, rows=len(rows))


def cases(large=True):
    result=[]
    flags=dict(quantitative=True, random_effect=False, input_genomic_control=False,
        output_genomic_control=False, sex_analysis=False, no_alleles=False, indel_alleles=False,
        direction_p_threshold=1, column_aliases={}, filters=[])

    def add(name, groups, **options):
        settings=dict(flags, **options)
        result.append(dict(name=name, datasets=groups, options=settings, marker_map=None))

    h='MARKERNAME EA NEA STRAND EAF N BETA SE IMPUTED INFO'.split()
    groups=[]
    for study in range(3):
        rows=[]
        for i, name in enumerate(['same','swap','complement','complement_swap','negative_strand','duplicate','incompatible','invalid_alleles','invalid_se']):
            ea,nea,strand,beta='A','C','+',(.11+.017*i)*(study+1)
            if study==1:
                if name=='swap':ea,nea,beta='C','A',-beta
                if name=='complement':ea,nea='T','G'
                if name=='complement_swap':ea,nea,beta='G','T',-beta
                if name=='negative_strand':ea,nea,strand='T','G','-'
                if name=='incompatible':ea,nea='A','G'
                if name=='invalid_alleles':ea='Z'
            row=[name,ea,nea,strand,.19+.01*i,100+study*20,format(beta,'.17g'),0 if study==1 and name=='invalid_se' else .12,study%2,.9]
            rows.append(row)
            if name=='duplicate':rows.append(list(row))
        groups.append(dataset(h,rows))
    add('quantitative_orientation_rejections_duplicates',groups)
    add('random_orientation_rejections_duplicates',groups,random_effect=True,direction_p_threshold=.05)
    add('input_gc_direct_imputed_complete_scan',groups,input_genomic_control=True)

    binary=[]
    for s in range(3):
        rows=[[f'b{i}','A','G',format(math.exp((i-2)*.2+s*.09),'.17g'),
               format(math.exp((i-2)*.2+s*.09-1.96*(.1+.02*s)),'.17g'),'IGNORED_UPPER_CI',120+s] for i in range(6)]
        binary.append(dataset('MARKERNAME EA NEA OR OR_95L OR_95U N'.split(),rows))
    add('binary_lower_ci_only',binary,quantitative=False)
    add('binary_random',binary,quantitative=False,random_effect=True)
    add('no_alleles_and_absent_optional_columns',[dataset('MARKERNAME BETA SE'.split(),[[f'n{i}',(i-1)*.1+s*.02,.13] for i in range(5)]) for s in range(3)],no_alleles=True)
    indels=[dataset('MARKERNAME EA NEA STRAND BETA SE DUMMY'.split(),[
        ['insertion','AT','A','+',.2+s*.03,.1,'x'],['deletion','D','I','+',-.2,.1,'x'],
        ['numeric','1','2','+',.05,.2,'x'],['negative_snp','T' if s else 'A','G' if s else 'C','-' if s else '+',.14,.2,'x']]) for s in range(3)]
    add('indel_numeric_and_negative_snp_strand',indels,indel_alleles=True)
    add('gzip_indel_distinct_negative_snp_reader',[dict(entry,reader='gz',raw=gzip.compress(entry['raw'],mtime=0)) for entry in indels],indel_alleles=True)

    filter_specs=[dict(column='F'+str(i),operator=op,value=value) for i,(op,value) in enumerate([('==',1),('!=',0),('>',0),('>=',1),('<',0),('<=',-1)])]
    alias_groups=[]
    for s in range(2):
        rows=[]
        for i in range(8):
            filter_values=[0]*6
            if i<6:filter_values[i]=[1,1,1,1,-1,-1][i]
            rows.append(['UNUSED',f'a{i}','A','G','IGNORED_FIRST_SE',.1+i*.01,.2+s*.02]+filter_values)
        alias_groups.append(dataset('MARKERNAME SNP EA NEA SE SE BETA F0 F1 F2 F3 F4 F5'.split(),rows))
    add('positional_aliases_duplicate_headers_all_filter_operators',alias_groups,column_aliases={'marker':['SNP']},filters=filter_specs)

    for name,reader,newline in [('gzip_lf','gz','\n'),('gzip_crlf','gz','\r\n'),('gz_transparent_plain','plain','\n')]:
        data=[dataset('MARKERNAME EA NEA BETA SE IMPUTED N DUMMY'.split(),[[f'g{i}','A','G',.2+i*.01+s*.01,.1,i%2,100,'x'] for i in range(6)],reader,newline) for s in range(2)]
        if name=='gz_transparent_plain':
            for entry in data:entry['reader']='gz'
        add(name,data,input_genomic_control=True)

    for count in (5,6):
        add('overall_output_gc_'+('odd' if count%2 else 'even'),[dataset('MARKERNAME EA NEA BETA SE N'.split(),[[f'o{i}','A','G',.17*(i+1)+s*.03,.1+s*.02,100] for i in range(count)]) for s in range(3)],output_genomic_control=True)

    for random in (False,True):
        data=[]
        for s in range(4):
            rows=[]
            for i in range(6):
                if not random and ((i==4 and s>=2) or (i==5 and s<2)):continue
                row=[f's{i}','A','G',.13*(i+1)+s*.017,.14+s*.03,.21+s*.01]
                if s!=1:row.append(100+s*10)
                rows.append(row)
            item=dataset('MARKERNAME EA NEA BETA SE EAF'.split()+([] if s==1 else ['N']),rows)
            item['sex']='M' if s<2 else 'F';data.append(item)
        add('sex_random_even_gc' if random else 'sex_fixed_odd_and_even_stratum_gc',data,random_effect=random,sex_analysis=True,output_genomic_control=True)

    add('single_study_underflow_and_zero',[dataset('MARKERNAME EA NEA BETA SE'.split(),[['underflow','A','C',200,1],['zero','A','C',0,.1],['ordinary','A','C',.2,.1]])])
    add('binary_display_overflow',[dataset('MARKERNAME EA NEA OR OR_95L'.split(),[['overflow','A','C','1e307','1e270'],['ordinary','A','C',1.1,.9]])],quantitative=False)
    add('literal_map_first_line_ignored_last_assignment_wins',[dataset('MARKERNAME EA NEA BETA SE'.split(),[[f'm{i}','A','G',.1*i,.15] for i in range(4)])])
    result[-1]['marker_map']=b'9 m0 999\n1 m0 100\n2 m1 0.0 200\n3 unknown 300\n4 m1 250\n5 m2 350\nshort ignored\n'

    metadata=[]
    for s in range(3):
        rows=[]
        for i in range(5):
            eaf,n=.2+s*.1,100+s*25
            if s==1:
                if i==0:eaf,n=0,0
                if i==1:eaf=1
                if i==2:n=-9
                if i==3:eaf=-9
            rows.append([f'meta{i}','A','G',.1+i*.05+s*.02,.1,eaf,n])
        metadata.append(dataset('MARKERNAME EA NEA BETA SE EAF N'.split(),rows))
    add('source_metadata_errors_still_contribute',metadata)
    add('empty_declared_cohort_retained',[dataset('MARKERNAME EA NEA BETA SE'.split(),[]),
        dataset('MARKERNAME EA NEA BETA SE'.split(),[[f'empty{i}','A','G',.1*i,.2] for i in range(3)])])

    if large:
        data=[]
        for s in range(9):
            rows=[]
            for i in range(1025):
                if s and (i+s)%11==0:continue
                row=[f'L{i}','A','G',format(math.sin(i*.013+s*.11)*.22,'.17g'),.08+(s%4)*.017,100+s]
                rows.append(row)
                if i%257==0:rows.append(list(row))
            data.append(dataset('MARKERNAME EA NEA BETA SE N'.split(),rows))
        add('large_complete_1025_marker_9_cohort_random',data,random_effect=True,direction_p_threshold=.05)
    return result


def arguments(case, executable):
    command=[str(executable),'-i','../../inputs/studies.txt','-o','original']
    names=['quantitative','random_effect','input_genomic_control','output_genomic_control','sex_analysis','no_alleles','indel_alleles']
    for key,flag in zip(names,['-qt','-r','-gc','-gco','--sex','--no_alleles','--indel_alleles']):
        if case['options'][key]:command.append(flag)
    command+=['-t',str(case['options']['direction_p_threshold'])]
    for role,aliases in sorted(case['options']['column_aliases'].items()):
        for alias in aliases:command+=['--name_'+role,alias]
    for f in case['options']['filters']:command+=['--filter',f['column'],f['operator'],str(f['value'])]
    if case['marker_map'] is not None:command+=['-m','../../inputs/marker.map']
    return command


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--runtime',type=Path,required=True);parser.add_argument('--build',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True);parser.add_argument('--reference',type=Path,required=True)
    args=parser.parse_args();runtime=args.runtime.resolve(strict=True);build=json.loads(args.build.read_bytes())
    assert pin(runtime)==build['binary']
    assert not args.out.exists() and not args.reference.exists()
    args.out.mkdir();rows=[]
    for case in cases():
        root=args.out/case['name'];inputs=root/'inputs';worker=root/'source/worker';inputs.mkdir(parents=True);worker.mkdir(parents=True)
        listing=[];cohorts=[]
        for i,entry in enumerate(case['datasets']):
            name='cohort-'+str(i)+('.gz' if entry['reader']=='gz' else '.txt');(inputs/name).write_bytes(entry['raw'])
            listing.append('../../inputs/'+name+(' '+entry['sex'] if case['options']['sex_analysis'] else ''))
            cohorts.append(dict(label='cohort-'+str(i),reader=entry['reader'],sex=entry.get('sex'),raw_base64=b64(entry['raw']),complete_rows=entry['rows']))
        (inputs/'studies.txt').write_bytes(('\n'.join(listing)+'\n').encode('ascii'))
        if case['marker_map'] is not None:(inputs/'marker.map').write_bytes(case['marker_map'])
        command=arguments(case,runtime)
        env={k:os.environ[k] for k in ['SystemRoot','WINDIR'] if k in os.environ};env.update(PATH=str(runtime.parent)+os.pathsep+(str(Path(os.environ['SystemRoot'])/'System32') if os.name=='nt' else '/usr/bin'),LANG='C',LC_ALL='C',TZ='UTC')
        run=subprocess.run(command,cwd=worker,env=env,capture_output=True,timeout=120)
        (worker/'stdout.log').write_bytes(run.stdout);(worker/'stderr.log').write_bytes(run.stderr)
        assert run.returncode==0,(case['name'],run.returncode,run.stderr)
        files={name:b64((worker/name).read_bytes()) for name in ['original.out','original.gc.out','original.err.out','original.log.out','stdout.log','stderr.log']}
        assert len((worker/'original.out').read_text().splitlines())>1
        row=dict(name=case['name'],cohorts=cohorts,options=case['options'],marker_map_base64=None if case['marker_map'] is None else b64(case['marker_map']),source_files=files,
            original_command=command,complete_input_rows=sum(x['rows'] for x in case['datasets']))
        rows.append(row);print(json.dumps(dict(case=case['name'],complete_input_rows=row['complete_input_rows'],original_output_bytes=(worker/'original.out').stat().st_size)),flush=True)
    reference=dict(schema_version=1,source_archive=build['source_archive'],runtime_build=build,runtime_binary=pin(runtime),
        system='Windows' if os.name=='nt' else 'Linux',cases=rows,original_source_patched=False,author_recipe_reproduced=False)
    raw=(json.dumps(reference,sort_keys=True,separators=(',',':'))+'\n').encode()
    args.reference.write_bytes(gzip.compress(raw,compresslevel=9,mtime=0))
    summary=dict(cases=len(rows),complete_input_rows=sum(x['complete_input_rows'] for x in rows),reference=pin(args.reference),original_source_patched=False)
    (args.out/'SUMMARY.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf8');print(json.dumps(summary))


if __name__=='__main__':main()
