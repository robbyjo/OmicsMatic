"""Compare every packaged public-API value to unmodified original marker functions."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

ROOT=Path(__file__).resolve().parents[3]
FIELDS=['studies','beta','standardError','lower95Beta','upper95Beta','z','pValue','negativeLog10P',
    'q','qPValue','iSquared','oddsRatio','oddsRatioStandardError','lower95OddsRatio','upper95OddsRatio']


def pin(path):
    with path.open('rb') as f:return dict(bytes=path.stat().st_size,sha256=hashlib.file_digest(f,'sha256').hexdigest())


def main(a):
    out=a.out.resolve();out.mkdir()
    ref=json.loads(gzip.decompress(a.reference.read_bytes()))
    assert ref['status']=='COMPLETE_ORIGINAL_GWAMA222_CLI_AND_UNMODIFIED_MARKER_API_REFERENCES'
    assert ref['source_archive']==dict(bytes=74428,sha256='f0e1f9d4bb739aa344ee7215c76d79ea22302bc18f7f318598ca95486f89ae8a')
    assert not ref['original_source_patched'] and not ref['java_used_to_generate_references'] and len(ref['cases'])==10
    assert len(ref['complete_source_files'])==33
    assert ref['probe_source']==pin(ROOT/'tools/literature/gwama/original_marker_probe.cpp')
    rows=[];text='';seen=set();case_counts=[]
    for c in ref['cases']:
        assert c['case'] not in seen;seen.add(c['case']);assert len(c['variants'])==c['complete_variants']
        n=sum(len(v['inputs']) for v in c['variants']);assert n==c['complete_input_rows']
        for v in c['variants']:
            unique=c['case']+'::'+v['id']
            text+=f"{unique} {int(c['binary'])} {int(c['random_effect'])} {c['explicit_output_lambda']} {len(v['inputs'])}\n"
            text+=''.join(x['first']+' '+x['second']+'\n' for x in v['inputs'])
            rows.append((unique,v['original_marker_values']))
        case_counts.append(dict(case=c['case'],complete_variants=c['complete_variants'],complete_input_rows=n))
    assert len(rows)==2122 and sum(c['complete_input_rows'] for c in ref['cases'])==16028
    jar=a.jar.resolve();driver=ROOT/'tools/literature/gwama/GwamaMathProbe.java'
    result=subprocess.run([str(a.java.resolve()),'-cp',str(jar),str(driver)],input=text.encode(),cwd=out,capture_output=True,timeout=120)
    (out/'packaged.stdout.tsv').write_bytes(result.stdout);(out/'packaged.stderr.log').write_bytes(result.stderr)
    assert result.returncode==0,'Packaged public-API validation consumer failed'
    source=result.stderr.decode().strip();assert source.startswith('GWAMA_CODE_SOURCE=file:')
    uri=urllib.parse.urlparse(source.split('=',1)[1]);loaded=Path(urllib.request.url2pathname(uri.path)).resolve()
    assert loaded==jar,'Consumer did not load the actual supplied packaged JAR'
    actual=[line.split('\t') for line in result.stdout.decode().splitlines()]
    assert len(actual)==len(rows)
    worst={};compared=0;nonfinite=0
    for values,(label,expected) in zip(actual,rows):
        assert len(values)==16 and values[0]==label,'Complete original variant order/population differs'
        for field,value in zip(FIELDS,values[1:]):
            e=float(expected[field]);v=float(value)
            if math.isnan(e):assert math.isnan(v),(label,field,'Missing original NaN');nonfinite+=1
            elif math.isinf(e):assert e==v,(label,field,e,v);nonfinite+=1
            else:
                assert math.isfinite(v),(label,field,e,v)
                tol=(2e-12*abs(e)+16*math.ulp(0.0)) if field=='pValue' else 2e-12*max(1,abs(e))
                if field=='pValue' and e==0:tol=0
                delta=abs(e-v);assert delta<=tol,(label,field,e,v,delta,tol)
                worst[field]=max(worst.get(field,0),delta)
            compared+=1
    tests=ET.parse(a.build_dir/'test-results/test/TEST-org.jlinalg.cli.GwamaMathTest.xml').getroot()
    counts={k:int(tests.attrib[k]) for k in ['tests','failures','errors','skipped']}
    assert counts==dict(tests=12,failures=0,errors=0,skipped=0)
    classes={}
    with zipfile.ZipFile(jar) as z:
        for path in (a.build_dir/'classes/java/main/org/jlinalg/meta').glob('GwamaMath*.class'):
            name='org/jlinalg/meta/'+path.name;raw=path.read_bytes();assert z.read(name)==raw
            classes[name]=pin(path)
    assert len(classes)==3
    record=dict(status='PASS_COMPLETE_PACKAGED_NATIVE_GWAMA_MATH_VS_ORIGINAL_PUBLIC_API',tests=counts,
        cases=case_counts,complete_variants=len(rows),complete_contributing_study_rows=16028,
        complete_numeric_values_compared=compared,complete_nonfinite_classifications_compared=nonfinite,
        maximum_absolute_differences=worst,
        tolerance=dict(association_p='relative2e-12 +16 minimum subnormal units; original zero stays exact',
                       other_finite='absolute2e-12 times max(1,abs(original)); raw original values retained',nonfinite='exact NaN/infinity classification'),
        reference_fixture=pin(a.reference),source_archive=ref['source_archive'],original_binary=ref['original_binary'],
        original_marker_probe_binary=ref['probe_binary'],original_source_patched=False,original_cli_tables_preserved=True,
        cli_file_parser_or_allele_workflow_qualified=False,historical_gwama21_reproduced=False,
        packaged_jar=pin(jar),compiled_native_classes_matched_packaged_jar=classes,
        source_files={n:pin(ROOT/n) for n in ['src/main/java/org/jlinalg/meta/GwamaMath.java','src/test/java/org/jlinalg/cli/GwamaMathTest.java',
            'tools/literature/gwama/original_marker_probe.cpp','tools/literature/gwama/generate_reference.py',
            'tools/literature/gwama/GwamaMathProbe.java','tools/literature/gwama/check_packaged_math.py']},
        whole_gwama_workflow_qualified=False,new_family_credit=0,whole_goal_complete=False)
    (out/'SUMMARY.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf8',newline='\n')
    print(json.dumps(dict(status=record['status'],tests=counts,complete_variants=len(rows),complete_input_rows=16028,
        complete_numeric_values_compared=compared,nonfinite_classifications=nonfinite)))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['java','jar','build-dir','reference','out']:p.add_argument('--'+name,type=Path,required=True)
    main(p.parse_args())
