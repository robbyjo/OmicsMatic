from pathlib import Path
import argparse,hashlib,json,subprocess,sys,os
parser=argparse.ArgumentParser(description="Replay the activity adapter against output of activity_oracle.py")
for key in ("jar","java","reference","python","other-python","output"):
 parser.add_argument("--"+key,type=Path,required=True)
options=parser.parse_args()
jar=options.jar
with jar.open("rb") as stream: sha=hashlib.file_digest(stream,"sha256").hexdigest()
base=options.reference
out=options.output;out.mkdir();s=out
py=options.python
matrix=base/'matrix.tsv';net=base/'network.tsv.gz'
(s/'duplicate-input.tsv').write_text('id\tA\tA\n1\t1\t2\n')
(s/'singular-network.tsv').write_text('source\tinteraction\tweight\n'+''.join(f'{p}\t{g}\t{v}\n' for p in ['P1','P2'] for g,v in [('A',2),('B',3),('D',1)]))
(s/'constant.tsv').write_text('id\tA\tB\tC\tD\tE\tF\tG\nconstant\t2\t2\t2\t2\t2\t2\t2\n')
def run(tag,op='ulm',extra=None):
 args={'matrix':str(matrix),'network':str(net),'target-col':'interaction','min-n':'3','batch-size':'2','python':str(py)}
 args.update(extra or {})
 cmd=[str(options.java),'-Xmx256m','-jar',str(jar),'decoupler',op]
 for k,v in args.items():cmd+=['--'+k,str(v)]
 dest=out/tag;cmd+=['--out',str(dest)]
 result=subprocess.run(cmd,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',NUMBA_NUM_THREADS='1'),capture_output=True,timeout=140)
 status=json.loads((dest/'analysis-status.json').read_text());assert status['exit_code']==result.returncode
 log=(dest/'WARNINGS.md').read_text() if (dest/'WARNINGS.md').exists() else ''
 return dest,result.returncode,log
(s/'saturated-matrix.tsv').write_text('id\tA\tB\none\t2\t3\ntwo\t5\t2\n')
(s/'saturated-network.tsv').write_text('source\tinteraction\tweight\nP1\tA\t1\nP1\tB\t2\n')
checks={}
for op in ['ulm','mlm']:
 d,code,note=run(op,op)
 assert code==0,(op,code,note)
 for name in ['estimates.tsv','pvalues.tsv']:
  assert (d/name).read_bytes()==(base/(op+'-'+name)).read_bytes(),(op,name)
 rt=json.loads((d/'runtime.json').read_text());assert 'all-zero' in note and rt['output_observations']==3 and rt['output_sources']==2
 checks[op]=dict(status=code,score_and_pvalues_byte_equal=True,observations=3,sources=2,warnings=rt['warnings'])
for tag,op,opts,expect,needle in [
 ('wrong-version','ulm',{'python':options.other_python},3,'1.5.0'),
 ('no-python','mlm',{'python':s/'missing-python'},3,'--python'),
 ('no-features','ulm',{'min-n':999},2,'decoupler'),
 ('duplicate-header','ulm',{'matrix':s/'duplicate-input.tsv'},2,'header'),
 ('singular','mlm',{'network':s/'singular-network.tsv'},2,'Singular matrix'),
 ('saturated','mlm',{'matrix':s/'saturated-matrix.tsv','network':s/'saturated-network.tsv','min-n':1},2,'matrix rank'),
 ('timeout','ulm',{'timeout-seconds':1},2,'timeout-seconds'),
 ('constant','ulm',{'matrix':s/'constant.tsv'},0,'nonfinite')]:
 d,code,note=run(tag,op,opts)
 assert code==expect and needle.lower() in note.lower(),(tag,code,note)
 if tag=='saturated': assert 'multivariate linear model' in note and 'covariates' in note and 'number of sources' in note
 assert (d/'estimates.tsv').exists()==(code==0)
 checks[tag]=dict(exit_code=code,warning_checked=needle,output_tables_committed=(code==0))
report={'jar_sha256':sha,'comparisons':checks,'independent_ols':json.loads((base/'ols-summary.json').read_text())}
(out/'activity-comparison.json').write_text(json.dumps(report,indent=2)+'\n')
print('completed',len(checks),flush=True)
