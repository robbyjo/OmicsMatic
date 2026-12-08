"""Bind the corrected release to the original qualification and independently check real exported rows."""
import argparse
import hashlib
import json
import sys
from pathlib import Path
import subprocess
import zipfile
from original_compare import sha

def members(z):
    stems=['org/jlinalg/cli/'+s for s in ('Vest4Original','Vest4Cli','VariantScoreAnalysis','BayesDelInputs','FollowupSupport')]
    return sorted(n for n in z.namelist() if n=='org/jlinalg/cli/vest4-original.py'
                  or any(n==s+'.class' or n.startswith(s+'$') and n.endswith('.class') for s in stems))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('workspace',type=Path);p.add_argument('runtime',type=Path)
    p.add_argument('first_jar',type=Path);p.add_argument('final_jar',type=Path);p.add_argument('--sha256',required=True)
    a=p.parse_args();root=a.workspace.resolve();first=json.loads((root/'ORIGINAL-COMPARISON.json').read_text())
    out=root/'release-replay'
    assert sha(a.first_jar)==first['jar_sha256'] and sha(a.final_jar)==a.sha256
    with zipfile.ZipFile(a.first_jar) as initial,zipfile.ZipFile(a.final_jar) as final:
        files=members(initial);assert files
        identities={k:hashlib.sha256(initial.read(k)).hexdigest() for k in files}
        updated={k:hashlib.sha256(final.read(k)).hexdigest() for k in members(final)}
        same={k:v for k,v in identities.items() if updated.get(k)==v}
        changed={k:{'earlier':identities.get(k),'release':updated.get(k)} for k in sorted(set(identities)|set(updated)) if identities.get(k)!=updated.get(k)}
    subprocess.run([sys.executable,str(root/'original_compare.py'),str(root),str(a.runtime),str(a.final_jar),
                 '--sha256',a.sha256,'--output-dir',str(out)],check=True)
    result=json.loads((out/'ORIGINAL-COMPARISON.json').read_text())
    assert result['direct_comparisons']==first['direct_comparisons'] and result['controls']==first['controls']
    digests={}
    for case in first['direct_comparisons']:
        for tab in ('annotations.tsv','transcripts.tsv'):
            name='packaged-'+case+'/'+tab
            digests[name]=sha(root/name);assert sha(out/name)==digests[name]
    report=dict(status='PASS',original_run_jar_sha256=first['jar_sha256'],release_jar_sha256=a.sha256,
          identical_original_resources=same,changed_original_resources=changed,replayed_compared_scientific_tables_sha256=digests,
          direct_comparisons=result['direct_comparisons'],controls=result['controls'])
    (root/'ORIGINAL-RELEASE.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':main()
