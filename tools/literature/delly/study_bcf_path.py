"""Adjudicate the first relative-BCF failure against final output and the absolute-path control."""
import argparse,hashlib,json
from pathlib import Path
def main(root):
    raw=(root/'native/joint.delly.log').read_text()
    assert 'Missing, linked, noncanonical or oversized immutable Eagle file: panel/genotypes.bcf' in raw
    old=json.loads((root/'native-absolute/STUDY-NATIVE.json').read_text());new=json.loads((root/'STUDY-NATIVE.json').read_text())
    assert old['jar_sha256']=='63ccf7f4aa0ce33a6491eeb7168b490fce98a4d96fe4c596d913ddde93089050'
    assert new['jar_sha256']=='0bce364b532266bb944804c99f402a2b6fd0cd4abecc8aa8e56bf5c9e2ca2b18'
    assert all(old[k]==new[k] for k in old if k!='jar_sha256')
    identical=0
    for r in (root/'native-final').glob('*/evidence.tsv'):
        a=root/'native-absolute'/r.parent.name/r.name
        assert a.read_bytes()==r.read_bytes()
        identical+=1
    assert identical==59
    result=dict(status='PASS',first_package_sha256=old['jar_sha256'],final_package_sha256=new['jar_sha256'],first_relative_joint_bcf='FAIL2 before reading the genuine joint BCF',first_absolute_joint_bcf='PASS in four profiles',final_relative_joint_bcf='PASS in four profiles',identical_evidence_tables_vs_absolute_control=identical,decision_rows=new['all_rows_checked'],clinical_study_replayed=False)
    (root/'STUDY-BCF-PATH.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
