"""Attach the completed P232 follow-up to the published ColabFold scope without replacing the effective registry."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

ROOT=Path(__file__).resolve().parents[3]
BASE='1886959fc81fda56738d78cfeaf8382ebce59e4a'
DIR='docs/literature/colabfold/'
SCOPE=DIR+'CATALOG-SCOPE.json'
HANDOVER='docs/literature/HANDOVER_CURRENT.md'
README=DIR+'README.md'


def previous(path):
    return subprocess.check_output(['git','show',BASE+':'+path],cwd=ROOT)


def make():
    scope=json.loads(previous(SCOPE))
    files=['STUDY-P232-PREDICTION.json','NATIVE-SCORES-P232.json']
    inputs=[(ROOT/DIR/f).read_bytes() for f in files]
    study,score=map(json.loads,inputs)
    assert study['status']==score['status']=='PASS'
    assert score['prediction_jar_sha256']==study['prediction_jar_sha256']==scope['study_coordinate_jar']
    assert study['coordinate_jar_sha256']==scope['study_coordinate_jar']
    assert score['jar_sha256']==scope['jar_sha256']
    assert study['predicted_pdb_sha256']==score['unrelaxed_pdb_sha256']
    assert study['model_scores_sha256']==score['original_score_sha256']
    assert study['input_a3m_sha256']==score['submitted_a3m_sha256']
    assert score['exported_a3m_sha256']=='17e1adccad654c23c2cc85125241a1017502c97b750b76092563134c4cf20a29'
    case=score['cases']['pack02-large']
    assert case['rows']==dict(plddt_residues=496,pae_values=246016,directed_chain_blocks=4,ranked_logs_matched=1,separate_rank1_pae_values=246016)
    assert case['rank_outcomes']=={'agrees':1} and score['zip_entrypoint']['all_three_tables_byte_equal']
    assert case['max_absolute_difference']['directed_block_mean_pae']<3e-13
    assert [x['observed_pairs'] for x in study['dimensions']]==[301,191]
    assert study['fresh_confidence']['PAE_dimensions']==[496,496] and study['fresh_confidence']['ptm']==.2 and study['fresh_confidence']['iptm']==.15
    held,=[x for x in study['comparisons'] if x['case']=='ligand_fit_receptor_held_out']
    assert 45.27<held['held_out_rmsd_angstrom']<45.29
    assert all(c['native_vs_numpy_max_error_angstrom']<2e-5 for c in study['comparisons'])
    scope.update(human_prediction_followup='validated', human_prediction_jar=study['prediction_jar_sha256'],
                 human_homolog_comparison_jar=study['coordinate_jar_sha256'],human_followup_native_score_jar=score['jar_sha256'])
    scope['evidence_sha256'].update({f:hashlib.sha256(raw).hexdigest() for f,raw in zip(files,inputs)})
    def replace(path,old,new):
        raw=previous(path)
        assert raw.count(old.encode())==1,path
        return raw.replace(old.encode(),new.encode())
    handover=replace(HANDOVER,'Four papers used ColabFold, which remains pending runtime validation.',
                     'Four papers used ColabFold. The independent 496-residue P232 run gave pTM 0.20 and ipTM 0.15. '
                     'The receptor RMSD after fitting the ligand to the rat homolog was 45.28 Å. '
                     '[Fresh model and controls](colabfold/STUDY-P232-PREDICTION.json)')
    readme=replace(README,'## Warnings and recovery',
                   'The independent 496-residue JAG1–NOTCH2 run gave mean pLDDT 21.01, pTM 0.20 and ipTM 0.15. '
                   'The paper reported pTM 0.777 and ipTM 0.795 for its historical complex. '
                   'All 246,016 aligned-error values were checked, and fitting the ligand to the rat experimental homolog left a receptor RMSD of 45.28 Å. '
                   '[Confidence comparison](NATIVE-SCORES-P232.json) · [Coordinate comparison](STUDY-P232-PREDICTION.json)\n\n## Warnings and recovery')
    # This historical follow-up changes only these three files. Never write the active registry or its generated views.
    return {SCOPE:(json.dumps(scope,indent=2,ensure_ascii=False)+'\n').encode(),README:readme,HANDOVER:handover}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--apply',action='store_true')
    args=parser.parse_args()
    outputs=make()
    for path,data in outputs.items():
        current=(ROOT/path).read_bytes()
        if args.apply and data!=current:
            assert current==previous(path),'Concurrent or later catalog edit: '+path
            (ROOT/path).write_bytes(data)
        assert (ROOT/path).read_bytes()==data,path
    print('Verified the two completing scientific receipts and the historical scope update.')
