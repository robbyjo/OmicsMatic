"""Compare the packaged native fit to one immutable direct scikit-learn PCA reference."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


def table(path, first, other):
    with path.open() as f:
        rows=csv.reader(f,delimiter='\t')
        if next(rows)!=[first,*other]:
            raise ValueError('Unexpected column labels in '+path.name)
        data=list(rows)
    return [r[0] for r in data],np.asarray([r[1:] for r in data],dtype=np.float64).reshape(len(data),len(other))


def close(label,actual,expected,rtol=2e-9,atol=2e-10):
    if actual.shape!=expected.shape or not np.array_equal(np.isnan(actual),np.isnan(expected)):
        raise ValueError('Numeric shape or undefined entries disagree for '+label)
    if not np.allclose(actual,expected,atol=atol,rtol=rtol,equal_nan=True):
        raise ValueError('Numerical disagreement for '+label+': '+str(np.nanmax(abs(actual-expected))))
    delta=abs(actual-expected)
    return dict(entries=int(actual.size),matching_nan=int(np.isnan(actual).sum()),
                maximum_absolute_error=float(np.max(delta[np.isfinite(delta)],initial=0.0)))


def compare(reference, native):
    src=json.loads((reference/'source.json').read_bytes())
    with (reference/'source.npz').open('rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()==src['source_array_sha256']
    arr=np.load(reference/'source.npz')
    k=src['selected_components']
    ids=['PC'+str(i+1) for i in range(k)]
    samples,scores=table(native/'scores.tsv','sample',ids)
    features,loadings=table(native/'loadings.tsv','feature',ids)
    pcs,statistics=table(native/'variance.tsv','component',['singular_value','explained_variance','explained_variance_ratio'])
    mean_names,mu=table(native/'means.tsv','feature',['mean'])
    assert samples==arr['sample'].tolist() and features==mean_names==arr['feature'].tolist() and pcs==ids
    singular=arr['singular'];scale=float(np.max(singular,initial=0))
    stats=dict(means=close('means',mu[:,0],arr['means']),
               singular_values=close('singular values',statistics[:,0],singular[:k]),
               explained_variance=close('variance',statistics[:,1],arr['variance'][:k]),
               explained_variance_ratio=close('ratio',statistics[:,2],arr['ratio'][:k]),
               orthonormal_native_loadings=close('loading orthogonality',loadings.T@loadings,np.eye(k)))
    # Equal nonzero singular values identify a subspace, not individual axes.
    # Compare both inclusion and the reconstructed scores on the Java axes.
    # Zero singular values only identify scores of zero and a null-space vector.
    eps=max(np.finfo(float).eps*max(scores.shape[0],loadings.shape[0])*max(scale,1),1e-12*scale)
    tol=1e-10*max(1,scale)
    blocks=[]
    start=0
    while start<k:
        stop=start+1
        while stop<len(singular) and abs(singular[stop]-singular[start])<=tol:
            stop+=1
        selected=min(k,stop)
        ix=slice(start,selected)
        ref_ix=slice(start,stop)
        java_v=loadings[:,ix]
        if singular[start]<=eps:
            positive=arr['vectors'][:,singular>eps]
            orth=positive.T@java_v
            checks={'null_loadings_orthogonal_to_positive_axes':close('null-space orthogonality',orth,np.zeros_like(orth)),
                    'null_scores':close('null scores',scores[:,ix],np.zeros_like(scores[:,ix]))}
            label='zero_singular_value'
        elif stop-start==1:
            original_scores=arr['scores'][:,ix]
            original_v=arr['vectors'][:,ix]
            opposite=float(original_v.T.ravel() @ java_v.ravel())<0
            if opposite:
                # LAPACK and Java can resolve a nearly exact max-absolute tie
                # differently even when the corresponding nonzero axis is unique.
                pivot=original_scores[:,0] if src['version']=='1.3.2' else original_v[:,0]
                scale_pivot=float(abs(pivot).max())
                tie_tol=64*np.finfo(float).eps*max(arr['scores'].shape[0],arr['vectors'].shape[0])*scale_pivot
                possible=pivot[scale_pivot-abs(pivot)<=tie_tol]
                if not ((possible>0).any() and (possible<0).any()):
                    raise ValueError('Unexpected sign discrepancy on identifiable PC'+str(start+1))
                checks={'raw_signed_score_max_difference':float(abs(scores[:,ix]-original_scores).max()),
                        'raw_signed_loading_max_difference':float(abs(java_v-original_v).max()),
                        'maximum_absolute_decision_tie_tolerance':tie_tol,
                        'equivalent_opposite_scores':close('opposite scores at sign tie',scores[:,ix],-original_scores),
                        'equivalent_opposite_loadings':close('opposite loadings at sign tie',java_v,-original_v)}
                label='unique_axis_with_opposite_signed_tied_extrema'
            else:
                checks={'signed_scores':close('signed scores',scores[:,ix],original_scores),
                        'signed_loadings':close('signed loadings',java_v,original_v)}
                label='unique_nonzero_axis'
        else:
            reference_v=arr['vectors'][:,ref_ix]
            rotation=reference_v.T@java_v
            checks={'subspace_inclusion':close('tied loading subspace',reference_v@rotation,java_v),
                    'scores_in_native_orientation':close('scores on tied axes',scores[:,ix],arr['scores'][:,ref_ix]@rotation)}
            label='repeated_nonzero_singular_value'
        blocks.append(dict(first_component=start+1,last_compared=selected,last_source_component=stop,kind=label,checks=checks))
        start=stop
    ties=sum(b['kind']=='unique_axis_with_opposite_signed_tied_extrema' for b in blocks)
    return dict(status='passed_with_orientation_ties' if ties else 'passed',opposite_signed_extremum_ties=ties,reference_version=src['version'],input_sha256=src['input_sha256'],rows=len(samples),features=len(features),
                selected_components=k,solver=src['solver'],default_solver_checked=src['default_solver_checked'],
                source_warnings=src['warnings'],component_ids_verified=True,sample_and_feature_order_verified=True,
                statistics=stats,component_comparisons=blocks)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reference',type=Path,required=True)
    p.add_argument('--native',type=Path,required=True)
    args=p.parse_args()
    print(json.dumps(compare(args.reference,args.native),indent=2))
