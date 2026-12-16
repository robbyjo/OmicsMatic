"""Audit the public CODEX crop, stock and packaged masks, and QuPath cell geometry."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage
from scipy.sparse.csgraph import maximum_bipartite_matching
from scipy.spatial import cKDTree

MICRONS_PER_PIXEL = 1 / 2.649006

def measured_table(path):
    sizes,field={},[]
    with path.open(encoding='utf-8-sig',newline='') as stream:
        for row in csv.DictReader(stream):
            name=row['Image']
            sizes[name]=sizes.get(name,0)+1
            if name=='s293_c001_v001_r001_reg006.ome.tiff':
                field.append([float(row[k]) for k in ('Centroid X µm','Centroid Y µm','Nucleus: Area µm^2','Cell: Area µm^2')])
    return sizes,np.array(field)

def crop_filter(xy,margin):
    return np.all((xy>=margin)&(xy<1024-margin),axis=1)

def match_coordinates(author,predicted):
    if len(author)==0 or len(predicted)==0:
        raise ValueError('No observations within physical crop bounds')
    a,b=cKDTree(author*MICRONS_PER_PIXEL),cKDTree(predicted*MICRONS_PER_PIXEL)
    out={}
    for radius in (2,4,8):
        sparse=a.sparse_distance_matrix(b,radius,output_type='coo_matrix').tocsr()
        indices=maximum_bipartite_matching(sparse,perm_type='column')
        out[str(radius)]=int((indices>=0).sum())
    return out

def summaries(table,earlier,has_cells=True):
    output={}
    for margin in (0,64):
        a=earlier[crop_filter(earlier[:,:2],margin)]
        b=table[crop_filter(table[:,4:6],margin)]
        output[str(margin)]=dict(released_centers=len(a),fitted_centers=len(b),
            centers_matched_1_to_1_by_radius_um=match_coordinates(a[:,:2],b[:,4:6]),
            released_median_nuclear_area_um2=float(np.median(a[:,2])),fitted_median_nuclear_area_um2=float(np.median(b[:,2])),
            released_median_cell_area_um2=float(np.median(a[:,3])),
            fitted_median_cell_area_um2=float(np.median(b[:,3])) if has_cells else None)
    return output

def read_objects(path):
    with path.open() as stream:
        return np.array([[float(x) for x in row.values()] for row in csv.DictReader(stream,delimiter='\t')])

def geometry(a,b):
    # Require unique mutually nearest matches under a one-pixel tolerance.
    d,ib = cKDTree(b[:,:2]).query(a[:,:2])
    _,ia = cKDTree(a[:,:2]).query(b[:,:2])
    keep=(d <= 1)&(ia[ib]==np.arange(len(a)))
    assert np.all(keep) and len(a)==len(b)==len(np.unique(ib))
    diffs=b[ib,3]-a[:,3]
    return dict(first=len(a),second=len(b),common_nuclei=len(ib),
                exact_center_and_area=int(np.all(a[:,:3]==b[ib,:3],axis=1).sum()),
                max_center_distance_pixels=float(d.max()),max_nuclear_area_change_um2=float(np.max(abs(a[:,2]-b[ib,2]))),
                changed_cells=int(sum(abs(diffs)>1.e-7)),increased_cells=int(sum(diffs>1.e-7)),
                max_change_um2=float(diffs.max()),median_change_um2=float(np.median(diffs)),sum_change_um2=float(diffs.sum()))

def audit(stage):
    image=json.loads((stage/'image-source.json').read_text())
    copied=json.loads((stage/'range-check/image-source.json').read_text())
    assert image==copied
    assert np.array_equal(tifffile.imread(stage/'region006-DAPI2-center.tif'),tifffile.imread(stage/'range-check/region006-DAPI2-center.tif'))
    sizes,earlier=measured_table(stage/'cells.csv')
    earlier[:,:2]=earlier[:,:2]/MICRONS_PER_PIXEL-image['top_left_xy']
    direct={}
    for d in (17,30):
        raw=tifffile.imread(stage/f'direct-{d}/masks.tif')
        fit=tifffile.imread(stage/f'package-{d}/masks.tif')
        counts=np.bincount(raw.ravel())
        assert np.array_equal(raw,fit)
        ids=np.flatnonzero(counts[1:])+1
        centers=np.array(ndimage.center_of_mass(raw!=0,raw,ids))[:,::-1]+0.5
        points=np.column_stack((centers,counts[ids]*MICRONS_PER_PIXEL**2,counts[ids]*MICRONS_PER_PIXEL**2,centers))
        direct[str(d)]=dict(**json.loads((stage/f'direct-{d}/summary.json').read_text()),pixel_equal=True,
            checked_pixels=int(raw.size),earlier_cell_centers_vs_fitted_nuclear_centers=summaries(points,earlier,False))
    with (stage/'compare-17-30/scores.tsv').open() as stream:sensitivity=list(csv.DictReader(stream,delimiter='\t'))
    objects={n:read_objects(stage/n/'objects.tsv') for n in ('qp17-calibrated','qp30-calibrated','qp17-noexpand-calibrated','qp17-loose-cap')}
    native={}
    for d in (17,30):
        with (stage/f'compare-{d}/scores.tsv').open() as f:native[str(d)]=list(csv.DictReader(f,delimiter='\t'))
    tile_agreement={}
    for name in objects:
        tile=next((stage/name/'tiles').glob('*_cp_masks.tif'))
        raw=tifffile.imread(stage/('direct-30' if '30' in name else 'direct-17')/'masks.tif')
        labels=tifffile.imread(tile)
        assert raw.shape==labels.shape
        tile_agreement[name]=dict(identical_label_pixels=int((labels==raw).sum()),pixels=int(raw.size),
                                  unique_nonzero_labels=int(np.sum(np.unique(labels)!=0)))
    return dict(qupath_vs_stock_nuclear_tiles=tile_agreement,crop=image,checked_reread=True,earlier_release=dict(images=len(sizes),all_detections=sum(sizes.values()),full_region_detections=len(earlier)),
        cellpose=direct,native_direct_mask_matches=native,native_diameter_sensitivity=sensitivity,
        qupath={n:summaries(obj,earlier) for n,obj in objects.items()},
        geometry_change=dict(expansion_0_to_4um=geometry(objects['qp17-noexpand-calibrated'],objects['qp17-calibrated']),
            radius_cap_1_5_to_5=geometry(objects['qp17-calibrated'],objects['qp17-loose-cap'])),
        runtime=json.loads((stage/'package-done.json').read_text()))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path);parser.add_argument('output',type=Path)
    a=parser.parse_args()
    a.output.write_text(json.dumps(audit(a.directory),indent=2,allow_nan=False)+'\n')
