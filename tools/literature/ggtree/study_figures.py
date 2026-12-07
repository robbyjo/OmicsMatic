"""Read public P235 figure annotations and check the P041 plotting-method source."""
import argparse
import csv
import importlib.util
import json
import re
from collections import Counter
from pathlib import Path

import cv2
import numpy as np
import openpyxl
import pymupdf
from scipy.ndimage import distance_transform_edt


def write(path, rows):
    with path.open("w", newline="") as handle:
        csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(rows)


def strip(page, xs, top, bottom, palettes, samples=206, shift=0):
    # The published colour marks overlap. These are equally spaced image samples,
    # with explicit bounding coordinates in PDF points, not individual genotype calls.
    scale = 8
    clip = pymupdf.Rect(min(xs)-1, top-1, max(xs)+1, bottom+1)
    pix = page.get_pixmap(matrix=pymupdf.Matrix(scale, scale), clip=clip)
    im = np.asarray(pix.pil_image(), dtype=float)
    ys = top + (np.arange(samples) + 0.5 + shift) * (bottom-top) / samples
    calls = []
    for x, colours in zip(xs, palettes, strict=True):
        rgb = im[(scale*ys-pix.y).astype(int), int(scale*x-pix.x), :3]
        calls.append(np.argmin(np.sum((rgb[:, None, :] - np.array(colours))**2, axis=2), axis=1))
    return np.array(calls)


def repeated_tree(document):
    # Register the tree and asterisks independently of both haplogroup and SNP
    # colour strips. Coordinates are PDF points from the upper left of each page.
    boxes=[(5,(99,38.5,198,360)),(12,(342,325,411,551))]
    scale=7
    ims=[]
    for page,box in boxes:
        pix=document[page].get_pixmap(matrix=pymupdf.Matrix(scale,scale),clip=pymupdf.Rect(*box))
        ims.append(cv2.cvtColor(np.asarray(pix.pil_image()),cv2.COLOR_RGB2GRAY))
    cv2.setNumThreads(1)
    cv2.setRNGSeed(614)
    sift=cv2.SIFT_create()
    (ka,da),(kb,db)=[sift.detectAndCompute(im,None) for im in ims]
    matches=[a for a,b in cv2.BFMatcher().knnMatch(da,db,k=2) if a.distance<.68*b.distance]
    a=np.array([ka[v.queryIdx].pt for v in matches])
    b=np.array([kb[v.trainIdx].pt for v in matches])
    # Leave alternating vertical quarters entirely out of the affine fit. Compare
    # all dark tree pixels after registration, independently of the feature matcher.
    train=(a[:,1]//(ims[0].shape[0]/4)).astype(int)%2==0
    affine,keep=cv2.estimateAffine2D(a[train],b[train],method=cv2.RANSAC,ransacReprojThreshold=3,maxIters=5000)
    errors=np.linalg.norm(np.column_stack((a,np.ones(len(a))))@affine.T-b,axis=1)
    projected=cv2.warpAffine(ims[0],affine,(ims[1].shape[1],ims[1].shape[0]),borderValue=255)
    first,second=projected<125,ims[1]<125
    directions=[]
    for x,y in ((first,second),(second,first)):
        dist=distance_transform_edt(~y)[x]/scale
        directions.append({"ink_pixels":int(x.sum()),"median_nearest_ink_points":float(np.median(dist)),
                           "p95_nearest_ink_points":float(np.quantile(dist,.95)),
                           "fraction_within_one_PDF_point":float(np.mean(dist<=1))})
    assert sum((~train)&(errors<3))>30 and min(d["fraction_within_one_PDF_point"] for d in directions)>.98
    return {"panels":["Figure 1A","Figure 5D"],"PDF_points_boxes":[list(b) for _,b in boxes],"pixels_per_PDF_point":scale,
            "fitted_feature_pairs":int(train.sum()),"fitted_inliers":int(keep.sum()),
            "held_out_feature_pairs":int((~train).sum()),"held_out_pairs_within_three_pixels":int(((~train)&(errors<3)).sum()),
            "affine_in_crop_pixels":affine.tolist(),"ink_intersection_over_union":float((first&second).sum()/(first|second).sum()),
            "Fig1A_to_Fig5D":directions[0],"Fig5D_to_Fig1A":directions[1],
            "scope":"Dark branch, tip and asterisk pixels inside the printed tree, excluding the two coloured annotation tracks."}


def public_panels(refs, work):
    panels = work / "figure5d"
    panels.mkdir(parents=True, exist_ok=True)
    d = pymupdf.open(refs/"P235-paper.pdf")
    w = openpyxl.load_workbook(refs/"P235-supplement.xlsx", read_only=True, data_only=True)
    # Extract only finished group-level summary labels from the original PDF text layer.
    words = d[12].get_text("words")
    snps = sorted((a[0],a[4]) for a in words if a[1]>549 and re.fullmatch(r"rs\d+",a[4]))
    snps = [s for _,s in snps]
    expected = ["rs35225972","rs11245962","rs28415845","rs11245979","rs28737416","rs28729516"]
    assert snps == expected, snps
    group_values = []
    for y in (563,571,578):
        row = sorted((a[0],float(a[4])) for a in words if a[0]>425 and abs(a[1]-y)<1 and re.fullmatch(r"0\.\d\d",a[4]))
        assert len(row)==len(snps)
        group_values.append([v for _,v in row])
    matched = {}
    for row in w["S4"].values:
        if row[0] in snps:
            i=snps.index(row[0])
            assert all(round(float(row[3+j]),2)==group_values[j][i] for j in range(3))
            matched[row[0]]=list(row[3:6])
    assert set(matched)=={"rs28729516"}
    groups = ["H1","H2","H3"]
    # The group-level display has an unresolved root and unit edges. The original
    # 206-tip topology and historical branch lengths cannot be inferred from 18 cells.
    (panels/"tree.nwk").write_text("(H1:1,H2:1,H3:1);\n")
    write(panels/"metadata.tsv", [["label","display","group"]]+[[g,g,g] for g in groups])
    write(panels/"heatmap.tsv", [["label",*snps]]+[[g,*v] for g,v in zip(groups,group_values,strict=True)])
    mc = [[49,174,230],[115,183,38],[148,77,153]]
    mb = [[236,117,159],[82,102,175]]
    rc = [[42,173,221],[114,182,52],[148,77,150]]
    alleles = [[158,184,210],[192,207,225]]
    grids = [strip(d[12],[419,431,453,472,492,511,533],323.17,551.78,[rc]+[alleles]*6,shift=s) for s in (0,-.25,.25)]
    h,r = grids[0][0],grids[0][1:]
    r2 = np.array([[np.corrcoef(h==j, col)[0,1]**2 for col in r] for j in range(3)])
    h1 = strip(d[5],[204],38.83,360.17,[mc])[0]
    h2 = strip(d[7],[187.4],44,330.83,[mb])[0]
    write(work/"figure5d-image-grid.tsv",[["ordinal","haplogroup",*snps]]+
          [[i+1,groups[h[i]],*[("protective","risk")[a[i]] for a in r]] for i in range(len(h))])
    categorical=work/"figure5d-colours"
    categorical.mkdir(exist_ok=True)
    row_ids=[f"row_{i+1:03d}" for i in range(len(h))]
    # Raster rows have ordinal labels only. Preserve bottom-to-top order in the
    # plotting input and collapse all relationships within each visible colour band.
    bands=["("+",".join(row_ids[i]+":1" for i in reversed(range(len(h))) if h[i]==j)+"):1" for j in (2,1,0)]
    (categorical/"tree.nwk").write_text("("+",".join(bands)+");\n")
    write(categorical/"metadata.tsv",[["label","display","group"]]+[[n,n,groups[h[i]]] for i,n in enumerate(row_ids)])
    write(categorical/"heatmap.tsv",[["label",*snps]]+[[n,*[("protective","risk")[a[i]] for a in r]] for i,n in enumerate(row_ids)])
    sheets = list(w.sheetnames)
    return {"article_doi":"10.1016/j.ajhg.2024.06.007","source_ggtree_version":"3.2.1",
            "author_r_version_as_printed":"1.4.2","inspected_original_worksheets":sheets,
            "historical_newick_released_in_supplements":False,
            "independent_registration_of_repeated_tree":repeated_tree(d),
            "figure5d":{"ordered_snps":snps,"ordered_groups":groups,"printed_r_squared":group_values,
                        "printed_r_squared_values":18,"independent_table_S4_exact_values":matched,
                        "table_S4_matching_after_original_precision":3,"source_diploid_analysis":"PLINK v1.9",
                        "native_input_scope":"Three group summaries with unit edges and an unresolved root. The heatmap contains the figure's printed r-squared values."},
            "visual_grid_sensitivity":{"nominal_samples":206,"allele_colour_samples":int(r.size),
                  "Fig1A_nominal_H1_H2_H3":[int(np.sum(h1==i)) for i in range(3)],
                  "Fig5D_nominal_H1_H2_H3":[int(np.sum(h==i)) for i in range(3)],
                  "Fig1A_Fig5D_haplogroup_samples_identical":int(np.sum(h1==h)),
                  "Fig2A_nominal_H1_H2":[int(np.sum(h2==i)) for i in range(2)],
                  "author_MUC5AC_counts":[103,78,25],"author_MUC5B_counts":[37,169],
                  "allele_colour_samples_changed_at_minus_plus_quarter_row":[int(np.sum(g[1:]!=r)) for g in grids[1:]],
                  "image_allele_by_group_squared_correlations":r2.tolist(),
                  "matching_printed_r_squared_after_rounding":int(np.sum(np.round(r2,2)==np.asarray(group_values))),
                  "scope":"Nominal equal-height raster samples, with no accession labels or diploid pairing. Overplotted colour marks and the image grid differ from the source genotypes."}}


def p041(refs, public_reader):
    spec=importlib.util.spec_from_file_location("treeannotator_figure",public_reader)
    helper=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    result=helper.compare(refs)
    with pymupdf.open(refs/"P041-supp.pdf") as doc:
        text=" ".join(doc[24].get_text().split())
    assert re.search(r"Tree visualisation was carried out using ggtree\s*53",text)
    return {"article_doi":"10.1038/s41586-023-06831-w","source":"Supplementary Note 7, physical page 25 / printed page 24",
            "ggtree_version_in_note":None,"public_figure":"Extended Data Figure 10",
            "independently_digitized_versions":2,"axis_ticks":len(result["pdf_figure"]["tick_labels_years"]),
            "published_clade_markers":[{k:v[k] for k in ("lineage","marker","year_estimate","digitization_half_width_years")} for v in result["pdf_figure"]["colored_markers"]],
            "max_difference_between_printed_renditions_years":result["max_absolute_difference_between_image_estimates_years"],
            "historical_tree_replay":"SKIP","subject_level_data_accessed":False}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("refs","work","p041-reader","out"):
        parser.add_argument("--"+arg,type=Path,required=True)
    args=parser.parse_args()
    record={"P235":public_panels(args.refs,args.work),"P041":p041(args.refs,args.p041_reader),
            "P037":{"article_doi":"10.1038/s41586-023-06838-3","source_body_paragraph_zero_based":68,
                    "reported_ggtree_version":"3.2.1","scope":"Published method attribution only","study_tree_analyzed":False}}
    args.out.write_text(json.dumps(record,indent=2)+"\n")
