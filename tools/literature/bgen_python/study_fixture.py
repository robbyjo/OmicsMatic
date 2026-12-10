"""Audit deposited DeepRVAT output availability and round-trip the later numeric chunk test without inferring gene or participant identities."""
import argparse
import ast
import csv
import hashlib
import io
import json
import re
import zipfile
from pathlib import Path

import numpy as np
import zarr
from bgen import BgenWriter
from importlib.metadata import version

from study_validate import decode, METADATA, LEVELS


def sha(b):
    return hashlib.sha256(b).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["deposit","fixture","chunks","test","out"]:
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    a.out.mkdir(exist_ok=False,parents=True)
    paper_sha=sha(a.deposit.read_bytes())
    assert paper_sha=="00727de93729bc4b1caf03552a74b38d38d05d20120f557b642c81f99de4a18b"
    with zipfile.ZipFile(a.deposit) as paper:
        names=paper.namelist()
        paired=[p for p in names if "/burdens.zarr/" in "/"+p or p.endswith(("/burdens.npy","/mean-burden.npy"))]
        assert not paired
        source=paper.read("deeprvat/deeprvat/associate.py")
        snake=paper.read("pipelines/association_testing/regress_eval_regenie.snakefile")
        options=paper.read("deeprvat_env.yaml")
        assert b'bgen==1.6.3' in options and b'--average-repeats' in snake and b'--ref-first' in snake
        assert any(x=="example/genotypes.h5" for x in names)
    # The unit test checks joining chunked data against a reference array, and does not establish how scores were learned.
    test=a.test.read_text()
    assert "combine_burden_chunks_(" in test and "np.array_equal(expected_data_arr, written_data_arr" in test
    with zipfile.ZipFile(a.fixture) as fixture:
        arrays=[s for s in fixture.namelist() if s.endswith(".zarray")]
        assert set(arrays)=={"burdens.zarr/.zarray","sample_ids.zarr/.zarray"}
        assert not any(x.endswith((".npy",".pt",".ckpt",".parquet",".tsv",".yaml")) for x in fixture.namelist())
    with zarr.ZipStore(str(a.fixture),mode="r") as store:
        cube=zarr.open(store=store,path="burdens.zarr",mode="r")[:]
        ids=list(zarr.open(store=store,path="sample_ids.zarr",mode="r")[:].astype(str))
    with zipfile.ZipFile(a.chunks) as chunks:
        chunk_names=chunks.namelist()
        assert not any(x.endswith((".npy",".pt",".ckpt",".parquet",".tsv",".yaml")) for x in chunk_names)
    with zarr.ZipStore(str(a.chunks),mode="r") as store:
        for name,expected in [("burdens.zarr",cube),("sample_ids.zarr",ids)]:
            parts=[zarr.open(store=store,path=f"chunk_{i}/{name}",mode="r")[:] for i in [0,1]]
            assert parts[0].shape[0]==parts[1].shape[0]==500
            assert np.array_equal(np.concatenate(parts),expected)
    assert cube.shape==(1000,269,6) and len(set(ids))==1000
    assert np.isfinite(cube).all() and cube.min()>=0 and cube.max()<=1
    gen=[(f"pseudovariant_gene_fixture_column_{j:03d}","1",j+1) for j in range(cube.shape[1])]
    scores={}
    for r in ["mean",*(str(i) for i in range(cube.shape[2]))]:
        matrix=cube.mean(axis=2,dtype=np.float64) if r=="mean" else cube[:,:,int(r)]
        b=a.out/(r+".bgen")
        with BgenWriter(str(b),len(ids),samples=ids,metadata=METADATA) as writer:
            for j,(k,c,pos) in enumerate(gen):
                s=matrix[:,j]
                writer.add_variant(varid=k,rsid=k,chrom=c,pos=pos,alleles=["A","C"],ploidy=2,bit_depth=16,
                                   genotypes=np.stack((s,np.zeros(s.shape),1-s),axis=1))
        encoded,_=decode(b.read_bytes(),gen,ids)
        err=abs(encoded.astype(float)/LEVELS-matrix)
        assert err.max()<1./LEVELS
        scores[r]={"source_cells":int(matrix.size),"different_source_values":int(len(np.unique(matrix))),
                   "different_16bit_values":int(len(np.unique(encoded))),"max_abs_A_dosage_error":float(2*err.max()),
                   "nonzero_source_values_encoded_as_zero":int(np.sum((matrix>0)&(encoded==0))),
                   "subunit_source_values_encoded_as_one":int(np.sum((matrix<1)&(encoded==LEVELS))),
                   "integer_matrix_sha256":sha(encoded.astype("<u2").tobytes()),"bgen_sha256":sha(b.read_bytes())}
    report={"status":"PASS","source_software":"https://doi.org/10.5281/zenodo.12742874","paper_archive_sha256":paper_sha,
      "paper_archive_members":len(names),"burden_zarr_or_npy_arrays_in_paper_archive":paired,"source_writer_sha256":sha(source),
      "regenie_workflow_sha256":sha(snake),"regenie_step2_ref_first":True,"workflow_average_repeats":True,"bgen_environment_pin":"1.6.3",
      "study_reported_bgen":"1.6.1","later_fixture_commit":"f0a2e2535e32128b67c97b48b48082e6f344a173",
      "later_fixture_file":"tests/deeprvat/test_data/associate/combine_burden_chunks/expected/burdens_2.zip",
      "later_fixture_sha256":sha(a.fixture.read_bytes()),
      "input_chunks_sha256":sha(a.chunks.read_bytes()),"input_chunks_rows":[500,500],
      "all_expected_scores_and_ids_match_concatenated_inputs":True,"test_associate_py_sha256":sha(a.test.read_bytes()),
      "fixture_shape":list(cube.shape),"source_dtype":str(cube.dtype),"source_min":float(cube.min()),"source_max":float(cube.max()),
      "sample_order_sha256":sha(("\n".join(ids)+"\n").encode()),"writer":version("bgen"),"rectangular_outputs":scores,
      "limits":"This later author unit-test oracle covers chunk combination. Its ZIP contains two arrays and no gene IDs, genetic coordinates, provenance for inference or model weights. Column indices and positions used in the round trip are engineering placeholders. The official training example uses randomly generated data. No link to actual UK Biobank individuals was established."}
    (a.out/"audit.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
