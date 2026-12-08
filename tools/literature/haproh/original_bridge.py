"""Export actual ordered reference haplotypes and observed alleles from the original dense preprocessing model."""
import argparse
import gzip
import json
import random

import h5py
import numpy as np
from hapsburg.hmm_inference import HMM_Analyze
from original_compare import CASES, ROOT, REF, TARGET, configure


def bridge(name):
    args=configure(name)
    iid,chroms,nref,seed,low=CASES[name]
    assert len(chroms)==1
    ch=chroms[0]
    if seed is not None:
        random.seed(seed)
        np.random.seed(seed)
    dest=ROOT/"bridges"/name
    dest.mkdir(parents=True)
    h=HMM_Analyze(cython=3,p_model="Eigenstrat",e_model="haploid",post_model="Standard",manual_load=True,save=False,save_fp=False,lowmem=low)
    h.load_preprocessing_model(["CEU"])
    h.p_obj.set_params(readcounts=False,random_allele=seed is not None,folder_out=str(dest)+"/",prefix_out_data="",
                       excluded=[],diploid_ref=True,downsample=False,h5_path1000g=args["h5_path1000g"],path_targets=str(TARGET),
                       meta_path_ref=args["meta_path_ref"],n_ref=nref)
    if low: h.p_obj.set_params(ch=ch)
    h.load_data(iid=iid,ch=ch)
    states=np.unpackbits(h.ref_states,axis=1,count=len(h.pos),bitorder="big") if low else h.ref_states
    with h5py.File(REF/f"chr{ch}.hdf5","r") as src:
        ix=np.searchsorted(src["variants/POS"][:],h.pos)
        assert np.array_equal(src["variants/POS"][:][ix],h.pos)
        ref=src["variants/REF"][:][ix]
        alt=src["variants/ALT"][:][ix]
    direct=ROOT/"direct"/name/iid/f"chr{ch}"
    np.testing.assert_allclose(np.loadtxt(direct/"map.csv"),h.r_map,rtol=0,atol=5.1e-9)
    assert np.array_equal(np.loadtxt(direct/"pos.csv").astype(int),h.pos)
    assert np.all((h.ob_stat[0]==0)|(h.ob_stat[0]==1)) and np.all((states==0)|(states==1))
    with gzip.open(dest/"panel.tsv.gz","wt") as out:
        out.write("pos\tmap\tref\talt\ttarget\thaplotypes\n")
        for i,(pos,gm) in enumerate(zip(h.pos,h.r_map)):
            a=np.asarray(alt[i]).ravel()[0].decode()
            bits=(states[:,i].astype(np.uint8)+48).tobytes().decode()
            out.write(f"{pos}\t{float(gm):.17g}\t{ref[i].decode()}\t{a}\t{int(h.ob_stat[0,i])}\t{bits}\n")
    (dest/"parameters.json").write_text(json.dumps(dict(iid=iid,chrom=ch,markers=len(h.pos),haplotypes=states.shape[0],
        seed=seed,roh_in=1,roh_out=20,roh_jump=300,e_rate=0.01,e_rate_ref=0.0,source=str(direct),
        source_posterior=str(direct/"posterior0.csv"),source_blocks=str(direct/"roh.csv")),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("case",choices=["seeded","unseeded","vignette"])
    bridge(p.parse_args().case)
