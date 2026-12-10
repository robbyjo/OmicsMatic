"""Compare measured P154-format controls with direct and packaged BGEN output, without releasing individual scores."""
import argparse
import csv
import ctypes
import ctypes.util
import hashlib
import io
import json
import struct
import zlib
from pathlib import Path

from bgen import BgenReader
from importlib.metadata import version
import numpy as np

METADATA = "Pseudovariants containing DeepRVAT gene impairment scores. One pseudovariant per gene."
LEVELS = 65535


def uint(stream, n):
    b = stream.read(n)
    if len(b) != n: raise EOFError("Incomplete BGEN integer")
    return int.from_bytes(b,"little")


def string(stream, n):
    return stream.read(uint(stream,n)).decode()


def sha(b):
    return hashlib.sha256(b).hexdigest()


def decompress(data, flag, size):
    if flag == 1:
        result = zlib.decompress(data)
    elif flag == 2:
        lib = ctypes.CDLL(ctypes.util.find_library("zstd"))
        func = lib.ZSTD_decompress
        func.argtypes = [ctypes.c_void_p,ctypes.c_size_t,ctypes.c_void_p,ctypes.c_size_t]
        func.restype = ctypes.c_size_t
        buffer = ctypes.create_string_buffer(size)
        n = func(buffer,size,data,len(data))
        if n != size: raise ValueError("Invalid Zstandard size")
        result = buffer.raw
    else:
        raise ValueError("Expected compressed BGEN")
    if len(result) != size: raise ValueError("Invalid decompressed size")
    return result


def decode(bgen, genes, ids):
    f=io.BytesIO(bgen)
    offset,hlen,m,n=struct.unpack("<4I",f.read(16))
    assert m==len(genes) and n==len(ids) and f.read(4)==b"bgen"
    assert f.read(hlen-20).decode()==METADATA
    flags=uint(f,4)
    assert flags >> 31 == 1 and (flags >> 2) & 15 == 2
    header_start = f.tell()
    header_len=uint(f,4)
    assert uint(f,4)==n and [string(f,2) for _ in range(n)]==ids
    assert f.tell()==header_start+header_len==4+offset
    payloads=[]
    for name,chrom,pos in genes:
        assert string(f,2)==name and string(f,2)==name and string(f,2)==chrom and uint(f,4)==pos
        assert uint(f,2)==2 and string(f,4)=="A" and string(f,4)=="C"
        blocklen=uint(f,4)
        size=uint(f,4)
        blob=io.BytesIO(decompress(f.read(blocklen-4), flags & 3, size))
        assert uint(blob,4)==n and uint(blob,2)==2 and blob.read(2)==b"\x02\x02"
        assert blob.read(n)==b"\x02"*n and blob.read(2)==b"\x00\x10"
        raw=blob.read()
        values=np.frombuffer(raw,dtype="<u2").reshape(n,2)
        assert np.all(values[:,1]==0) and len(raw)==4*n
        payloads.append(values[:,0])
    assert not f.read()
    return np.stack(payloads,axis=1),flags & 3


def validate(path, source, meta, compare=None):
    with source.open() as f:
        r=csv.reader(f,delimiter="\t")
        header=next(r)
        rows=list(r)
    assert header[0]=="sample_id" and header[1:]==[g["gene_id"] for g in meta]
    s=np.array([r[1:] for r in rows],dtype=np.float64)
    ids=[r[0] for r in rows]
    labels=[("pseudovariant_gene_"+g["ensembl_id"],g["chromosome"],int(g["end"])-int(g["start"])) for g in meta]
    b=path.read_bytes()
    vals,compression=decode(b,labels,ids)
    # Quantization in probability units. Independently retain observed rounding at grid ties.
    q=vals.astype(np.float64) / LEVELS
    ideal=np.rint(s*LEVELS)
    errors=np.abs(q-s)
    if np.max(errors)>1.0/LEVELS+1.e-12:
        raise ValueError("Absolute probability error exceeds one unit on the 16-bit grid")
    per_gene=[]
    for i,g in enumerate(meta):
        per_gene.append({"gene":g["ensembl_id"],"position":labels[i][2],"nonzero_scores":int(np.count_nonzero(s[:,i])),
                         "n_distinct_scores":int(len(np.unique(s[:,i]))),"sum_first_dosage":float((2*q[:,i]).sum()),
                         "max_abs_first_dosage_error":float(2*errors[:,i].max())})
    max_gp=0.
    max_alt=0.
    with BgenReader(str(path),delay_parsing=False) as br:
        assert br.samples==ids
        for i,v in enumerate(br):
            name,chrom,pos=labels[i]
            assert (v.varid,v.rsid,v.chrom,v.pos)==(name,name,chrom,pos) and v.alleles==["A","C"]
            assert np.all(v.ploidy==2) and not v.is_phased
            true=np.column_stack((q[:,i],np.zeros(len(q)),1.-q[:,i]))
            max_gp=max(max_gp,float(np.max(np.abs(v.probabilities-true))))
            max_alt=max(max_alt,float(np.max(np.abs(v.alt_dosage-2*(1-q[:,i])))))
    assert max_gp<1e-7 and max_alt<2e-7
    gold=None if compare is None else decode(compare.read_bytes(),labels,ids)[0]
    same=None if gold is None else bool(np.array_equal(gold,vals))
    result=dict(samples=len(ids),genes=len(meta),genotype_triplets=len(ids)*len(meta),
                bytes=len(b),sha256=sha(b),comparison_sha256=None if compare is None else sha(compare.read_bytes()),
                encoded_integer_matrix_identical=same,compression={1:"zlib",2:"zstd"}[compression],
                identical_ids_alleles_positions_ploidy_order_bit_depth=True,
                sample_ids_sha256=sha(("\n".join(ids)+"\n").encode()),integer_matrix_sha256=sha(vals.astype("<u2").tobytes()),
                n_distinct_input_scores=int(np.unique(s).size),n_distinct_encoded_aa=int(np.unique(vals).size),
                rounding_cells_different_from_numpy_nearest_even=int(np.sum(vals!=ideal)),
                max_abs_grid_error_units=float(errors.max()*LEVELS),max_abs_A_dosage_error=float(2*errors.max()),
                max_abs_C_dosage_error=float(np.max(np.abs(2*(1-q)-2*(1-s)))),
                original_reader_max_abs_gp_delta=max_gp,original_reader_max_abs_C_dosage_delta=max_alt,
                by_gene=per_gene)
    if same is False: raise ValueError("Payload differs from its matching upstream release")
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--cases",type=Path,required=True,help="TSV with case, input score TSV, BGEN, optional comparison BGEN")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--genes",type=Path,required=True)
    a=p.parse_args()
    if version("bgen")!="1.11.0":raise ValueError("Use bgen 1.11.0 for the metadata-aware independent reader")
    with a.genes.open() as f: meta=list(csv.DictReader(f,delimiter="\t"))
    result={}
    with a.cases.open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            key=r["case"]
            if key in result: raise ValueError("Repeated case")
            result[key]=validate(a.root/r["bgen"],a.root/r["scores"],meta,
                                 a.root/r["comparison"] if r["comparison"] else None)
    a.out.write_text(json.dumps({"status":"PASS","independent_reader":"bgen 1.11.0 and direct Layout 2 integer parser",
                                 "cases":result},indent=2)+"\n")


if __name__=="__main__":
    main()
