"""Decode every native BGEN bit depth and compression mode against prespecified diploid probabilities."""
import argparse
import hashlib
import json
import math
import random
import sqlite3
import subprocess
import zlib
from pathlib import Path


def zstd_decode(data):
    try:
        from compression import zstd
        return zstd.decompress(data)
    except ImportError:
        import zstandard
        return zstandard.ZstdDecompressor().decompress(data)


class Cursor:
    def __init__(self, data):
        self.data, self.i = data, 0

    def take(self, n):
        assert self.i+n <= len(self.data)
        start = self.i
        self.i += n
        return self.data[start:self.i]

    def uint(self, n):
        return int.from_bytes(self.take(n), "little")

    def string(self, prefix):
        return self.take(self.uint(prefix)).decode("utf-8")


def check(directory, ids, variants, probabilities, bits, codec):
    c = Cursor((directory/"data.bgen").read_bytes())
    first, header, m, n = [c.uint(4) for _ in range(4)]
    assert c.take(4) == b"bgen" and m == len(variants) and n == len(ids)
    assert c.take(header-20) == b"Public binary layout control"
    compression = ["none","zlib","zstd"].index(codec)
    assert c.uint(4) == (1 << 31) + 8 + compression
    size = c.uint(4)
    assert c.uint(4) == n and [c.string(2) for _ in ids] == ids
    assert first == header+size and c.i == first+4
    records = []
    missing = 0
    for (vid,rs,chrom,pos,a,b), triplets in zip(variants,probabilities):
        start = c.i
        assert [c.string(2) for _ in range(3)] == [vid,rs,chrom]
        assert c.uint(4) == pos and c.uint(2) == 2 and [c.string(4),c.string(4)] == [a,b]
        size = c.uint(4)
        if compression:
            plain = c.uint(4)
            encoded = c.take(size-4)
            data = zlib.decompress(encoded) if compression == 1 else zstd_decode(encoded)
            assert len(data) == plain
        else:
            data = c.take(size)
        g = Cursor(data)
        assert [g.uint(k) for k in (4,2,1,1)] == [n,2,2,2]
        ploidy = g.take(n)
        assert g.uint(1) == 0 and g.uint(1) == bits
        grid = int.from_bytes(g.take((n*2*bits+7)//8), "little")
        assert g.i == len(data)
        scale = (1<<bits)-1
        for i,triple in enumerate(triplets):
            assert ploidy[i] == (130 if triple is None else 2)
            if triple is None:
                rounded = [0,0]
                missing += 1
            else:
                rounded = []
                for value in triple[:2]:
                    scaled = scale*value
                    lo = math.floor(scaled)
                    rounded.append(lo + (scaled-lo >= 0.5))
                assert sum(rounded) <= scale
            for expected in rounded:
                assert grid & scale == expected
                grid >>= bits
        assert grid == 0
        records.append((chrom,pos,rs,2,a,b,start,c.i-start))
    assert c.i == len(c.data)
    with sqlite3.connect(directory/"data.bgen.bgi") as db:
        assert db.execute("SELECT * FROM Variant ORDER BY file_start_position").fetchall() == records
        assert db.execute("PRAGMA integrity_check").fetchone() == ("ok",)
    return missing


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(a):
    a.out.mkdir()
    ids = ["I{:04d}".format(i) for i in range(37)]
    ids[1] = "S_β"
    variants = [("v1","rs7","chr1",1,"A","C"),("v2","rs7","2",999999,"G","T"),
                ("v3","rs3","X",4097000000,"A","ACG"),("v4","rs4","MT",16,"CC","C")]
    rng = random.Random(319417)
    spectra = []
    gp = ["variant_id\tsample_id\tp11\tp12\tp22"]
    for j,v in enumerate(variants):
        triplets = []
        for i,id_ in enumerate(ids):
            if (i+j)%13 == 0:
                t = None
            elif i%5 == 0:
                t = [(1.,0.,0.),(0.,1.,0.),(0.,0.,1.),(.5,0.,.5)][j]
            else:
                x = rng.random()*.62
                y = rng.random()*(.84-x)
                t = (x,y,1-x-y)
            triplets.append(t)
            gp.append("\t".join([v[0],id_]+(["NA"]*3 if t is None else list(map(str,t)))))
        spectra.append(triplets)
    (a.out/"samples.tsv").write_text("sample_id\n"+"\n".join(ids)+"\n",encoding="utf8")
    (a.out/"variants.tsv").write_text("variant_id\trsid\tchromosome\tposition\tallele1\tallele2\n"+
                                     "".join("\t".join(map(str,v))+"\n" for v in variants))
    (a.out/"gp.tsv").write_text("\n".join(gp)+"\n",encoding="utf8")
    cases = []
    for bits in range(1,33):
        for codec in ("none","zlib","zstd"):
            dst = a.out/f"{bits:02d}-{codec}"
            cmd = [a.java,"-jar",str(a.jar),"bgen-writer","write","--samples",str(a.out/"samples.tsv"),
                   "--variants",str(a.out/"variants.tsv"),"--probabilities",str(a.out/"gp.tsv"),
                   "--metadata","Public binary layout control","--bits",str(bits),"--compression",codec,
                   "--out",str(dst)]
            p = subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            if p.returncode:
                raise RuntimeError((bits,codec,p.stdout.decode(errors="replace")))
            missing = check(dst,ids,variants,spectra,bits,codec)
            cases.append({"bits":bits,"compression":codec,"records":len(variants),"samples":len(ids),
                          "missing":missing,"bgen_sha256":digest(dst/"data.bgen")})
    report = {"status":"PASS","jar_sha256":digest(a.jar),"source_driver_sha256_lf":
              hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n",b"\n")).hexdigest(),
              "scope":"Generated unphased biallelic diploid controls; independently checked the packed probabilities, missingness, all IDs, allele order and SQLite record offsets.",
              "input_sha256":{f:digest(a.out/f) for f in ["samples.tsv","variants.tsv","gp.tsv"]},
              "profiles":len(cases),"variant_records":len(cases)*len(variants),
              "sample_genotypes":len(cases)*len(variants)*len(ids),"cases":cases}
    (a.out/"NATIVE-LAYOUT.json").write_text(json.dumps(report,indent=2)+"\n")
    print("Verified",len(cases),"profiles.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--java",default="java")
    main(p.parse_args())
