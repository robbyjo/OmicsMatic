# SPDX-License-Identifier: GPL-3.0-or-later
"""Call an independently installed Drug2Cell release on supplied expression and gene sets."""
import argparse
import csv
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import platform
import sys
import warnings
from importlib import metadata

PAYLOAD = {"0.1.0":"162f2fe00886311788fd703630ea54118d0b13317ce6103d9167d5c426f7f0e2",
           "0.1.1":"378945f76678db869484cde16fcb4f69ab841e097fbbfe4835cbc1d96ab2e44a",
           "0.1.2":"408bfe7335f98ebd81493c4fd3f11c91f726a35995752011aca467363b91d4b7"}
FILES = ("__init__.py","chembl.py","cpdb_dict.pkl","data.py","drug-target_dicts.pkl","util.py")


class Unavailable(Exception):
    pass


def verify_release(edition):
    """Check the four source and two serialized data files before importing the package."""
    problem = "Provide a licensed installation of the unmodified drug2cell==%s release using --python" % edition
    spec = importlib.util.find_spec("drug2cell")
    if spec is None or spec.origin is None:
        raise Unavailable(problem)
    installed = metadata.version("drug2cell")
    if installed != edition:
        raise Unavailable(problem + "; found " + installed)
    root = Path(spec.origin).parent
    sha = hashlib.sha256()
    for name in FILES:
        path = root / name
        if not path.is_file():
            raise Unavailable(problem + "; missing " + name)
        body = path.read_bytes()
        if name.endswith(".py"):
            body = body.replace(b"\r\n", b"\n")
        blob = hashlib.sha1(b"blob " + str(len(body)).encode() + b"\0" + body).hexdigest()
        sha.update((name + "\0" + blob + "\n").encode())
    digest = sha.hexdigest()
    if digest != PAYLOAD[edition]:
        raise Unavailable(problem + "; original source or data digest differs: " + digest)
    return digest


def text_rows(file):
    opener = gzip.open if str(file).lower().endswith(".gz") else open
    return opener(file,"rt",encoding="utf-8-sig",newline="")


def gene_sets(file):
    if file is None:
        return None, True
    result = {}
    with text_rows(file) as stream:
        reader = csv.DictReader(stream,delimiter="\t")
        fields = reader.fieldnames or []
        if len(fields)!=len(set(fields)) or set(fields) not in ({"set","gene"},{"category","set","gene"}):
            raise ValueError("Provide set,gene columns and optionally a category column in the gene-set TSV")
        nested = "category" in fields
        for i,row in enumerate(reader,2):
            if None in row or any(row.get(k) in (None,"") for k in fields):
                raise ValueError("Incomplete gene-set definition on TSV line %d" % i)
            group = result.setdefault(row["category"],{}) if nested else result
            group.setdefault(row["set"],[]).append(row["gene"])
    if not result:
        raise ValueError("Supply at least one named gene set")
    return result,nested


def axis_names(group):
    from anndata._io.specs import read_elem
    if "_index" in group.attrs and group.attrs["_index"] in group:
        return read_elem(group[group.attrs["_index"]])
    return read_elem(group).index


def load_matrix(args,notes):
    import anndata as ad
    import numpy as np
    import pandas as pd
    if args.expression:
        with text_rows(args.expression) as stream:
            cols=next(csv.reader(stream,delimiter="\t"),[])
        if len(cols)<2 or any(not k for k in cols) or len(set(cols))!=len(cols):
            raise ValueError("Supply one cell ID column followed by distinct nonempty gene columns")
        table=pd.read_csv(args.expression,sep="\t",dtype={cols[0]:str},keep_default_na=False,float_precision="round_trip")
        cells=pd.Index(table.pop(cols[0]),name="cell")
        genes=pd.Index(cols[1:])
        x=np.ascontiguousarray(table.to_numpy(dtype=np.float64))
        material="TSV"
    else:
        import h5py
        from anndata._io.specs import read_elem
        with h5py.File(args.h5ad,"r") as h:
            if "obs" not in h or "var" not in h:
                raise ValueError("Restore the H5AD observation and variable axes")
            cells=pd.Index(axis_names(h["obs"]),name="cell")
            var=h["var"]
            if args.layer:
                material="layers/"+args.layer
            elif args.use_raw and "raw/X" in h:
                material="raw/X"
                var=h["raw/var"]
            else:
                material="X"
                if args.use_raw:
                    notes.append("No raw matrix is present. Drug2Cell uses the active X matrix in this case.")
            if material not in h:
                raise ValueError("Restore the selected H5AD matrix "+material)
            x=read_elem(h[material])
            genes=pd.Index(axis_names(var))
    if not len(cells) or not len(genes) or x.shape!=(len(cells),len(genes)):
        raise ValueError("Supply matching, nonempty cell and gene axes")
    if cells.hasnans or not cells.is_unique or any(not str(k) for k in cells):
        raise ValueError("Provide distinct nonempty cell identifiers")
    if genes.hasnans or any(not isinstance(k,str) or not k for k in genes):
        raise ValueError("Provide nonempty gene-name strings")
    if not genes.is_unique:
        notes.append("Repeated gene names contribute separate matrix columns, as in the selected release.")
    if not hasattr(x,"dtype") or x.dtype.kind not in "fiu":
        raise ValueError("Supply a numeric expression matrix")
    obs=pd.DataFrame(index=cells)
    var=pd.DataFrame(index=genes)
    if material.startswith("layers/"):
        data=ad.AnnData(shape=x.shape,obs=obs,var=var)
        data.layers[args.layer]=x
    elif material=="raw/X":
        data=ad.AnnData(shape=(len(cells),0),obs=obs)
        data.raw=ad.AnnData(X=x,obs=obs,var=var,dtype=x.dtype)
    else:
        data=ad.AnnData(X=x,obs=obs,var=var,dtype=x.dtype)
    return data,genes,material,str(x.dtype)


def selected_groups(definitions, nested, categories):
    from collections import ChainMap
    if categories is None:
        selected = definitions
    else:
        absent = [name for name in categories if name not in definitions]
        if absent:
            raise ValueError("Unknown categories or flat set names: " + ", ".join(absent))
        selected = {name:definitions[name] for name in categories}
    effective = dict(ChainMap(*selected.values())) if nested else selected
    return selected, effective


def export_library(selected, nested):
    with open("target-library.tsv","w",encoding="utf-8",newline="") as stream:
        writer = csv.writer(stream, delimiter="\t",lineterminator="\n")
        writer.writerow(["category","set","gene"] if nested else ["set","gene"])
        categories = selected.items() if nested else [(None,selected)]
        for category, group in categories:
            for name, genes in group.items():
                prefix = [category,name] if nested else [name]
                for gene in genes:
                    writer.writerow(prefix + [gene])


def run(args):
    digest = verify_release(args.edition)
    import copy
    import drug2cell as d2c
    import numpy as np
    import pandas as pd
    from scipy.sparse import issparse

    notes = []
    data, genes, material, dtype = load_matrix(args,notes)
    supplied, nested = gene_sets(args.sets)
    definitions = d2c.data.chembl() if supplied is None else supplied
    categories = args.categories.split(",") if args.categories else None
    selected, effective = selected_groups(definitions,nested,categories)
    sep = "\x1f"
    if any(sep in gene for gene in genes) or any(sep in gene for group in effective.values() for gene in group):
        raise ValueError("Remove unit separator U+001F from gene identifiers")
    if args.seed is not None:
        np.random.seed(args.seed)
    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("default")
        d2c.score(data, targets=copy.deepcopy(supplied), nested=nested, categories=categories,
                  method=args.method, layer=args.layer, use_raw=args.use_raw,
                  n_bins=args.n_bins, ctrl_size=args.ctrl_size, sep=sep)
    notes.extend(dict.fromkeys(str(w.message) for w in captured
                               if issubclass(w.category,(RuntimeWarning,UserWarning))))
    result = data.uns["drug2cell"]
    if not result.obs_names.equals(data.obs_names):
        raise ValueError("Original score matrix returned an unexpected observation order")
    scores = result.X.toarray() if issparse(result.X) else np.asarray(result.X)
    if not np.isfinite(scores).all():
        notes.append("Undefined or infinite original scores were retained. Inspect controls and the selected expression values.")
    retained = list(result.var_names)
    if len(effective) != len(retained):
        notes.append("%d of %d selected sets had no matching expression column and were omitted by Drug2Cell." %
                     (len(effective)-len(retained),len(effective)))
    frame = pd.DataFrame(scores,index=data.obs_names,columns=result.var_names)
    frame.to_csv("scores.tsv",sep="\t",index_label="cell",float_format="%.17g",na_rep="NA")
    with open("targets.tsv","w",encoding="utf-8",newline="") as stream:
        writer = csv.writer(stream,delimiter="\t",lineterminator="\n")
        writer.writerow(["set","gene"])
        for name, group in result.var["genes"].items() if retained else ():
            for gene in group.split(sep) if group else ():
                writer.writerow([name,gene])
    if args.export_sets:
        export_library(selected,nested)
    info = dict(edition=args.edition,python=platform.python_version(),payload_sha256=digest,
                matrix=material,dtype=dtype,cells=data.n_obs,genes=len(genes),
                selected_sets=len(effective),scored_sets=len(retained),method=args.method,
                n_bins=args.n_bins,ctrl_size=args.ctrl_size,seed=args.seed,
                use_raw=args.use_raw,layer=args.layer,categories=categories,
                warnings=notes,dependencies={k:metadata.version(k) for k in ["numpy","pandas","scipy","anndata","h5py"]})
    Path("runtime.json").write_text(json.dumps(info,indent=2)+"\n",encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    files = parser.add_mutually_exclusive_group(required=True)
    files.add_argument("--h5ad")
    files.add_argument("--expression")
    parser.add_argument("--edition",choices=PAYLOAD,required=True)
    parser.add_argument("--sets")
    parser.add_argument("--categories")
    parser.add_argument("--method",choices=["mean","seurat"],default="mean")
    parser.add_argument("--n-bins",type=int,default=25)
    parser.add_argument("--ctrl-size",type=int,default=50)
    parser.add_argument("--seed",type=int)
    parser.add_argument("--layer")
    parser.add_argument("--use-raw",action="store_true")
    parser.add_argument("--export-sets",action="store_true")
    try:
        run(parser.parse_args())
    except (Unavailable, ImportError, metadata.PackageNotFoundError) as exc:
        print("SKIP3: Original Drug2Cell scoring unavailable. Check --python and the selected edition's dependencies. "
              +str(exc),file=sys.stderr)
        return 3
    except Exception as exc:
        print("FAIL2: Original Drug2Cell scoring failed. Check matrix axes, target definitions and selected settings. "
              +type(exc).__name__+": "+str(exc),file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
