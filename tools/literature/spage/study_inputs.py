"""Read original HDF5 categories and serialize the selected observed mouse rows."""
import h5py
import numpy as np


def column(obs,name):
    x=obs[name]
    def text(arr):return np.array([v.decode() if isinstance(v,bytes) else str(v) for v in arr],dtype=object)
    if isinstance(x,h5py.Group):
        categories=text(x["categories"][:]);codes=x["codes"][:];assert np.all(codes>=0);return categories[codes]
    if x.dtype.kind in "OUS":return text(x[:])
    return x[:]


def texts(out,name,values):
    arr=np.asarray(values)
    if arr.dtype.kind in "USO":
        arr=np.array([v.decode() if isinstance(v,bytes) else str(v) for v in arr],dtype=h5py.string_dtype())
    out.create_dataset(name,data=arr,compression="gzip")
