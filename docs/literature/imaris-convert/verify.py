# SPDX-License-Identifier: GPL-3.0-or-later
"""Reproduce R021 synthetic TIFF to IMS checks with an independently blocked upstream run."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

WHEEL = "PyImarisWriter-0.7.0-py3-none-any.whl"
SHA = "4ce951176b33007ab441478794e9ce2c2dcc61a0197887fb85b00cdafa6fe191"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def direct(root, tag):
    """Pass whole channel arrays from the generator to the API, with no TIFF decoding."""
    import numpy as np
    from datetime import datetime
    sys.path.insert(0, str(root / "api"))
    import PyImarisWriter.PyImarisWriter as pw

    data = np.load(tag + ".npy")
    count, z, y, x = data.shape
    size = pw.ImageSize
    opts = pw.Options()
    opts.mNumberOfThreads = 1
    writer = pw.ImageConverter(data.dtype.name, size(x=x,y=y,z=z,c=count,t=1),
                               size(x=1,y=1,z=1,c=1,t=1), pw.DimensionSequence("x","y","z","c","t"),
                               size(x=x,y=y,z=z,c=1,t=1), tag+".ims", opts, "Direct", "1", pw.CallbackClass())
    try:
        colors, params = [], pw.Parameters()
        for i, channel in enumerate(data):
            writer.CopyBlock(channel, size(x=0,y=0,z=0,c=i,t=0))
            params.set_channel_name(i,"Channel "+str(i))
            color = pw.ColorInfo()
            color.set_base_color(pw.Color(r=1,g=1,b=1,a=1))
            color.mOpacity, color.mRangeMax = 1, int(np.iinfo(data.dtype).max)
            colors.append(color)
        writer.Finish(pw.ImageExtents(0,0,0,x*0.123,y*0.27,z*3.1),params,
                      [datetime(1970,1,1)],colors,False)
    finally:
        writer.Destroy()


def check_case(root, cli, tag, data, order):
    import numpy as np
    import tifffile
    import h5py

    count, z, y, x = data.shape
    np.save(root / (tag+".npy"), data)
    pages = data.swapaxes(0,1) if order == "CZ" else data
    pages = pages.reshape(count*z,y,x)
    tifffile.imwrite(root / (tag+".tif"), pages, metadata=None, photometric="minisblack")
    subprocess.run([sys.executable,"-I","-B",Path(__file__).resolve(),"--direct",tag],
                   cwd=root,check=True,timeout=120)
    dest = cli(tag+".tif",tag,0,"--channels",str(count),"--order",order)
    with (dest/"planes.tsv").open() as rows:
        actual = list(csv.DictReader(rows,delimiter="\t"))
    expected = [{"page":str(k*count+c if order=="CZ" else c*z+k),"channel":str(c),
                 "z":str(k),"uint_le_sha256":sha256(data[c,k].tobytes()).hexdigest()}
                for c in range(count) for k in range(z)]
    require(expected==actual,"plane provenance mismatch")
    stacks = []
    histograms = 0
    with h5py.File(root/(tag+".ims")) as direct_file, h5py.File(dest/"volume.ims") as result:
        def txt(v):
            return b"".join(v).decode()
        image = result["DataSetInfo/Image"].attrs
        require(txt(image["Unit"])=="um","units")
        for n, axis, step, i in zip((x,y,z),"XYZ",(.123,.27,3.1),range(3)):
            require(int(txt(image[axis]))==n and float(txt(image[f"ExtMin{i}"]))==0 and
                    np.isclose(float(txt(image[f"ExtMax{i}"])), n*step,rtol=1e-7),"extents")
        require(list(result["DataSet"])==list(direct_file["DataSet"]),"resolution levels")
        require("Thumbnail/Data" in result,"missing thumbnail")
        for level in result["DataSet"]:
            dims = None
            for c in range(count):
                path = f"DataSet/{level}/TimePoint 0/Channel {c}"
                channel, reference = result[path], direct_file[path]
                dims = [int(txt(channel.attrs["ImageSize"+axis])) for axis in "ZYX"]
                require(dims==[int(txt(reference.attrs["ImageSize"+axis])) for axis in "ZYX"],"image size")
                crop = tuple(slice(n) for n in dims)
                pixels = channel["Data"][crop]
                require(pixels.dtype==data.dtype and np.array_equal(pixels,reference["Data"][crop]),
                        "upstream pyramid voxels "+path)
                if level=="ResolutionLevel 0":
                    require(np.array_equal(pixels,data[c]),"input voxels "+path)
                    require("Histogram" in channel,"missing level zero histogram")
                require(set(channel)==set(reference),"channel datasets")
                for name in channel:
                    if name.startswith("Histogram"):
                        require(np.array_equal(channel[name][...],reference[name][...]),"upstream "+name)
                        histograms += 1
            stacks.append(dims)
    return {"dtype":data.dtype.name,"order":order,"shape_czyx":list(data.shape),
            "direct_block_shape_zyx":[z,y,x],"compared_levels_zyx":stacks,
            "source_voxels_verified":int(data.size),"source_czyx_sha256":sha256(data.tobytes()).hexdigest(),
            "upstream_histograms_verified":histograms,"upstream_voxel_mismatches":0,"upstream_histogram_mismatches":0}


def main():
    import numpy as np
    import tifffile
    import h5py
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source","java","jar","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    args = parser.parse_args()
    jar, wheel = args.jar.resolve(), (args.source/WHEEL).resolve()
    require(sha256(wheel.read_bytes()).hexdigest()==SHA,"Restore the original PyImarisWriter 0.7.0 wheel")
    result = {"jar_sha256":sha256(jar.read_bytes()).hexdigest(),"writer_sha256":SHA,
              "writer":"PyImarisWriter 0.7.0","numpy":np.__version__,"h5py":h5py.__version__,
              "tifffile":tifffile.__version__,"python":sys.version.split()[0],"cases":[]}
    with TemporaryDirectory(dir=args.source.resolve(),prefix="IMS checks ") as tmp:
        root = Path(tmp)
        with ZipFile(wheel) as archive:
            archive.extractall(root/"api")

        def cli(name, out, expected, *extra, writer=wheel):
            cmd = [args.java.resolve(),"-jar",jar,"imaris","convert","--input",name,
                   "--spacing-um","0.123,0.27,3.1","--writer",writer,"--python",sys.executable,
                   "--out",out,*extra,"--no-config","--no-log"]
            p = subprocess.run(cmd,cwd=root,capture_output=True,text=True,errors="replace",timeout=180)
            require(p.returncode==expected,f"{out} exit {p.returncode}\n{p.stdout}\n{p.stderr}")
            dest = root/out
            status = json.loads((dest/"analysis-status.json").read_bytes())
            require(status["exit_code"]==expected,"status "+out)
            warnings = (dest/"WARNINGS.md").read_text(encoding="utf8")
            marker = {0:"placeholder",2:"FAIL2",3:"SKIP3"}[expected]
            require(marker in warnings and marker in p.stderr,"diagnostic "+out)
            require((dest/"volume.ims").exists()==(expected==0) and not (dest/"writer").exists(),"products "+out)
            return dest

        for bits,order,shape in [(16,"CZ",(2,7,403,513)), (8,"ZC",(3,5,31,63)), (16,"ZC",(1,3,33,46))]:
            tag = f"u{bits}-{order}"
            values = np.arange(np.prod(shape),dtype=np.uint64)
            data = (values*1031 + values//5).astype(f"uint{bits}").reshape(shape)
            data[0,0,0,1] = np.iinfo(data.dtype).max
            result["cases"].append(check_case(root,cli,tag,data,order))
        (root/"bad.tif").write_bytes(b"invalid")
        cli("bad.tif","bad",2)
        cli("u16-CZ.tif","missing",3,writer="absent.whl")
        cli("u8-ZC.tif","changed",2,writer="bad.tif")
        result["diagnostic_exit_codes"] = {"invalid_tiff":2,"missing_wheel":3,"changed_wheel":2}
    with args.out.open("x",encoding="utf8",newline="\n") as output:
        json.dump(result,output,indent=2,sort_keys=True)
        output.write("\n")


if __name__ == "__main__":
    if len(sys.argv)==3 and sys.argv[1]=="--direct":
        direct(Path.cwd(),sys.argv[2])
    else:
        main()
