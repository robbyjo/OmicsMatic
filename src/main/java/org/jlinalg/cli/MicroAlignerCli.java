/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R021. Register equal-size, prepared 2-D cycle images with original MicroAligner 1.0.0. */
final class MicroAlignerCli {
    private MicroAlignerCli() {}
    private static final String SOURCE = "9bea03cba676193c9ea27708d3e8fd1dc1f0f0828c7f7b940fec43f09cbfd6d7";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                    microaligner register --cycles TSV --reference-channel N --python FILE --out NEW
                      Columns cycle and file. Use consecutive cycles starting at 1, the fixed cycle.
                      One uncompressed YX or CYX grayscale TIFF per row, same shape and uint8/uint16.
                      Use the same one-based channel index throughout. Both dimensions must be >= 200.
                      --mode both (default, feature then optical flow) or feature. --timeout 3600 seconds.
                      SKIP3 missing files or runtime. FAIL2 invalid input, computation or output.
                      Inspect WARNINGS.md, runtime.log and alignment.tsv. See docs/literature/microaligner.md.""");
            return 0;
        }
        try {
            if (!args[0].equals("register")) throw new IOException("Choose register");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("cycles","python","reference-channel","mode","timeout","out"));
            return VariantScoreAnalysis.execute("microaligner","register",opts,out,err,
                    (dir,m,w) -> register(opts,dir,m,w));
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See microaligner --help.");
            return 2;
        }
    }

    static List<Pin> images(Path file) throws IOException {
        var pins = new ArrayList<Pin>();
        var paths = new HashSet<Path>();
        try (var table = open(file,"cycle","file")) {
            for (var row : table) {
                if (!field(row,"cycle").equals(Integer.toString(pins.size()+1)))
                    throw new IOException("Number cycles consecutively in row order, starting at 1");
                String value = field(row,"file");
                if (value.chars().anyMatch(Character::isISOControl))
                    throw new IOException("Remove control characters from TIFF paths");
                var path = file.toAbsolutePath().resolveSibling(value).normalize();
                var pin = Pin.read(path);
                if (!paths.add(path.toRealPath())) throw new IOException("Supply a distinct TIFF for each cycle");
                pins.add(pin);
            }
        }
        if (pins.size()<2) throw new IOException("Supply at least two cycles");
        return pins;
    }

    private static void register(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> w)
            throws Exception {
        int channel = positive(FollowupSupport.required(opts,"reference-channel"),"reference-channel");
        int timeout = positive(opts.getOrDefault("timeout","3600"),"timeout");
        String mode = opts.getOrDefault("mode","both");
        if (!Set.of("feature","both").contains(mode)) throw new IOException("Choose --mode feature or both");
        var cycles = input(opts,"cycles");
        var files = images(cycles.path());
        var runtime = Path.of(opts.getOrDefault("python","")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(runtime) || !Files.isExecutable(runtime))
            throw new VariantScoreAnalysis.Unavailable("Supply --python from the pinned MicroAligner 1.0.0 environment. See docs/literature/microaligner.md");
        var stage = Files.createDirectory(dir.resolve("registration"));
        var script = Files.writeString(stage.resolve("adapter.py"),SCRIPT);
        Files.write(stage.resolve("paths.txt"),files.stream().map(p -> p.path().toString()).toList());
        var log = dir.resolve("runtime.log");
        int rc = process(List.of(runtime.toString(),"-I","-B","-X","utf8",script.toAbsolutePath().toString(),
                Integer.toString(channel),mode,SOURCE),log,stage,timeout);
        if (rc==3) throw new VariantScoreAnalysis.Unavailable("Restore the pinned runtime from docs/literature/microaligner/requirements.txt. "+diagnostic(log));
        if (rc!=0) throw new IOException("Registration failed. Check TIFF axes, channel, image content and memory. "+diagnostic(log));
        cycles.check();
        for (Pin pin : files) pin.check();
        var products = audit(stage,files.size(),channel,mode.equals("both"),w);
        m.put("engine","MicroAligner 1.0.0");
        m.put("source_sha256",SOURCE); m.put("adapter_sha256",FollowupSupport.hash(script));
        m.put("cycles_sha256",cycles.sha256()); m.put("images_sha256",files.stream().map(Pin::sha256).toList());
        m.put("reference_cycle",1); m.put("reference_channel",channel); m.put("mode",mode);
        for (Path product : products) Files.move(product,dir.resolve(product.getFileName()));
        FollowupSupport.removeTree(stage);
        w.add("Review alignment.tsv and all channels for residual shifts or distortion. Input calibration and descriptive TIFF metadata are not copied.");
        w.add("R021 gives no saved configuration. The adapter uses the 1.0.0 example settings with one CPU worker.");
    }

    private static Path checked(Path path, String hash) throws IOException {
        if (!Files.isRegularFile(path,LinkOption.NOFOLLOW_LINKS) || Files.size(path)==0
                || !FollowupSupport.hash(path).equals(hash)) throw new IOException("Missing or changed result " + path.getFileName());
        return path;
    }

    static List<Path> audit(Path stage, int count, int channel, boolean flow, List<String> warnings)
            throws IOException {
        var paths = new ArrayList<Path>();
        var results = stage.resolve("alignment.tsv");
        var versions = stage.resolve("versions.tsv");
        if (!Files.isRegularFile(results) || !Files.isRegularFile(versions))
            throw new IOException("Incomplete registration report");
        var runtime = new HashMap<String,String>();
        try (var table = open(versions,"package","version")) {
            for (var row : table)
                if (runtime.put(field(row,"package"),field(row,"version"))!=null)
                    throw new IOException("Duplicate version row");
        }
        if (!"1.0.0".equals(runtime.get("microaligner")) || !SOURCE.equals(runtime.get("source_sha256")))
            throw new IOException("Unexpected MicroAligner release or sources");
        paths.add(versions);
        paths.add(results);
        int n=0;
        List<String> shape = null;
        try (var table = open(results,"cycle","channels","height","width","dtype","a00","a01","a02",
                "a10","a11","a12","nmi_before","nmi_after","max_flow","image_sha256","flow_sha256")) {
            for (var row : table) {
                if (positive(field(row,"cycle"),"cycle")!=++n || n>count) throw new IOException("Wrong output cycle order");
                var dim = List.of(field(row,"channels"),field(row,"height"),field(row,"width"),field(row,"dtype"));
                if (positive(dim.get(0),"channels")<channel || positive(dim.get(1),"height")<200
                        || positive(dim.get(2),"width")<200 || !Set.of("uint8","uint16").contains(dim.get(3))
                        || (shape!=null && !shape.equals(dim))) throw new IOException("Changed image shape or type");
                shape = dim;
                double[] a = new double[6];
                for (int j=0; j<a.length; j++) {
                    String key = "a"+(j/3)+(j%3);
                    a[j] = number(field(row,key),key);
                }
                boolean identity = a[0]==1 && a[4]==1 && a[1]==0 && a[2]==0 && a[3]==0 && a[5]==0;
                double det = a[0]*a[4]-a[1]*a[3];
                if (!Double.isFinite(det) || det<=0 || (n==1 && !identity))
                    throw new IOException("Invalid affine mapping for cycle "+n);
                double before = number(field(row,"nmi_before"),"nmi_before");
                double after = number(field(row,"nmi_after"),"nmi_after");
                double max = number(field(row,"max_flow"),"max_flow");
                if (max<0 || Math.min(before,after)<-1e-9 || Math.max(before,after)>1+1e-9)
                    throw new IOException("Invalid registration diagnostics");
                if (n>1 && identity) warnings.add("Cycle "+n+" retained the identity feature transform. Check landmark coverage and runtime.log.");
                if (n>1 && after<=before) warnings.add("Cycle "+n+" did not improve normalized mutual information against cycle 1. Inspect the overlay.");
                paths.add(checked(stage.resolve("aligned-"+n+".tif"),field(row,"image_sha256")));
                String digest = field(row,"flow_sha256");
                if (flow && n>1) paths.add(checked(stage.resolve("flow-"+n+".npy"),digest));
                else if (!digest.equals("-") || max!=0) throw new IOException("Unexpected optical flow for cycle "+n);
            }
        }
        if (n!=count) throw new IOException("Missing registered cycles");
        return paths;
    }

    private static final String SCRIPT = """
            import csv, hashlib, importlib.metadata as md, os, sys
            from pathlib import Path
            for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
                os.environ[name] = "1"
            channel = int(sys.argv[1])-1
            both = sys.argv[2]=="both"
            try:
                required = dict(microaligner="1.0.0", numpy="1.23.5", scipy="1.10.1", dask="2023.5.0",
                                tifffile="2023.7.10", **{"scikit-image":"0.20.0","scikit-learn":"1.2.2",
                                "opencv-contrib-python":"4.7.0.72"})
                for name,version in required.items():
                    if md.version(name)!=version:
                        raise RuntimeError(f"Expected {name} {version}")
                import cv2 as cv, numpy as np, tifffile as tif
                import microaligner as ma
                from microaligner.shared_modules.utils import set_number_of_dask_workers
                from microaligner.shared_modules.similarity_scoring import mi_tiled
                if not hasattr(getattr(cv,"xfeatures2d",None),"DAISY_create"):
                    raise RuntimeError("The active cv2 module lacks the OpenCV contrib DAISY descriptor")
                base = Path(ma.__file__).parent
                source = hashlib.sha256()
                for key,path in sorted((p.relative_to(base).as_posix(),p) for p in base.rglob("*.py")):
                    source.update(key.encode()+bytes([0])+path.read_bytes())
                if source.hexdigest()!=sys.argv[3]:
                    raise RuntimeError("MicroAligner source hash differs from the published wheel")
            except Exception as exc:
                print("Runtime unavailable:",exc)
                sys.exit(3)
            with open("versions.tsv","w",newline="") as out:
                w = csv.writer(out,delimiter=chr(9))
                w.writerows([("package","version"),("python",sys.version.split()[0]),*required.items(),
                             ("source_sha256",source.hexdigest())])
            cv.setNumThreads(1)
            cv.setRNGSeed(0)
            set_number_of_dask_workers(1)
            with open("paths.txt",encoding="utf-8") as manifest:
                paths = [line.rstrip(chr(10)) for line in manifest]

            def sha(name):
                h = hashlib.sha256()
                with open(name,"rb") as f:
                    for part in iter(lambda:f.read(1048576),b""):
                        h.update(part)
                return h.hexdigest()

            def read(path):
                with tif.TiffFile(path,_multifile=False) as tf:
                    if len(tf.series)!=1 or tf.series[0].axes not in ("YX","CYX"):
                        raise ValueError("Use a single YX or CYX grayscale TIFF series")
                    s = tf.series[0]
                    channels = 1 if s.axes=="YX" else s.shape[0]
                    if len(s.levels)!=1 or len(tf.pages)!=channels or channel>=channels:
                        raise ValueError("Check reference channel and supply one page per channel without pyramids")
                    if min(s.shape[-2:])<200 or str(s.dtype) not in ("uint8","uint16"):
                        raise ValueError("Use uint8 or uint16 with height and width >= 200")
                    if any(p.photometric!=1 or p.samplesperpixel!=1 for p in tf.pages):
                        raise ValueError("Use grayscale MINISBLACK pages")
                    if any(p.compression!=1 or p.tags.valueof("Orientation",1)!=1 for p in tf.pages):
                        raise ValueError("Supply uncompressed TIFF pages with top-left orientation")
                    return s.asarray().reshape((channels,*s.shape[-2:]))

            def gray(plane):
                if plane.min()==plane.max():
                    raise ValueError("Constant reference channel. Choose an informative shared channel")
                return cv.normalize(plane,None,0,255,cv.NORM_MINMAX,cv.CV_8U)

            # The 1.0.0 configuration example and class constructors differ on optical flow.
            feature, optical, warper = ma.FeatureRegistrator(), ma.OptFlowRegistrator(), ma.Warper()
            for engine in (feature,optical):
                engine.num_pyr_lvl, engine.num_iterations, engine.tile_size = 3,3,1000
            feature.use_full_res_img, feature.use_dog = False,True
            optical.use_full_res_img, optical.use_dog = True,False
            optical.overlap, warper.overlap, warper.tile_size = 100,100,1000

            def warp(plane,flow):
                warper.image, warper.flow = plane,flow
                return warper.warp()

            with open("alignment.tsv","w",newline="") as report:
                writer = csv.writer(report,delimiter=chr(9))
                writer.writerow("cycle channels height width dtype a00 a01 a02 a10 a11 a12 nmi_before nmi_after max_flow image_sha256 flow_sha256".split())
                for i,path in enumerate(paths,1):
                    stack = read(path)
                    if i==1:
                        shape, dtype = stack.shape, stack.dtype
                        ref = previous = gray(stack[channel])
                        feature.ref_img = ref
                    elif stack.shape!=shape or stack.dtype!=dtype:
                        raise ValueError(f"Cycle {i} has inconsistent channel count, dimensions or pixel type")
                    current = gray(stack[channel])
                    before = mi_tiled(ref,current,1000)
                    a = np.eye(2,3)
                    digest, maximum = "-",0
                    if i>1:
                        feature.mov_img = current
                        a = feature.register(reuse_ref_img=True)
                        if a.shape!=(2,3) or not np.isfinite(a).all():
                            raise ValueError("Invalid feature transform")
                        for k in range(shape[0]):
                            stack[k] = ma.transform_img_with_tmat(stack[k],ref.shape,a)
                        if both:
                            moving = gray(stack[channel])
                            optical.ref_img, optical.mov_img = previous,moving
                            flow = optical.register()
                            if flow.shape!=(*ref.shape,2) or not np.isfinite(flow).all():
                                raise ValueError("Invalid dense flow")
                            previous = warp(moving,flow)
                            for k in range(shape[0]):
                                stack[k] = warp(stack[k],flow)
                            maximum = float(np.linalg.norm(flow,axis=-1).max())
                            flowfile = f"flow-{i}.npy"
                            np.save(flowfile,flow,allow_pickle=False)
                            if not np.array_equal(flow,np.load(flowfile,allow_pickle=False,mmap_mode="r")):
                                raise ValueError("Flow readback failed")
                            digest = sha(flowfile)
                    after = mi_tiled(ref,gray(stack[channel]),1000)
                    image = f"aligned-{i}.tif"
                    mono = shape[0]==1
                    tif.imwrite(image,stack[0] if mono else stack,photometric="minisblack",
                                metadata={"axes":"YX" if mono else "CYX"})
                    check = read(image)
                    if check.dtype!=dtype or not np.array_equal(check,stack):
                        raise ValueError("TIFF readback failed")
                    writer.writerow([i,*shape,dtype,*a.ravel(),before,after,maximum,sha(image),digest])
                    del check,stack
            """;
}
