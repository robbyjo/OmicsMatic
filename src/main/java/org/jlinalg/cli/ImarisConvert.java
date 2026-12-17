/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Group;
import io.jhdf.api.Node;
import io.jhdf.object.datatype.FixedPoint;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.*;
import javax.imageio.ImageIO;
import javax.imageio.plugins.tiff.TIFFDirectory;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R021. Verify TIFF samples independently of the upstream IMS writer and TIFF decoder. */
final class ImarisConvert {
    private ImarisConvert() {}
    static final Set<String> OPTIONS = Set.of("input","spacing-um","channels","order","python","writer","timeout","out");
    static final String HELP = """
            imaris convert --input STACK.tif --spacing-um X,Y,Z --python PYTHON.EXE
              --writer PyImarisWriter-0.7.0-py3-none-any.whl --out NEW [--timeout SECONDS]
              [--channels N --order CZ|ZC]  First letter varies fastest. One time point.
              Unsigned 8/16-bit grayscale pages, 2+ Z planes. Windows x64, NumPy, tifffile.
              Writes volume.ims and planes.tsv after independent voxel and calibration checks.
              SKIP3 missing input/runtime. FAIL2 invalid data or conversion. See docs/literature/imaris-convert.md.
            """;
    static final String SHA = "4ce951176b33007ab441478794e9ce2c2dcc61a0197887fb85b00cdafa6fe191";

    static void run(Map<String,String> opt, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        Pin stack = input(opt,"input");
        String[] values = FollowupSupport.required(opt,"spacing-um").split(",",-1);
        if (values.length != 3) throw new IOException("Specify --spacing-um X,Y,Z in micrometres");
        double[] spacing = new double[3];
        for (int i=0; i<3; i++) {
            spacing[i] = number(values[i],"voxel spacing");
            if (spacing[i] <= 0) throw new IOException("Voxel spacing must be positive");
        }
        int channels = positive(opt.getOrDefault("channels","1"),"--channels");
        String order = channels == 1 ? opt.getOrDefault("order","CZ") : FollowupSupport.required(opt,"order");
        if (!Set.of("CZ","ZC").contains(order)) throw new IOException("Set --order CZ or ZC, fastest dimension first");
        int timeout = positive(opt.getOrDefault("timeout","3600"),"--timeout");
        Stack image = inspect(stack.path(),channels,order);
        double[] max = {image.x * spacing[0],image.y * spacing[1],image.z * spacing[2]};
        for (double v : max) if (!Float.isFinite((float)v) || v < 1e-6)
            throw new IOException("Physical dimensions out of IMS range, check --spacing-um");
        manifest.put("dimensions_xyzc",List.of(image.x,image.y,image.z,channels));
        manifest.put("spacing_xyz_um",spacing);
        manifest.put("page_order_fastest_first",order);
        manifest.put("bits_per_sample",image.bits);
        manifest.put("writer","PyImarisWriter 0.7.0");
        if (!opt.containsKey("writer") || !opt.containsKey("python"))
            throw new VariantScoreAnalysis.Unavailable("Supply --python with NumPy and tifffile and --writer with the Windows x64 PyImarisWriter 0.7.0 wheel");
        Pin wheel = input(opt,"writer");
        if (!SHA.equals(wheel.sha256())) throw new IOException("Expected the original PyImarisWriter 0.7.0 PyPI wheel with SHA-256 " + SHA);
        Pin python = input(opt,"python");
        manifest.put("writer_sha256",SHA);
        manifest.put("python_sha256",python.sha256());
        Path log = dir.resolve("writer.log");
        int code = process(List.of(python.path().toString(),"-I","-B","-X","utf8","-c",WRITER,
                wheel.path().toString(),SHA,stack.path().toString(),String.valueOf(image.x),String.valueOf(image.y),
                String.valueOf(image.z),String.valueOf(channels),order,"uint"+image.bits,
                String.valueOf(max[0]),String.valueOf(max[1]),String.valueOf(max[2])),log,dir,timeout);
        if (code == 3) throw new VariantScoreAnalysis.Unavailable("Check Windows x64, the VC++ runtime, NumPy and tifffile. " + diagnostic(log));
        if (code != 0) throw new IOException("ImarisWriter failed with code " + code + ". " + diagnostic(log));
        FollowupSupport.removeTree(dir.resolve("writer"));
        verify(image,dir,max);
        stack.check();
        wheel.check();
        python.check();
        warnings.add("Conversion used the supplied spacing and page order with zero origin. "
                + "Channel names, grayscale display and the timestamp 1970-01-01 are placeholders. "
                + "Keep the source TIFF and acquisition metadata. Review planes.tsv before analysis.");
    }

    record Stack(int x, int y, int z, int channels, String order, int bits, List<String> hashes) {
        int page(int c, int k) { return order.equals("CZ") ? k * channels + c : c * z + k; }
    }

    static Stack inspect(Path path, int channels, String order) throws Exception {
        try (var in = ImageIO.createImageInputStream(path.toFile())) {
            if (in == null) throw new IOException("Cannot read input TIFF");
            var readers = ImageIO.getImageReaders(in);
            if (!readers.hasNext()) throw new IOException("Expected a multipage grayscale TIFF");
            var reader = readers.next();
            try {
                if (!Set.of("tif","tiff").contains(reader.getFormatName().toLowerCase(Locale.ROOT)))
                    throw new IOException("Expected TIFF input");
                reader.setInput(in);
                int n = reader.getNumImages(true);
                if (n % channels != 0 || n / channels < 2)
                    throw new IOException("Expected complete channels and at least two TIFF pages per channel");
                int x = reader.getWidth(0), y = reader.getHeight(0), bits = 0;
                List<String> hashes = new ArrayList<>();
                for (int page=0; page<n; page++) {
                    TIFFDirectory tags = TIFFDirectory.createFromMetadata(reader.getImageMetadata(page));
                    int depth = tag(tags,258,1);
                    if (page == 0) bits = depth;
                    if (reader.getWidth(page) != x || reader.getHeight(page) != y || depth != bits
                            || (bits != 8 && bits != 16) || tag(tags,262,-1) != 1 || tag(tags,277,1) != 1
                            || tag(tags,339,1) != 1 || tag(tags,274,1) != 1 || tag(tags,254,0) != 0
                            || tags.containsTIFFField(330))
                        throw new IOException("Page " + page + " requires uniform, top-left, full-resolution unsigned 8/16-bit BlackIsZero grayscale");
                    var raster = reader.read(page).getRaster();
                    hashes.add(hash(raster.getSamples(0,0,x,y,0,(int[])null),bits));
                }
                return new Stack(x,y,n/channels,channels,order,bits,List.copyOf(hashes));
            } finally {
                reader.dispose();
            }
        }
    }

    private static int tag(TIFFDirectory tags, int number, int fallback) {
        var field = tags.getTIFFField(number);
        return field == null ? fallback : field.getAsInt(0);
    }

    private static String hash(Object samples, int bits) throws Exception {
        MessageDigest digest = MessageDigest.getInstance("SHA-256");
        if (bits == 16 && samples instanceof int[] u16) {
            for (int v : u16) {
                digest.update((byte)v);
                digest.update((byte)(v >>> 8));
            }
        } else if (bits == 8 && samples instanceof int[] u8) {
            for (int v : u8) digest.update((byte)v);
        } else if (bits == 8 && samples instanceof short[] u8) {
            for (short v : u8) digest.update((byte)v);
        } else throw new IOException("Unexpected decoded sample type " + samples.getClass());
        return HexFormat.of().formatHex(digest.digest());
    }

    private static String attr(Node n, String key) throws IOException {
        var value = n.getAttribute(key);
        if (value == null || !(value.getData() instanceof String[] s))
            throw new IOException("Missing IMS text attribute " + key + " on " + n.getPath());
        return String.join("",s);
    }

    static void verify(Stack image, Path dir, double[] max) throws Exception {
        Path result = dir.resolve("volume.ims");
        if (!Files.isRegularFile(result)) throw new IOException("Writer produced no volume.ims");
        try (var in = Files.newByteChannel(result);
             var hdf = new HdfFile(in,result.toUri());
             var report = VariantScoreAnalysis.output(dir,"planes.tsv","page","channel","z","uint_le_sha256")) {
            Node info = hdf.getByPath("/DataSetInfo/Image");
            Group level = (Group)hdf.getByPath("/DataSet/ResolutionLevel 0");
            Group time = (Group)level.getChild("TimePoint 0");
            if (!"ImarisDataSet".equals(attr(hdf,"ImarisDataSet")) || !"um".equals(attr(info,"Unit"))
                    || level.getChildren().size() != 1 || time.getChildren().size() != image.channels)
                throw new IOException("Wrong IMS type, unit, time or channel count");
            int[] dimensions = {image.x,image.y,image.z};
            for (int i=0; i<3; i++) {
                double lo = number(attr(info,"ExtMin"+i),"IMS minimum");
                double hi = number(attr(info,"ExtMax"+i),"IMS maximum");
                if (lo != 0 || hi <= 0 || Math.abs(hi-max[i]) > Math.ulp((float)max[i]) + 1e-9)
                    throw new IOException("IMS calibration mismatch on axis "+i);
            }
            for (int c=0; c<image.channels; c++) {
                Group channel = (Group)time.getChild("Channel "+c);
                var data = (io.jhdf.api.Dataset)channel.getChild("Data");
                if (!(data.getDataType() instanceof FixedPoint f) || f.isSigned() || f.getBitPrecision() != image.bits
                        || f.getBitOffset() != 0 || f.getSize() * 8 != image.bits || data.getDimensions().length != 3)
                    throw new IOException("IMS pixel type or rank mismatch in channel "+c);
                for (int i=0; i<3; i++) {
                    String axis = "XYZ".substring(i,i+1);
                    if (Integer.parseInt(attr(info,axis)) != dimensions[i] || data.getDimensions()[2-i] < dimensions[i]
                            || Integer.parseInt(attr(channel,"ImageSize"+axis)) != dimensions[i])
                        throw new IOException("IMS dimension mismatch on axis "+axis);
                }
                for (int z=0; z<image.z; z++) {
                    int page = image.page(c,z);
                    Object values = data.getDataFlat(new long[]{z,0,0},new int[]{1,image.y,image.x});
                    String digest = hash(values,image.bits);
                    if (!digest.equals(image.hashes.get(page)))
                        throw new IOException("IMS pixel mismatch at TIFF page "+page+" in channel "+c+" Z="+z);
                    report.printRecord(page,c,z,digest);
                }
            }
        }
    }

    // Use a separate interpreter. Its bundled HDF5 DLL must not share a process with h5py.
    private static final String WRITER = """
            import sys, os, hashlib, io, zipfile, ctypes
            from pathlib import Path
            from datetime import datetime
            if sys.platform != 'win32' or sys.maxsize <= 2**32:
                print('PyImarisWriter 0.7.0 requires 64-bit Windows Python')
                sys.exit(3)
            wheel, expected, source = sys.argv[1:4]
            x, y, z, channels = map(int,sys.argv[4:8])
            order, dtype = sys.argv[8:10]
            bounds = list(map(float,sys.argv[10:13]))
            raw = Path(wheel).read_bytes()
            if hashlib.sha256(raw).hexdigest() != expected:
                sys.exit('PyImarisWriter wheel changed')
            runtime = Path('writer').resolve()
            with zipfile.ZipFile(io.BytesIO(raw)) as archive:
                archive.extractall(runtime)
            sys.path.insert(0,str(runtime))
            try:
                import numpy as np, tifffile
                import PyImarisWriter.PyImarisWriter as pw
                dll = ctypes.CDLL(str(runtime/'PyImarisWriter'/'bpImarisWriter96.dll'))
            except (ImportError, OSError) as error:
                print(error)
                sys.exit(3)
            print('Python',sys.version,'NumPy',np.__version__,'tifffile',tifffile.__version__,'PyImarisWriter 0.7.0',flush=True)
            def size(x,y,z,c=1,t=1):
                return pw.ImageSize(x=x,y=y,z=z,c=c,t=t)
            opts = pw.Options()
            opts.mNumberOfThreads = 2
            with tifffile.TiffFile(source) as tif:
                if len(tif.pages) != z * channels:
                    sys.exit('TIFF page count disagreement')
                converter = pw.ImageConverter(dtype,size(x,y,z,channels),size(1,1,1),
                        pw.DimensionSequence('x','y','z','c','t'),size(x,y,1),'volume.ims',
                        opts,'OmicsMatic','1',pw.CallbackClass())
                try:
                    for i,page in enumerate(tif.pages):
                        if order == 'CZ':
                            k,c = divmod(i,channels)
                        else:
                            c,k = divmod(i,z)
                        try:
                            plane = page.asarray()
                        except ValueError as error:
                            if 'imagecodecs' in str(error):
                                print(error)
                                sys.exit(3)
                            raise
                        if plane.shape != (y,x) or plane.dtype.name != dtype:
                            sys.exit('TIFF shape or type disagreement on page '+str(i))
                        converter.CopyBlock(np.ascontiguousarray(plane,dtype=dtype),size(0,0,k,c,0))
                    params = pw.Parameters()
                    colors = []
                    for c in range(channels):
                        params.set_channel_name(c,'Channel '+str(c))
                        color = pw.ColorInfo()
                        color.set_base_color(pw.Color(r=1,g=1,b=1,a=1))
                        color.mOpacity = 1
                        color.mRangeMax = int(np.iinfo(dtype).max)
                        colors.append(color)
                    converter.Finish(pw.ImageExtents(0,0,0,*bounds),params,[datetime(1970,1,1)],colors,False)
                finally:
                    converter.Destroy()
            """;
}
