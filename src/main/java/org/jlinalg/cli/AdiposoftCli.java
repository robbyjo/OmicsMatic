/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.ZipFile;
import javax.imageio.ImageIO;
import javax.imageio.plugins.tiff.TIFFDirectory;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R026. Automatic Adiposoft 1.16 segmentation or measurement of reviewed object labels. */
final class AdiposoftCli {
    private AdiposoftCli() {}
    private static final String PLUGIN="1de6c6880bd49908e8a26f4ef72cc098f45fb743a4188bbe2e38c8f33bdcaff7";
    private static final String IJ="76c0dffa3bea0b1c9d78bbba73f127717428b981d1d69523a25bc9b119a81034";

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    adiposoft segment --images FILE.tsv --plugin Adiposoft.jar --imagej ij-1.51j.jar
                      --min-diameter N --max-diameter N --edges keep|exclude --out NEW [--timeout 300]
                    adiposoft labels --images FILE.tsv --out NEW
                    Both modes require --units um|pixel. Use TSV replicate, section, image, file,
                    pixel_size (microns per pixel or 1 for pixels). Paths relative to the TSV.
                    Segment uses the private 1.16 macro in ImageJ batch mode with an available display.
                    Labels measures reviewed TIFF IDs directly in Java. No automatic filtering.
                    SKIP3 restore prerequisites. FAIL2 check inputs and calibration.
                    Inspect ROIs and per-image results. See docs/literature/adiposoft.md.""");
            return 0;
        }
        try {
            if (!Set.of("labels","segment").contains(args[0])) throw new IOException("Select labels or segment");
            boolean auto=args[0].equals("segment");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),auto?
                    Set.of("images","plugin","imagej","min-diameter","max-diameter","edges","timeout","units","out"):
                    Set.of("images","units","out"));
            return VariantScoreAnalysis.execute("adiposoft",args[0],opt,out,err,
                    (dir,m,w)->measure(auto,opt,dir,m,w));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". Check adiposoft --help.");
            return 2;
        }
    }

    static double magnitude(String value,String key) throws IOException {
        double x=number(value,key);
        if (!(x>0 && Double.isFinite(x*x) && x*x>0)) throw new IOException("Supply a positive usable "+key);
        return x;
    }

    static double diameter(double area) throws IOException {
        // Adiposoft uses the rounded constant for reporting, full PI for the selection cutoffs.
        double d=Math.sqrt(4*area/3.1416);
        if (!(d>0 && Double.isFinite(d))) throw new IOException("Invalid object area. Check calibration");
        return d;
    }

    private record Section(String replicate,String section) {}
    private record ObjectSize(int id,double area,double diameter) {}
    private static final class Totals {
        int fields,detected;
        long n;
        double area,diam,fieldArea,fieldDiam;
        void add(List<ObjectSize> sizes) {
            fields++;
            if (sizes.isEmpty()) return;
            detected++;
            double a=0,d=0;
            for (ObjectSize size:sizes) { a+=size.area; d+=size.diameter; }
            area+=a; diam+=d; n+=sizes.size();
            fieldArea+=a/sizes.size(); fieldDiam+=d/sizes.size();
        }
    }

    private record Engine(Path jar,String macro,String low,String high,boolean exclude,int timeout) {}

    private static Engine engine(Map<String,String> opt,Path runtime) throws IOException {
        String edges=FollowupSupport.required(opt,"edges");
        if (!Set.of("keep","exclude").contains(edges)) throw new IOException("Use --edges keep or exclude");
        double min=magnitude(FollowupSupport.required(opt,"min-diameter"),"min-diameter");
        double max=magnitude(FollowupSupport.required(opt,"max-diameter"),"max-diameter");
        if (min>=max) throw new IOException("Choose increasing diameter bounds");
        int timeout=FollowupSupport.integer(opt,"timeout",300,1,86400);
        Pin jar=input(opt,"imagej"),plugin=input(opt,"plugin");
        Path ij=Files.copy(jar.path(),runtime.resolve("ij.jar"));
        Path p=Files.copy(plugin.path(),runtime.resolve("plugin.bin"));
        if (!IJ.equals(FollowupSupport.hash(ij)) || !PLUGIN.equals(FollowupSupport.hash(p)))
            throw new IOException("Unexpected runtime checksum. Use ImageJ 1.51j and Adiposoft 1.16");
        jar.check(); plugin.check();
        if (java.awt.GraphicsEnvironment.isHeadless())
            throw new VariantScoreAnalysis.Unavailable("ImageJ 1.51j needs a graphical session or a virtual display");
        try (var z=new ZipFile(p.toFile())) {
            // Execute the pinned automatic analysis and results loop. Bypass dialogs and editing UI.
            var lines=new String(z.getInputStream(z.getEntry("Adiposoft.ijm")).readAllBytes(),
                    java.nio.charset.StandardCharsets.UTF_8).lines().toList();
            String body=lines.get(40)+"\n"+String.join("\n",lines.subList(333,411))+
                    "\nif(nResults>0){\n"+String.join("\n",lines.subList(436,442))+"\n}\n";
            return new Engine(ij,body,decimal(min),decimal(max),edges.equals("exclude"),timeout);
        }
    }

    private static String decimal(double x) {
        return java.math.BigDecimal.valueOf(x).toPlainString();
    }

    static void checkImage(Path path,boolean labels) throws IOException {
        try (var s=ImageIO.createImageInputStream(path.toFile())) {
            var it=ImageIO.getImageReaders(s);
            if (!it.hasNext()) throw new IOException("Cannot decode TIFF "+path);
            var reader=it.next();
            try {
                if (!Set.of("tif","tiff").contains(reader.getFormatName().toLowerCase(Locale.ROOT)))
                    throw new IOException("Supply single-plane TIFFs");
                reader.setInput(s);
                if (reader.getNumImages(true)!=1) throw new IOException("Export one plane per TIFF");
                var t=TIFFDirectory.createFromMetadata(reader.getImageMetadata(0));
                if (t.containsTIFFField(274) && t.getTIFFField(274).getAsInt(0)!=1)
                    throw new IOException("Use top-left TIFF orientation");
                int photo=t.containsTIFFField(262)?t.getTIFFField(262).getAsInt(0):-1;
                int channels=t.containsTIFFField(277)?t.getTIFFField(277).getAsInt(0):1;
                if (!((photo==1 && channels==1) || (!labels && photo==2 && channels==3)))
                    throw new IOException("Use BlackIsZero grayscale or RGB without alpha for segmentation");
                if (!labels) {
                    if (!t.containsTIFFField(258)) throw new IOException("Missing TIFF bit depth");
                    for(int i=0;i<t.getTIFFField(258).getCount();i++)
                        if(t.getTIFFField(258).getAsInt(i)!=8) throw new IOException("Use 8 bits per channel");
                    if (t.containsTIFFField(339) && t.getTIFFField(339).getAsInt(0)!=1)
                        throw new IOException("Supply unsigned pixels");
                }
            } finally { reader.dispose(); }
        }
    }

    static List<ObjectSize> labels(Path path,double scale) throws IOException {
        var t=CellProfilerTiff.read(path,1);
        if (t.format()!=1 || (t.bits()!=8 && t.bits()!=16))
            throw new IOException("Supply unsigned 8- or 16-bit object labels");
        long[] counts=new long[1<<t.bits()];
        int[] row=new int[t.width()];
        for(int y=0;y<t.height();y++) {
            t.raster().getSamples(0,y,t.width(),1,0,row);
            for (int v:row) counts[v]++;
        }
        List<ObjectSize> sizes=new ArrayList<>();
        for(int k=1;k<counts.length;k++) if(counts[k]>0) {
            double area=counts[k]*scale*scale;
            sizes.add(new ObjectSize(k,area,diameter(area)));
        }
        return sizes;
    }

    private static List<ObjectSize> segment(Engine e,Pin source,double scale,Path dir,String tag) throws Exception {
        if (Math.abs(scale-Math.rint(scale*10000)/10000)>1e-12 || scale<0.0001)
            throw new IOException("For the macro use a calibration with at most four decimal places");
        Path job=Files.createDirectory(dir.resolve("runtime").resolve(tag)).toAbsolutePath();
        Path image=Files.copy(source.path(),job.resolve("input.tif"));
        if (!FollowupSupport.hash(image).equals(source.sha256())) throw new IOException("Image changed during copy");
        Path macro=job.resolve("auto.ijm");
        // Paths and identifiers supplied by the user never enter the generated macro text.
        String start="setBatchMode(true);\nr="+decimal(scale)+"; d="+e.low+"; D="+e.high+
                "; exedges="+e.exclude+";\nopen(\"input.tif\"); MyTitle=getTitle();\n";
        Files.writeString(macro,start+e.macro+"""
                if(nResults>0) {
                  roiManager("save","objects.zip");
                  for(i=0;i<nResults;i++){
                    print("OBJECT\\t"+i+"\\t"+d2s(getResult("Area",i),9)+"\\t"+d2s(getResult("D-eq",i),9));
                  }
                }
                print("COMPLETE\\t"+nResults);
                """);
        Path log=dir.resolve(tag+".log");
        String executable=File.separatorChar=='\\'?"java.exe":"java";
        List<String> cmd=List.of(Path.of(System.getProperty("java.home"),"bin",executable).toString(),
                // ImageJ 1.51j can stall in RankFilters when several workers share a field.
                "-XX:ActiveProcessorCount=1","-Duser.home="+job,"-Djava.io.tmpdir="+job,"-Dplugins.dir="+job,
                "-cp",e.jar.toAbsolutePath().toString(),"ij.ImageJ","-batch",macro.toString());
        int code=process(cmd,log,job,e.timeout);
        var sizes=new ArrayList<ObjectSize>();
        int expected=-1;
        try (var lines=Files.newBufferedReader(log)) {
            for(String line;(line=lines.readLine())!=null;) {
                if (line.startsWith("OBJECT\t")) {
                    String[] f=line.split("\t");
                    if(f.length!=4 || Integer.parseInt(f[1])!=sizes.size() || expected!=-1)
                        throw new IOException("Unexpected object order in "+tag);
                    double area=magnitude(f[2],"measured area"),d=magnitude(f[3],"measured diameter");
                    if(Math.abs(d-diameter(area))>1e-6)
                        throw new IOException("Inconsistent equivalent diameter in "+tag);
                    sizes.add(new ObjectSize(sizes.size()+1,area,d));
                } else if (line.startsWith("COMPLETE\t")) {
                    if (expected!=-1) throw new IOException("Duplicate ImageJ result");
                    expected=Integer.parseInt(line.substring(9));
                }
            }
        }
        if (code!=0 || expected!=sizes.size()) throw new IOException("ImageJ did not complete "+tag+
                ". Check image, display and runtime. "+diagnostic(log));
        if (expected>0) {
            Path rois=job.resolve("objects.zip");
            if (!Files.isRegularFile(rois)) throw new IOException("ImageJ produced no ROI archive for "+tag);
            try (var zip=new ZipFile(rois.toFile())) {
                if (zip.size()!=expected) throw new IOException("ROI count mismatch in "+tag);
            }
            Files.move(rois,dir.resolve(tag+".zip"));
        }
        FollowupSupport.removeTree(job);
        return sizes;
    }

    private static void measure(boolean auto,Map<String,String> opt,Path dir,Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        String unit=FollowupSupport.required(opt,"units");
        if (!Set.of("um","pixel").contains(unit)) throw new IOException("Select um or pixel");
        var list=input(opt,"images");
        Map<Section,Totals> groups=new LinkedHashMap<>();
        Map<String,String> hashes=new LinkedHashMap<>();
        Set<Path> paths=new HashSet<>();
        Path runtime=Files.createDirectory(dir.resolve("runtime"));
        Engine e=auto?engine(opt,runtime):null;
        int zeros=0;
        try(var records=open(list.path(),"replicate","section","image","file","pixel_size");
            var objects=output(dir,"objects.tsv","replicate","section","image","object","area","D-eq");
            var images=output(dir,"images.tsv","replicate","section","image","pixel_size","count",
                    "mean_area","mean_D-eq","roi_zip","status");
            var results=output(dir,"sections.tsv","replicate","section","images","with_objects","count",
                    "pooled_mean_area","pooled_mean_D-eq","image_mean_area","image_mean_D-eq")) {
            for (var row:records) {
                String rep=field(row,"replicate"),section=field(row,"section"),name=field(row,"image");
                double scale=magnitude(field(row,"pixel_size"),"pixel_size");
                if (unit.equals("pixel") && scale!=1) throw new IOException("Use pixel_size 1 for pixel units");
                var source=Pin.read(list.path().getParent().resolve(field(row,"file")).normalize());
                if (hashes.putIfAbsent(name,source.sha256())!=null || !paths.add(source.path().toRealPath()))
                    throw new IOException("Repeated image ID or file. List each image once");
                checkImage(source.path(),!auto);
                String tag=String.format(Locale.ROOT,"image-%05d",hashes.size());
                List<ObjectSize> sizes=auto?segment(e,source,scale,dir,tag):labels(source.path(),scale);
                source.check();
                var summary=new Totals();
                summary.add(sizes);
                groups.computeIfAbsent(new Section(rep,section),k->new Totals()).add(sizes);
                if (sizes.isEmpty()) zeros++;
                for (var s:sizes) objects.printRecord(rep,section,name,s.id,s.area,s.diameter);
                images.printRecord(rep,section,name,scale,summary.n,
                        sizes.isEmpty()?"":summary.fieldArea,sizes.isEmpty()?"":summary.fieldDiam,
                        auto && !sizes.isEmpty()?tag+".zip":"",sizes.isEmpty()?"no_objects":"measured");
            }
            for (var entry:groups.entrySet()) {
                var k=entry.getKey();var t=entry.getValue();
                results.printRecord(k.replicate,k.section,t.fields,t.detected,t.n,
                        t.n==0?"":t.area/t.n,t.n==0?"":t.diam/t.n,
                        t.n==0?"":t.fieldArea/t.detected,t.n==0?"":t.fieldDiam/t.detected);
            }
        }
        list.check();
        FollowupSupport.removeTree(runtime);
        if (hashes.isEmpty()) throw new IOException("Supply at least one image");
        if (zeros==hashes.size()) throw new IOException("No objects detected. Inspect images, labels, scale and size limits");
        if (zeros>0) warnings.add("Images with no objects: "+zeros+". Check images.tsv. Empty images do not contribute to means.");
        warnings.add("Keep images from one replicate together. Review object sizes and image means before comparing groups.");
        if(auto) {
            warnings.add("Review the ROI archives on the original images. The paper does not specify the plugin version or diameter limits.");
            manifest.put("plugin_sha256",PLUGIN); manifest.put("imagej_sha256",IJ);
        } else warnings.add("Labels mode counts all pixels with the same positive ID together. Supply one ID per reviewed object.");
        manifest.put("images_sha256",hashes);
        manifest.put("manifest_sha256",list.sha256());
        manifest.put("units",unit);
        manifest.put("images_without_objects",zeros);
    }
}
