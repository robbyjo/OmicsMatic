/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R011. A single fluorescent marker on a time series of 2D fields. */
final class SpotTrackerCli {
    private SpotTrackerCli() {}

    static final String PLUGIN="1180032df012937647d0162140fd4cde9548db1ec3a8aca658e79edc1a078ccf";
    static final String IJ="2e1a09961dfb41cee66ddc821b2577a41a072566ce45a49bae69267099741e20";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    spot-tracker track --input movie.tif --plugin SpotTracker2D_.jar --imagej ij-1.54p.jar
                      --seed auto|FRAME,X,Y --delta N --cost A,B,C,D --refine yes|no --out NEW [--timeout 300]
                    spot-tracker displacement --input track.tsv --out NEW
                    Both accept [--reference-frame 1] [--pixel-um S]. Frames start at 1, pixel indices at 0.
                    Track one bright marker on a single-channel 8/16-bit grayscale 2D TIFF time stack.
                    Supply intensity, variation, movement and center coefficients in that order.
                    Tracking requires a JDK and the original EPFL research plugin. Cite Sage et al. (2005).
                    Displacement reads frame,x,y TSV columns. Positive y points down. Inspect displacement.tsv.
                    SKIP3 restore the named prerequisite. FAIL2 correct input or settings. Use a new directory.
                    See docs/literature/spot-tracker.md for runtime conditions and coordinate conventions.""");
            return 0;
        }
        try {
            String mode=args[0];
            var keys=switch (mode) {
                case "track" -> Set.of("input","plugin","imagej","seed","delta","cost","refine","out",
                        "timeout","reference-frame","pixel-um");
                case "displacement" -> Set.of("input","reference-frame","pixel-um","out");
                default -> throw new IOException("Select track or displacement");
            };
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("spot-tracker",mode,opt,out,err,
                    (dir,m,w)->execute(mode,opt,dir,m,w));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See spot-tracker --help.");
            return 2;
        }
    }

    record Point(double x,double y) {}
    record Settings(String seed,int delta,String cost,boolean refine,int timeout) {}

    static Settings settings(Map<String,String> opt) throws IOException {
        String seed=FollowupSupport.required(opt,"seed");
        if (!seed.equals("auto")) {
            String[] q=seed.split(",",-1);
            if (q.length!=3 || !q[1].matches("[0-9]+") || !q[2].matches("[0-9]+"))
                throw new IOException("Use auto or a seed with integer FRAME,X,Y");
            positive(q[0],"seed frame");
            try {
                Integer.parseInt(q[1]);
                Integer.parseInt(q[2]);
            } catch (NumberFormatException e) {
                throw new IOException("Seed coordinates exceed integer range");
            }
        }
        int delta=positive(FollowupSupport.required(opt,"delta"),"delta");
        String cost=FollowupSupport.required(opt,"cost");
        String[] terms=cost.split(",",-1);
        if (terms.length!=4) throw new IOException("Supply four comma-separated coefficients");
        for (int i=0;i<terms.length;i++) {
            double value=number(terms[i],"cost coefficient");
            if (value<0 || (i==0 && value==0))
                throw new IOException("Use positive intensity and nonnegative variation, movement and center coefficients");
        }
        boolean refine=switch (FollowupSupport.required(opt,"refine")) {
            case "yes" -> true;
            case "no" -> false;
            default -> throw new IOException("Select yes or no for --refine");
        };
        return new Settings(seed,delta,cost,refine,FollowupSupport.integer(opt,"timeout",300,1,86400));
    }

    static List<Point> readTrack(Path path) throws IOException {
        var result=new ArrayList<Point>();
        try (var table=open(path,"frame","x","y")) {
            for (var row:table) {
                int frame=positive(field(row,"frame"),"frame");
                if (frame!=result.size()+1) throw new IOException("Use consecutive frames starting at 1. Check frame "+frame);
                double x=number(field(row,"x"),"x"),y=number(field(row,"y"),"y");
                if (x<0 || y<0) throw new IOException("Use nonnegative pixel coordinates at frame "+frame);
                result.add(new Point(x,y));
            }
        }
        if (result.size()<2) throw new IOException("Provide at least two tracked frames");
        return result;
    }

    private static void execute(String mode,Map<String,String> opt,Path dir,Map<String,Object> m,
                                List<String> warnings) throws Exception {
        Pin source=input(opt,"input");
        m.put("input_sha256",source.sha256());
        int ref=positive(opt.getOrDefault("reference-frame","1"),"reference frame");
        double scale=number(opt.getOrDefault("pixel-um","1"),"micrometers per pixel");
        if (!(scale>0)) throw new IOException("Use a positive --pixel-um");
        String units=opt.containsKey("pixel-um")?"um":"pixel";
        Path file=mode.equals("track")?track(opt,source,dir,m,warnings):source.path();
        var points=readTrack(file);
        if (ref>points.size()) throw new IOException("Reference frame exceeds trajectory length");
        m.put("reference_frame",ref);
        m.put("frames",points.size());
        m.put("units",units);
        if (units.equals("um")) m.put("pixel_um",scale);
        Point origin=points.get(ref-1),previous=points.get(0);
        try (var t=output(dir,"displacement.tsv","frame","x","y","dx","dy","distance","step","units")) {
            for (int i=0;i<points.size();i++) {
                Point p=points.get(i);
                double dx=(p.x-origin.x)*scale,dy=(p.y-origin.y)*scale;
                double distance=Math.hypot(dx,dy);
                double step=Math.hypot(p.x-previous.x,p.y-previous.y)*scale;
                if (!Double.isFinite(distance) || !Double.isFinite(step))
                    throw new IOException("Displacement overflows. Check coordinates and calibration");
                t.printRecord(i+1,p.x,p.y,dx,dy,distance,i==0?"NA":Double.toString(step),units);
                previous=p;
            }
        }
        source.check();
        warnings.add("Check the trajectory against the movie and confirm the reference frame. This reports planar displacement only. Force requires independent calibration.");
    }

    private static Path stage(Map<String,String> opt,String option,String expected,Path dir) throws IOException {
        Pin file=input(opt,option);
        if (!file.sha256().equals(expected))
            throw new IOException("Unexpected --"+option+" checksum. Use the pinned JAR listed in docs/literature/spot-tracker.md");
        Path copy=Files.copy(file.path(),dir.resolve(option+".jar"));
        file.check();
        if (!FollowupSupport.hash(copy).equals(expected)) throw new IOException("Runtime changed during copy");
        return copy;
    }

    private static Path track(Map<String,String> opt,Pin source,Path dir,Map<String,Object> m,
                              List<String> warnings) throws Exception {
        Settings s=settings(opt);
        Path work=Files.createDirectory(dir.resolve("runtime")).toAbsolutePath();
        stage(opt,"plugin",PLUGIN,work);
        stage(opt,"imagej",IJ,work);
        if (ModuleLayer.boot().findModule("jdk.compiler").isEmpty())
            throw new VariantScoreAnalysis.Unavailable("Run with a full JDK 17 or newer to launch the tracker");
        m.put("plugin_sha256",PLUGIN);
        m.put("imagej_sha256",IJ);
        m.put("plugin","EPFL SpotTracker2D classic, source intensity, one plane per time point");
        m.put("reference","Sage et al. IEEE Transactions on Image Processing 14, 1372-1383 (2005)");
        String java=Path.of(System.getProperty("java.home"),"bin",File.separatorChar=='\\'?"java.exe":"java").toString();
        Files.writeString(work.resolve("SpotRunner.java"),RUNNER);
        Path log=dir.resolve("tracker.log").toAbsolutePath();
        List<String> cmd=List.of(java,"-Djava.awt.headless=true","-Duser.home="+work,"-Djava.io.tmpdir="+work,
                "-cp","plugin.jar"+File.pathSeparator+"imagej.jar","--source","17","SpotRunner.java",
                source.path().toString(),s.seed(),Integer.toString(s.delta()),s.cost(),Boolean.toString(s.refine()));
        int rc=process(cmd,log,work,s.timeout());
        if (rc!=0) throw new IOException("SpotTracker2D failed. Check TIFF, seed, delta and JDK. "+diagnostic(log));
        warnings.add("Research use only. Cite Sage et al. (2005) for results based on SpotTracker2D. Do not redistribute the plugin.");
        if (s.seed().equals("auto")) warnings.add("Automatic selection can follow a brighter neighbor. Check seed.tsv or set --seed FRAME,X,Y.");
        if (s.refine()) warnings.add("Coordinates use the plugin's subpixel convention. A centered synthetic peak returned index + 0.5 in each axis.");
        Path result=Files.move(work.resolve("track.tsv"),dir.resolve("track.tsv"));
        Files.move(work.resolve("seed.tsv"),dir.resolve("seed.tsv"));
        FollowupSupport.removeTree(work);
        return result;
    }

    // Compile the thin API client in the child JVM so no plugin classes are packaged.
    private static final String RUNNER="""
            import ij.ImagePlus;
            import ij.io.Opener;
            import additionaluserinterface.WalkBar;
            import spottracker2d.*;
            import java.nio.file.*;
            import java.util.Arrays;
            class SpotRunner {
                public static void main(String[] args) throws Exception {
                    Path movie=Path.of(args[0]);
                    ImagePlus im=new Opener().openTiff(movie.getParent().toString(),movie.getFileName().toString());
                    if (im==null || im.getNChannels()!=1 || im.getStackSize()<2 ||
                        (im.getType()!=ImagePlus.GRAY8 && im.getType()!=ImagePlus.GRAY16) ||
                        (im.getNSlices()>1 && im.getNFrames()>1))
                        throw new IllegalArgumentException("Use a single-channel unsigned 8/16-bit TIFF time stack");
                    int n=im.getStackSize(),w=im.getWidth(),h=im.getHeight();
                    int delta=Integer.parseInt(args[2]);
                    if (delta>=Math.min(w,h)) throw new IllegalArgumentException("Use delta smaller than both image dimensions");
                    for (int i=1;i<=n;i++) {
                        var ip=im.getStack().getProcessor(i);
                        int first=ip.get(0);
                        boolean flat=true;
                        for (int j=1;j<ip.getPixelCount();j++) {
                            if (ip.get(j)!=first) { flat=false; break; }
                        }
                        if (flat) throw new IllegalArgumentException("Flat field at frame "+i+". Review this frame before tracking");
                    }
                    Handler handler=new Handler(im,1);
                    PointTrack seed=handler.startSource;
                    if (!args[1].equals("auto")) {
                        int[] a=Arrays.stream(args[1].split(",")).mapToInt(Integer::parseInt).toArray();
                        if (a[0]>n || a[1]>=w || a[2]>=h) throw new IllegalArgumentException("Seed outside the movie");
                        float intensity=im.getStack().getProcessor(a[0]).getf(a[1],a[2]);
                        seed=new PointTrack(a[1],a[2],0,a[0]-1,intensity);
                        handler.startSource=seed;
                        handler.nodes.clear();
                        handler.nodes.add(seed);
                    }
                    Files.writeString(Path.of("seed.tsv"),"frame\\tx\\ty\\tvalue\\n"+(seed.t+1)+"\\t"+seed.x+"\\t"+seed.y+"\\t"+seed.value+"\\n");
                    double[] c=Arrays.stream(args[3].split(",")).mapToDouble(Double::parseDouble).toArray();
                    var tracker=new Tracker(handler.volSource,handler,new WalkBar("Spot",false,false,false));
                    if (!tracker.run(seed,handler.nodes,delta,c[0],c[1],c[2],c[3],Boolean.parseBoolean(args[4])) ||
                        handler.xspot.length!=n || handler.yspot.length!=n)
                        throw new IllegalStateException("No complete trajectory. Check seed and search parameters");
                    try (var out=Files.newBufferedWriter(Path.of("track.tsv"))) {
                        out.write("frame\\tx\\ty\\n");
                        for (int i=0;i<n;i++) {
                            float x=handler.xspot[i],y=handler.yspot[i];
                            if (!(x>=0 && x<w && y>=0 && y<h)) throw new IllegalStateException("Invalid result at frame "+(i+1));
                            out.write((i+1)+"\\t"+(double)x+"\\t"+(double)y+"\\n");
                        }
                    }
                }
            }
            """;
}
