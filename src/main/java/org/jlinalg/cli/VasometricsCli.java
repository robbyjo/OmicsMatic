/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import javax.imageio.plugins.tiff.TIFFDirectory;
import javax.imageio.plugins.tiff.BaselineTIFFTagSet;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R016. Width from a calibrated cross-line, with the ImageJ macro's endpoint conventions. */
final class VasometricsCli {
    private VasometricsCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    vasometrics profiles --input profiles.tsv --pixel-width S --out NEW
                    vasometrics image --input image.tif --pixel-width S --out NEW
                      (--lines cross.tsv | --through path.tsv --length N --spacing S)
                      [--stack max|frames]
                    Use grayscale 8/16-bit TIFF, square pixels, one channel, top-left orientation.
                    Through-line columns x,y in pixels. Length in pixels. Spacing in calibrated units.
                    Cross-line columns line,x1,y1,x2,y2. Equal integer lengths. Endpoints are ordered.
                    Profiles columns frame,line,samples with comma-separated raw values in pixel order.
                    Inspect diameters.tsv and frames.tsv. Invalid lines are reported as NaN.
                    SKIP3 restore missing inputs. FAIL2 correct the geometry, scale or input table.
                    See docs/literature/vasometrics.md before interpreting output.""");
            return 0;
        }
        try {
            String operation=args[0];
            var allowed=switch (operation) {
                case "profiles" -> Set.of("input","pixel-width","out");
                case "image" -> Set.of("input","pixel-width","out","lines","through","length","spacing","stack");
                default -> throw new IOException("Select profiles or image");
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("vasometrics",operation,opts,out,err,
                    (d,m,w)->execute(operation,opts,d,m,w));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See vasometrics --help.");
            return 2;
        }
    }

    record Point(double x, double y) {}
    record Line(String name,Point from,Point to,int length) {}
    record Width(double raw,double threshold,int intersections,String status) {}
    private static final int MAX_LENGTH=1_000_000;

    /** Inclusive segment ends intentionally count two hits at an exact shared vertex. */
    private static double[] crossings(double[] series,double level) {
        double[] hits=new double[series.length];
        int n=0;
        for (int j=0;j+1<series.length;j++) {
            double slope=series[j+1]-series[j];
            if (slope==0) continue;
            double px=(level-(series[j]-slope*j))/slope;
            if (px>=j && px<=j+1) hits[n++]=px;
        }
        return Arrays.copyOf(hits,n);
    }

    static Width width(double[] values, double scale) throws IOException {
        if (values.length<4 || values.length>MAX_LENGTH+1) throw new IOException("Use 4 to 1000001 samples per line");
        double lo=Double.POSITIVE_INFINITY,hi=Double.NEGATIVE_INFINITY;
        for (double x:values) {
            if (!Double.isFinite(x)) throw new IOException("Non-finite intensity");
            lo=Math.min(x,lo);
            hi=Math.max(x,hi);
        }
        if (hi==lo) return new Width(Double.NaN,Double.NaN,0,"constant");
        if (!Double.isFinite(hi-lo)) throw new IOException("Intensity range overflows");
        // ImageJ normalizes the complete profile, then Array.slice excludes the last sample.
        int n=values.length-1;
        double[] signal=new double[n], delta=new double[n-1];
        double peak=0;
        for (int j=0;j<n;j++) {
            signal[j]=(values[j]-lo)/(hi-lo);
            peak=Math.max(peak,signal[j]);
            if (j>0) delta[j-1]=signal[j]-signal[j-1];
        }
        double[] edges=crossings(signal,peak/2);
        double left=0,right=n-1;
        double first=edges.length==0?Double.POSITIVE_INFINITY:edges[0];
        double last=edges.length==0?Double.NEGATIVE_INFINITY:edges[edges.length-1];
        for (double x:crossings(delta,0)) {
            if (x>left && x<first) left=x;
            if (x<right && x>last) right=x;
        }
        // ImageJ truncates fractional array subscripts. No offset is added to the new level.
        double level=(peak-Math.min(signal[(int)left],signal[(int)right]))/2;
        double[] hits=crossings(signal,level);
        if (level<0.2) return new Width(Double.NaN,level,hits.length,"low_threshold");
        if (hits.length<2) return new Width(Double.NaN,level,hits.length,"too_few_crossings");
        double value=(hits[hits.length-1]-hits[0])*scale;
        if (!Double.isFinite(value) || value==0 && hits[hits.length-1]>hits[0])
            throw new IOException("Diameter out of numeric range. Check pixel width");
        return new Width(value,level,hits.length,value==0?"zero":hits.length>2?"multiple_crossings":"ok");
    }

    private static double scale(Map<String,String> opts,String name) throws IOException {
        double v=number(FollowupSupport.required(opts,name),name);
        if (v<=0) throw new IOException("Use positive --"+name);
        return v;
    }

    private static double x(org.apache.commons.csv.CSVRecord row,String key) throws IOException {
        return number(field(row,key),key);
    }

    private static double distance(Point a,Point b) {
        return Math.hypot(a.x-b.x,a.y-b.y);
    }

    static List<Line> fixed(Path path) throws IOException {
        List<Line> lines=new ArrayList<>();
        Set<String> labels=new HashSet<>();
        try (var records=open(path,"line","x1","y1","x2","y2")) {
            for (var r:records) {
                String name=field(r,"line");
                if (!labels.add(name)) throw new IOException("Duplicate line "+name);
                Point from=new Point(x(r,"x1"),x(r,"y1")),to=new Point(x(r,"x2"),x(r,"y2"));
                double len=distance(from,to);
                int size=(int)Math.round(len);
                if (!Double.isFinite(len) || size<3 || size>MAX_LENGTH || Math.abs(len-size)>1e-6
                        || (!lines.isEmpty() && size!=lines.get(0).length))
                    throw new IOException("Use equal integer line lengths from 3 to "+MAX_LENGTH+" pixels");
                lines.add(new Line(name,from,to,size));
            }
        }
        if (lines.isEmpty()) throw new IOException("Supply cross-lines");
        return lines;
    }

    /** Intersect each new segment with a circle around the previous cross-line center. */
    static List<Line> place(List<Point> points,int length,double spacing) throws IOException {
        if (length<3 || length>MAX_LENGTH || !Double.isFinite(spacing) || spacing<=0)
            throw new IOException("Check line length (3 to 1000000 pixels) and positive spacing");
        if (points.size()<2) throw new IOException("Supply two or more through-line vertices");
        double total=0;
        for (int i=1;i<points.size();i++) {
            double len=distance(points.get(i-1),points.get(i));
            if (len==0) throw new IOException("Adjacent through-line vertices must differ");
            total+=len;
        }
        if (!Double.isFinite(total) || total/spacing>MAX_LENGTH)
            throw new IOException("Check through-line length and spacing");
        List<Line> lines=new ArrayList<>();
        if ((total%spacing)/2>distance(points.get(0),points.get(1)))
            throw new IOException("Initial offset exceeds first segment. Provide explicit --lines or reduce spacing");
        Point previous=null;
        for (int i=1;i<points.size();i++) {
            Point a=points.get(i-1),b=points.get(i);
            double size=distance(a,b);
            double ux=(b.x-a.x)/size,uy=(b.y-a.y)/size;
            double offset=(total%spacing)/2;
            if (previous!=null) {
                double dx=previous.x-a.x,dy=previous.y-a.y;
                double perpendicular=dx*uy-dy*ux;
                double sq=spacing*spacing-perpendicular*perpendicular;
                if (sq<0) continue;
                offset=dx*ux+dy*uy+Math.sqrt(sq);
            }
            // The original macro starts each oblique line at its larger x coordinate.
            double vx=Math.abs(uy),vy=uy==0?1:uy>0?-ux:ux;
            double half=length/2.0;
            for (;offset>=0 && offset<=size;offset+=spacing) {
                if (lines.size()>=MAX_LENGTH || offset+spacing==offset) throw new IOException("Increase spacing");
                double cx=a.x+offset*ux,cy=a.y+offset*uy;
                Point p=new Point(cx+vx*half,cy+vy*half),q=new Point(cx-vx*half,cy-vy*half);
                lines.add(new Line(Integer.toString(lines.size()+1),p,q,length));
                previous=new Point(cx,cy);
            }
        }
        if (lines.isEmpty()) throw new IOException("No cross-lines. Check through-line spacing");
        return lines;
    }

    private static void inside(Raster r,Point p) throws IOException {
        if (!(p.x>=0 && p.y>=0 && p.x<=r.getWidth()-1 && p.y<=r.getHeight()-1))
            throw new IOException("Out-of-image coordinate "+p+". Check geometry and line length");
    }

    static double[] sample(Raster r,Line line) throws IOException {
        inside(r,line.from);
        inside(r,line.to);
        double[] y=new double[line.length+1];
        double px=line.from.x,py=line.from.y;
        double dx=(line.to.x-px)/line.length,dy=(line.to.y-py)/line.length;
        for (int j=0;j<=line.length;j++,px+=dx,py+=dy) {
            int x0=Math.max((int)px,0),y0=Math.max((int)py,0);
            int x1=Math.min(x0+1,r.getWidth()-1),y1=Math.min(y0+1,r.getHeight()-1);
            double ax=Math.max(0,px-x0),ay=Math.max(0,py-y0);
            double a=r.getSample(x0,y0,0),b=r.getSample(x0,y1,0);
            a+=ax*(r.getSample(x1,y0,0)-a);
            b+=ax*(r.getSample(x1,y1,0)-b);
            y[j]=a+ay*(b-a);
        }
        return y;
    }

    private static final class Report implements AutoCloseable {
        final VariantScoreAnalysis.TableWriter diameters,frames;
        final double scale;
        final Map<String,Integer> cases=new TreeMap<>();
        final Set<String> labels=new LinkedHashSet<>();
        Set<String> expected;
        int frame,frameCount,valid,samples,total;
        double sum,squares;
        Report(Path dir,double scale) throws IOException {
            this.scale=scale;
            diameters=output(dir,"diameters.tsv","frame","line","diameter","raw_width","threshold","crossings","status");
            frames=output(dir,"frames.tsv","frame","lines","non_nan","mean","sd");
        }
        void add(int id,String name,double[] data) throws IOException {
            if (id<frame) throw new IOException("Place profiles in increasing frame order");
            if (id!=frame) {
                if (frame!=0) finish();
                frame=id;
            }
            if (!labels.add(name)) throw new IOException("Duplicate line "+name+" in frame "+id);
            if (samples>0 && samples!=data.length) throw new IOException("Use equal-length profiles");
            samples=data.length;
            Width w=width(data,scale);
            cases.merge(w.status,1,Integer::sum);
            total++;
            // The source omits NaN from the frame statistic but converts zero only for display.
            if (Double.isFinite(w.raw)) {
                valid++;
                sum+=w.raw;
                squares+=w.raw*w.raw;
            }
            diameters.printRecord(id,name,w.raw==0?Double.NaN:w.raw,w.raw,w.threshold,w.intersections,w.status);
        }
        void finish() throws IOException {
            if (labels.isEmpty()) throw new IOException("No profiles");
            if (expected==null) expected=Set.copyOf(labels);
            if (!expected.equals(labels)) throw new IOException("Every frame must contain the same line IDs");
            double variance=(valid*squares-sum*sum)/valid;
            if (valid>0 && !Double.isFinite(variance)) throw new IOException("Summary overflow. Check calibration");
            frames.printRecord(frame,labels.size(),valid,sum/valid,Math.sqrt(variance/(valid-1.0)));
            frameCount++;
            labels.clear();
            valid=0;
            sum=squares=0;
        }
        public void close() throws IOException {
            try { diameters.close(); } finally { frames.close(); }
        }
    }

    private static void profiles(Path file,Report report) throws IOException {
        try (var records=open(file,"frame","line","samples")) {
            for (var r:records) {
                String[] items=field(r,"samples").split(",",-1);
                double[] values=new double[items.length];
                for (int i=0;i<items.length;i++) values[i]=number(items[i],"samples");
                report.add(positive(field(r,"frame"),"frame"),field(r,"line"),values);
            }
        }
    }

    private static void image(Path file,List<Line> lines,String mode,Report report) throws IOException {
        if (!Set.of("max","frames").contains(mode)) throw new IOException("Choose max or frames");
        try (var stream=ImageIO.createImageInputStream(file.toFile())) {
            if (stream==null) throw new IOException("Cannot open TIFF");
            var readers=ImageIO.getImageReaders(stream);
            if (!readers.hasNext()) throw new IOException("Unreadable TIFF");
            var reader=readers.next();
            try {
                if (!reader.getFormatName().toLowerCase(Locale.ROOT).startsWith("tif"))
                    throw new IOException("Supply a grayscale TIFF file");
                reader.setInput(stream);
                int n=reader.getNumImages(true);
                if (n<1) throw new IOException("Empty TIFF");
                int w=reader.getWidth(0),h=reader.getHeight(0),bits=0;
                WritableRaster projection=null;
                for (int i=0;i<n;i++) {
                    var meta=TIFFDirectory.createFromMetadata(reader.getImageMetadata(i));
                    var tag=meta.getTIFFField(BaselineTIFFTagSet.TAG_ORIENTATION);
                    if (tag!=null && tag.getAsInt(0)!=1) throw new IOException("Use top-left orientation");
                    var photo=meta.getTIFFField(BaselineTIFFTagSet.TAG_PHOTOMETRIC_INTERPRETATION);
                    if (photo==null || photo.getAsInt(0)!=1)
                        throw new IOException("Use BlackIsZero grayscale images");
                    var image=reader.read(i);
                    Raster r=image.getRaster();
                    if (i==0) bits=r.getSampleModel().getSampleSize(0);
                    if (r.getNumBands()!=1 || r.getWidth()!=w || r.getHeight()!=h ||
                            bits!=r.getSampleModel().getSampleSize(0) ||
                            !(bits==8 && r.getDataBuffer().getDataType()==DataBuffer.TYPE_BYTE ||
                              bits==16 && r.getDataBuffer().getDataType()==DataBuffer.TYPE_USHORT))
                        throw new IOException("Supply equal size 8-bit or 16-bit unsigned grayscale pages");
                    if (mode.equals("frames")) {
                        for (Line line:lines) report.add(i+1,line.name,sample(r,line));
                    } else if (i==0) {
                        projection=image.getRaster();
                    } else {
                        for (int y=0;y<h;y++) for (int x=0;x<w;x++)
                            projection.setSample(x,y,0,Math.max(projection.getSample(x,y,0),r.getSample(x,y,0)));
                    }
                }
                if (projection!=null)
                    for (Line line:lines) report.add(1,line.name,sample(projection,line));
            } finally { reader.dispose(); }
        }
    }

    private static void execute(String op,Map<String,String> opt,Path dir,Map<String,Object> m,List<String> warnings)
            throws IOException {
        double calibration=scale(opt,"pixel-width");
        var source=input(opt,"input");
        m.put("input_sha256",source.sha256());
        m.put("pixel_width",calibration);
        try (Report report=new Report(dir,calibration)) {
            if (op.equals("profiles")) profiles(source.path(),report);
            else {
                boolean auto=opt.containsKey("through");
                if (opt.containsKey("lines")==auto || !auto && (opt.containsKey("length")||opt.containsKey("spacing")))
                    throw new IOException("Select --lines alone or --through with --length and --spacing");
                var grid=input(opt,auto?"through":"lines");
                m.put("geometry_sha256",grid.sha256());
                List<Line> lines;
                if (auto) {
                    List<Point> points=new ArrayList<>();
                    try (var records=open(grid.path(),"x","y")) {
                        for (var r:records) points.add(new Point(x(r,"x"),x(r,"y")));
                    }
                    int length=positive(FollowupSupport.required(opt,"length"),"length");
                    lines=place(points,length,scale(opt,"spacing")/calibration);
                    warnings.add("Verify placement in crosslines.tsv. Axis-aligned segments use vector normals. Check directions before comparing endpoints.");
                } else lines=fixed(grid.path());
                grid.check();
                try (var out=output(dir,"crosslines.tsv","line","x1","y1","x2","y2")) {
                    for (var line:lines)
                        out.printRecord(line.name,line.from.x,line.from.y,line.to.x,line.to.y);
                }
                String mode=opt.getOrDefault("stack","max");
                m.put("stack",mode);
                image(source.path(),lines,mode,report);
                warnings.add("Check square-pixel calibration and page interpretation. Using "+mode+" for this TIFF.");
            }
            source.check();
            report.finish();
            m.put("frame_count",report.frameCount);
            m.put("sample_count_per_line",report.samples);
            m.put("status_counts",report.cases);
            int flagged=report.total-report.cases.getOrDefault("ok",0);
            if (flagged>0) warnings.add("Inspect "+flagged+" flagged profiles in diameters.tsv. Multiple crossings span outer edges. NaN is excluded and raw zero is included in the frame mean.");
            warnings.add("The final sample contributes to normalization only. Undefined statistics are NaN. Check frame counts before interpreting widths.");
        }
    }
}
