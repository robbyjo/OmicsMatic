/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import javax.imageio.plugins.tiff.TIFFDirectory;
import javax.imageio.stream.FileImageInputStream;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R007. Offline inspection of paired, registered nanowell fluorescence images. */
final class NanowellCli {
    private NanowellCli() {}
    private static final String HELP = """
            nanowell measure --green FILE --red FILE --wells TSV --out NEW
              [--profile template|absolute] [--green-threshold N --red-threshold N]
              [--min-area 150 --max-area 1500 --max-aspect 1.5 --min-extent 0.6 --min-distance 20]
              [--review TSV]
            Use registered single-plane grayscale PNG or TIFF channels of equal depth and size.
            Template uses published 16-bit workbook parameters. Absolute requires both raw cutoffs.
            Wells TSV: well_id x y width height (zero-based rectangles, tab-separated).
            Review TSV: well_id live dead other (integer counts). Inspect overlay.png and objects.tsv.
            These are provisional image calls. No instrument control. See docs/literature/nanowell.md.
            SKIP3 restore inputs. FAIL2 check images, thresholds and well geometry.""";
    private static final String TEMPLATE = "shahcompbio/smartchipapp@cb2fc7b54c427e0570e2b86a9d8b357d25ae7932";
    private static final String[] WELLS = {"well_id","x","y","width","height"};
    private static final String[] REVIEWS = {"well_id","live","dead","other"};

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("measure")) throw new IOException("Choose measure");
            var o=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("green","red","wells",
                    "out","profile","green-threshold","red-threshold","min-area","max-area","max-aspect",
                    "min-extent","min-distance","review"));
            return VariantScoreAnalysis.execute("nanowell","measure",o,out,err,
                    (dir,m,w) -> analyze(o,dir,m,w));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See nanowell --help.");
            return 2;
        }
    }

    private record Plane(Raster pixels,int bits) {
        int width() { return pixels.getWidth(); }
        int height() { return pixels.getHeight(); }
        int get(int x,int y) { return pixels.getSample(x,y,0); }
    }

    // ImageIO can invert WhiteIsZero as it decodes. Check the source encoding before measuring raw intensity.
    private static int tiffTag(TIFFDirectory tags,int key,int fallback) {
        var field=tags.getTIFFField(key);
        return field==null?fallback:field.getCount()==1?field.getAsInt(0):-1;
    }

    private static int tiffDepth(TIFFDirectory tags) throws IOException {
        int bits=tiffTag(tags,258,1);
        if ((bits!=8 && bits!=16) || tiffTag(tags,262,-1)!=1 || tiffTag(tags,274,1)!=1
                || tiffTag(tags,277,1)!=1 || tiffTag(tags,339,1)!=1 || tags.containsTIFFField(338))
            throw new IOException("Use top-left BlackIsZero TIFF channels with one unsigned 8- or 16-bit sample per pixel");
        return bits;
    }

    private static Plane image(Pin f) throws IOException {
        try (var stream = new FileImageInputStream(f.path().toFile())) {
            var readers = ImageIO.getImageReaders(stream);
            if (!readers.hasNext()) throw new IOException("Supply a readable grayscale PNG or TIFF");
            var r = readers.next();
            try {
                r.setInput(stream);
                long n=(long)r.getWidth(0)*r.getHeight(0);
                if (!Set.of("png","tif","tiff").contains(r.getFormatName().toLowerCase(Locale.ROOT))
                        || r.getNumImages(true)!=1 || n>32_000_000)
                    throw new IOException("Export single-plane PNG or TIFF channels of at most 32 million pixels");
                int sourceDepth=r.getFormatName().equalsIgnoreCase("png") ? 0
                        : tiffDepth(TIFFDirectory.createFromMetadata(r.getImageMetadata(0)));
                BufferedImage img=r.read(0);
                Raster ras=img.getRaster();
                int bits=ras.getSampleModel().getSampleSize(0);
                int type=ras.getDataBuffer().getDataType();
                if ((sourceDepth!=0 && sourceDepth!=bits) || ras.getNumBands()!=1 || img.getColorModel() instanceof IndexColorModel
                        || !(bits==8 && type==DataBuffer.TYPE_BYTE || bits==16 && type==DataBuffer.TYPE_USHORT))
                    throw new IOException("Use unsigned 8- or 16-bit grayscale channels, without palette or alpha");
                f.check();
                return new Plane(ras,bits);
            } finally {
                r.dispose();
            }
        }
    }

    private record Well(String id,int x,int y,int w,int h) {}
    private record Counts(int live,int dead,int other) {
        String occupancy() {
            if (other>0) return "unresolved";
            long total=(long)live+dead;
            return total==0?"empty":total==1?"single":total==2?"doublet":"multiplet";
        }
        String state() {
            if (other>0) return "unresolved";
            if (live>0 && dead>0) return "mixed";
            return live>0?"live":dead>0?"dead":"none";
        }
        String fields() { return live+"\t"+dead+"\t"+other+"\t"+occupancy()+"\t"+state(); }
    }
    private static int nonnegative(CSVRecord r,String name) throws IOException {
        String v=field(r,name);
        return v.equals("0")?0:positive(v,name);
    }
    private static String id(CSVRecord row) throws IOException {
        String value=field(row,"well_id");
        if (!value.matches("[A-Za-z0-9_][A-Za-z0-9_.:-]*") || value.equalsIgnoreCase("NA"))
            throw new IOException("Check well_id at row "+row.getRecordNumber());
        return value;
    }

    private static Map<String,Well> wells(Pin file,int width,int height) throws IOException {
        Map<String,Well> result=new LinkedHashMap<>();
        BitSet used=new BitSet(width*height);
        try (var table=open(file.path(),WELLS)) {
            for (var row:table) {
                Well w=new Well(id(row),nonnegative(row,"x"),nonnegative(row,"y"),
                        positive(field(row,"width"),"width"),positive(field(row,"height"),"height"));
                if (result.putIfAbsent(w.id,w)!=null) throw new IOException("Duplicate well_id "+w.id);
                if (w.x>width-w.w || w.y>height-w.h || (long)w.w*w.h>4_000_000)
                    throw new IOException("Check bounds or reduce well "+w.id+" to at most four million pixels");
                for (int y=w.y;y<w.y+w.h;y++) {
                    int start=y*width+w.x, end=start+w.w;
                    int hit=used.nextSetBit(start);
                    if (hit>=0 && hit<end) throw new IOException("Overlapping rectangle at "+w.id);
                    used.set(start,end);
                }
            }
        }
        file.check();
        if (result.isEmpty()) throw new IOException("Supply at least one well");
        return result;
    }

    private static Map<String,Counts> reviews(Pin file,Map<String,Well> wells) throws IOException {
        var result=new HashMap<String,Counts>();
        try (var table=open(file.path(),REVIEWS)) {
            for (var row:table) {
                String key=id(row);
                var value=new Counts(nonnegative(row,"live"),nonnegative(row,"dead"),nonnegative(row,"other"));
                if (!wells.containsKey(key) || result.putIfAbsent(key,value)!=null)
                    throw new IOException("Unknown or repeated review well "+key);
            }
        }
        file.check();
        if (result.isEmpty()) throw new IOException("Omit --review if there are no reviewed counts");
        return result;
    }

    private record Settings(int green,int red,int min,int max,double aspect,double extent,double distance) {
        static Settings parse(Map<String,String> o,int bits) throws IOException {
            int green=0,red=0;
            switch (o.getOrDefault("profile","template")) {
                case "template" -> {
                    if (bits!=16 || o.containsKey("green-threshold") || o.containsKey("red-threshold"))
                        throw new IOException("Template requires 16-bit channels. For raw cutoffs use --profile absolute");
                }
                case "absolute" -> {
                    green=positive(FollowupSupport.required(o,"green-threshold"),"green-threshold");
                    red=positive(FollowupSupport.required(o,"red-threshold"),"red-threshold");
                    if (green>=(1<<bits) || red>=(1<<bits)) throw new IOException("Cutoffs exceed the channel depth");
                }
                default -> throw new IOException("Choose --profile template or absolute");
            }
            int min=FollowupSupport.integer(o,"min-area",150,1,4_000_000);
            int max=FollowupSupport.integer(o,"max-area",1500,min,4_000_000);
            double aspect=FollowupSupport.number(o,"max-aspect",1.5);
            double extent=FollowupSupport.number(o,"min-extent",0.6);
            double distance=FollowupSupport.number(o,"min-distance",20);
            if (!(aspect>=1 && Double.isFinite(aspect) && extent>=0 && extent<=1
                    && distance>=0 && Double.isFinite(distance)) || max<min)
                throw new IOException("Check area range, aspect >= 1, extent 0..1 and nonnegative centroid distance");
            return new Settings(green,red,min,max,aspect,extent,distance);
        }
    }

    private record Cut(int min,int max,int threshold) {
        static Cut compute(Plane image,Well w,int absolute,boolean green) {
            int min=Integer.MAX_VALUE,max=0;
            for (int y=w.y;y<w.y+w.h;y++) for (int x=w.x;x<w.x+w.w;x++) {
                int v=image.get(x,y);
                min=Math.min(min,v);
                max=Math.max(max,v);
            }
            if (absolute>0) return new Cut(min,max,absolute);
            int range=max-min;
            int threshold=range<(green?1024:128) ? -1 : min+Math.max(green?48:24,(range+1)/2);
            return new Cut(min,max,threshold);
        }
        String fields() { return min+"\t"+max+"\t"+(threshold<0?"NA":threshold); }
        int display(int intensity) { return max==min?0:(intensity-min)*255/(max-min); }
    }

    private record Spot(boolean green,int area,int left,int top,int width,int height,double x,double y,
                        double mean,int peak,double aspect,double extent,String reason) {}
    private static final class Group {
        int green,red;
        boolean irregular,overlap;
        String call() {
            if (irregular || green>1 || red>1) return "other";
            return red>0?"dead":"live";
        }
    }

    private static final class Field {
        final Well well;
        final Settings settings;
        final int[] queue,g,r;
        final List<Spot> spots=new ArrayList<>();
        final Set<String> flags=new LinkedHashSet<>();
        int tiny;
        int[] parents;

        Field(Well w,Settings s) {
            well=w;
            settings=s;
            g=new int[w.w*w.h];
            r=new int[g.length];
            queue=new int[g.length];
        }

        // Eight-connected components are found independently, preserving native channel intensities.
        void find(Plane plane,Cut cut,boolean green) throws IOException {
            if (cut.threshold<0) {
                flags.add(green?"green_low_range":"red_low_range");
                return;
            }
            int[] labels=green?g:r;
            int width=well.w,height=well.h;
            for (int i=0;i<labels.length;i++)
                if (plane.get(well.x+i%width,well.y+i/width)>=cut.threshold) labels[i]=-1;
            for (int i=0;i<labels.length;i++) if (labels[i]==-1) {
                int n=1,peak=0,left=width,right=0,top=height,bottom=0;
                long sum=0,sx=0,sy=0;
                queue[0]=i;
                labels[i]=0;
                for (int j=0;j<n;j++) {
                    int k=queue[j], x=k%width, y=k/width;
                    int value=plane.get(well.x+x,well.y+y);
                    peak=Math.max(peak,value);
                    sum+=value;
                    sx+=x;
                    sy+=y;
                    left=Math.min(left,x);
                    right=Math.max(right,x);
                    top=Math.min(top,y);
                    bottom=Math.max(bottom,y);
                    for (int yy=Math.max(y-1,0);yy<=Math.min(y+1,height-1);yy++)
                        for (int xx=Math.max(x-1,0);xx<=Math.min(x+1,width-1);xx++) {
                            int p=yy*width+xx;
                            if (labels[p]==-1) {
                                queue[n++]=p;
                                labels[p]=0;
                            }
                        }
                }
                if (n<settings.min) {
                    tiny++;
                    continue;
                }
                if (spots.size()==4096)
                    throw new IOException("Too many components in "+well.id+". Review noise, area and intensity cutoffs");
                int w=right-left+1,h=bottom-top+1;
                double aspect=(double)Math.max(w,h)/Math.min(w,h), extent=(double)n/(w*h);
                var reasons=new ArrayList<String>();
                if (left==0 || right==width-1 || top==0 || bottom==height-1) reasons.add("clipped");
                if (n>settings.max) reasons.add("large");
                if (aspect>settings.aspect) reasons.add("elongated");
                if (extent<settings.extent) reasons.add("sparse");
                flags.addAll(reasons);
                spots.add(new Spot(green,n,well.x+left,well.y+top,w,h,well.x+(double)sx/n,well.y+(double)sy/n,
                        (double)sum/n,peak,aspect,extent,String.join(",",reasons)));
                for (int k=0;k<n;k++) labels[queue[k]]=spots.size();
            }
        }

        int root(int i) {
            while (i!=parents[i]) {
                parents[i]=parents[parents[i]];
                i=parents[i];
            }
            return i;
        }

        void join(int a,int b) {
            int i=root(a),j=root(b);
            parents[Math.max(i,j)]=Math.min(i,j);
        }

        // Coincident markers describe one candidate. Nearby but non-overlapping signals require review.
        Map<Integer,Group> groups() {
            parents=new int[spots.size()+1];
            for (int i=1;i<parents.length;i++) parents[i]=i;
            var overlapping=new BitSet();
            for (int i=0;i<g.length;i++) if (g[i]>0 && r[i]>0) {
                join(g[i],r[i]);
                overlapping.set(g[i]);
            }
            var nearby=new BitSet();
            if (settings.distance>0) {
                var byX=new ArrayList<Integer>();
                for (int i=1;i<parents.length;i++) byX.add(i);
                byX.sort(Comparator.comparingDouble(i -> spots.get(i-1).x));
                for (int i=0;i<byX.size();i++) {
                    int a=byX.get(i);
                    var s=spots.get(a-1);
                    for (int j=i+1;j<byX.size();j++) {
                        int b=byX.get(j);
                        var t=spots.get(b-1);
                        if (t.x-s.x>=settings.distance) break;
                        if (root(a)!=root(b) && Math.hypot(t.x-s.x,t.y-s.y)<settings.distance) {
                            join(a,b);
                            nearby.set(a);
                            flags.add("nearby");
                        }
                    }
                }
            }
            var groups=new TreeMap<Integer,Group>();
            for (int i=1;i<parents.length;i++) {
                Spot s=spots.get(i-1);
                Group group=groups.computeIfAbsent(root(i),k -> new Group());
                if (s.green) group.green++;
                else group.red++;
                group.overlap |= overlapping.get(i);
                group.irregular |= nearby.get(i) || !s.reason.isEmpty();
            }
            for (Group group:groups.values()) {
                if (group.green>1 || group.red>1) flags.add("multiple_signals");
                if (group.overlap && group.green==1 && group.red==1) flags.add("dual_positive");
            }
            return groups;
        }

        Counts process(Plane green,Plane red,BufferedImage overlay,Writer objects,Writer results,Counts review)
                throws IOException {
            Cut gc=Cut.compute(green,well,settings.green,true);
            Cut rc=Cut.compute(red,well,settings.red,false);
            find(green,gc,true);
            find(red,rc,false);
            Map<Integer,Group> grouped=groups();
            int live=0,dead=0,other=0;
            for (Group group:grouped.values()) {
                switch (group.call()) {
                    case "live" -> live++;
                    case "dead" -> dead++;
                    default -> other++;
                }
            }
            var automatic=new Counts(live,dead,other);
            var chosen=review==null?automatic:review;
            results.write(well.id+"\t"+well.x+"\t"+well.y+"\t"+well.w+"\t"+well.h+"\t"+gc.fields()+"\t"
                    +rc.fields()+"\t"+tiny+"\t"+automatic.fields()+"\t"+chosen.fields()+"\t"+(review==null?0:1)
                    +"\t"+(flags.isEmpty()?".":String.join(",",flags))+"\n");
            for (int i=1;i<parents.length;i++) {
                Spot s=spots.get(i-1);
                int key=root(i);
                objects.write(well.id+"\t"+i+"\t"+key+"\t"+(s.green?"green":"red")+"\t"+s.area+"\t"
                        +s.left+"\t"+s.top+"\t"+s.width+"\t"+s.height+"\t"+s.x+"\t"+s.y+"\t"+s.mean+"\t"
                        +s.peak+"\t"+s.aspect+"\t"+s.extent+"\t"+(s.reason.isEmpty()?".":s.reason)+"\t"
                        +grouped.get(key).call()+"\n");
            }
            for (int i=0;i<g.length;i++) {
                int x=i%well.w,y=i/well.w,u=x+well.x,v=y+well.y;
                int color;
                int label=g[i]>0?g[i]:r[i];
                if (label>0) color=switch (grouped.get(root(label)).call()) {
                    case "live" -> 0x00ff70;
                    case "dead" -> g[i]>0 && r[i]>0?0xff40e0:0xff3030;
                    default -> 0xffc020;
                };
                else if (x==0 || y==0 || x==well.w-1 || y==well.h-1) color=review==null?0x5070bf:0x20e0ff;
                else color=((rc.display(red.get(u,v))/2)<<16)|((gc.display(green.get(u,v))/2)<<8);
                overlay.setRGB(u,v,color);
            }
            return chosen;
        }
    }

    private static void analyze(Map<String,String> o,Path dir,Map<String,Object> m,List<String> warnings) throws Exception {
        Pin gp=input(o,"green"), rp=input(o,"red"), wp=input(o,"wells");
        if (Files.isSameFile(gp.path(),rp.path())) throw new IOException("Supply distinct registered channel files");
        Plane green=image(gp), red=image(rp);
        if (green.width()!=red.width() || green.height()!=red.height() || green.bits!=red.bits)
            throw new IOException("Use registered channels of identical dimensions and bit depth");
        Settings s=Settings.parse(o,green.bits);
        Map<String,Well> wells=wells(wp,green.width(),green.height());
        Map<String,Counts> reviews=Map.of();
        if (o.containsKey("review")) {
            Pin review=input(o,"review");
            reviews=reviews(review,wells);
            m.put("review_sha256",review.sha256());
        }
        var overlay=new BufferedImage(green.width(),green.height(),BufferedImage.TYPE_INT_RGB);
        var totals=new LinkedHashMap<String,Integer>();
        for (String k:List.of("empty","single","doublet","multiplet","unresolved")) totals.put(k,0);
        int silent=0;
        try (var objects=Files.newBufferedWriter(dir.resolve("objects.tsv"));
             var results=Files.newBufferedWriter(dir.resolve("wells.tsv"))) {
            objects.write("well_id\tobject_id\tgroup_id\tchannel\tarea_px\tx\ty\twidth\theight\tcentroid_x\tcentroid_y"
                    +"\tmean\tpeak\taspect\textent\tshape_flags\tauto_group_state\n");
            results.write("well_id\tx\ty\twidth\theight\tgreen_min\tgreen_max\tgreen_threshold\tred_min\tred_max"
                    +"\tred_threshold\tbelow_area\tauto_live\tauto_dead\tauto_other\tauto_occupancy\tauto_state"
                    +"\tlive\tdead\tother\toccupancy\tstate\treviewed\tflags\n");
            for (Well well:wells.values()) {
                Field f=new Field(well,s);
                Counts counts=f.process(green,red,overlay,objects,results,reviews.get(well.id));
                totals.merge(counts.occupancy(),1,Integer::sum);
                if (f.flags.contains("green_low_range") && f.flags.contains("red_low_range")) silent++;
            }
        }
        if (!ImageIO.write(overlay,"PNG",dir.resolve("overlay.png").toFile())) throw new IOException("PNG writer unavailable");
        try (var summary=Files.newBufferedWriter(dir.resolve("summary.tsv"))) {
            summary.write("occupancy\twells\n");
            for (var entry:totals.entrySet()) summary.write(entry.getKey()+"\t"+entry.getValue()+"\n");
        }
        m.put("green_sha256",gp.sha256());
        m.put("red_sha256",rp.sha256());
        m.put("wells_sha256",wp.sha256());
        m.put("parameter_source",TEMPLATE);
        m.put("profile",o.getOrDefault("profile","template"));
        m.put("resolved_settings",s.toString());
        m.put("bits",green.bits);
        m.put("wells",wells.size());
        m.put("reviewed",reviews.size());
        warnings.add("Provisional fluorescence calls. Check channel registration, thresholds, overlay.png and objects.tsv. "
                +"Use --review in a new output directory to record corrections. This independent method has not been validated against SmartChipApp.");
        if (silent>0) warnings.add(silent+" wells below both intensity range cutoffs. Verify that apparent empty wells are interpretable.");
        if (totals.get("unresolved")>0) warnings.add(totals.get("unresolved")+" wells have unresolved objects. Review flagged groups before interpreting occupancy.");
    }
}
