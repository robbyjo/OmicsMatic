/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import javax.imageio.ImageIO;
import javax.imageio.plugins.tiff.TIFFDirectory;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R045. Independent DAPI segmentation and XY assignment on calibrated 2D label masks. */
final class XeniumNucleiCli {
    private XeniumNucleiCli() {}

    private static final String HELP="""
            xenium-nuclei resegment --input DAPI.tif --transcripts points.tsv[.gz] --out NEW
              [--threshold auto|N --split true|false --min-area-um2 0 --dapi-filter 100]
            xenium-nuclei count --input nucleus-labels.tif --transcripts points.tsv[.gz] --out NEW
            Both commands accept --pixel-um 0.2125 --origin-um 0,0 --expansion-um 15 --features panel.tsv
              Counts use QV >= 20. The nuclear mask always has zero expansion. Set --expansion-um 0
              for identical nuclear and cell masks. The 15 um cell setting follows R045.
              Supply transcript_id, feature_name, x_location, y_location and qv. Coordinates in um.
              Native 2D segmentation differs from Xenium Ranger's trained model.
              SKIP3 missing inputs. FAIL2 invalid data. See docs/literature/xenium-nuclei.md.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean segment=args[0].equals("resegment");
            if (!segment && !args[0].equals("count")) throw new IllegalArgumentException("Choose resegment or count");
            Set<String> keys=new HashSet<>(List.of("input","transcripts","pixel-um","origin-um","expansion-um","features","out"));
            if (segment) keys.addAll(List.of("threshold","split","min-area-um2","dapi-filter"));
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("xenium-nuclei",args[0],opt,out,err,
                    (dir,m,w)->execute(segment,opt,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See xenium-nuclei --help.");
            return 2;
        }
    }

    record Image(int w,int h,int pages,int[] pixels) {}
    record Calibration(double x,double y,double pixel) {
        int index(double location,double origin,int size) {
            BigDecimal position=BigDecimal.valueOf(location).subtract(BigDecimal.valueOf(origin))
                    .divide(BigDecimal.valueOf(pixel),0,RoundingMode.FLOOR);
            return position.signum()<0 || position.compareTo(BigDecimal.valueOf(size))>=0 ? -1 : position.intValue();
        }
    }

    private static void execute(boolean segment,Map<String,String> opt,Path dir,Map<String,Object> m,
                                List<String> warnings) throws Exception {
        Pin image=input(opt,"input");
        Image data=read(image.path(),segment);
        Pin table=input(opt,"transcripts");
        String[] origins=opt.getOrDefault("origin-um","0,0").split(",",-1);
        if (origins.length!=2) throw new IOException("Specify --origin-um X,Y");
        double pixel=FollowupSupport.number(opt,"pixel-um",0.2125);
        double expansion=FollowupSupport.number(opt,"expansion-um",15);
        if (!(pixel*pixel>0) || pixel<=0 || !Double.isFinite(pixel*pixel*data.pixels.length)
                || expansion<0 || expansion>100)
            throw new IOException("Use positive finite pixel size and expansion in [0,100] um");
        var cal=new Calibration(number(origins[0],"origin X"),number(origins[1],"origin Y"),pixel);
        m.put("image_xy",List.of(data.w,data.h));
        m.put("image_pages",data.pages);
        m.put("origin_xy_um",List.of(cal.x,cal.y));
        m.put("pixel_um",pixel);
        m.put("expansion_um",expansion);
        m.put("nuclear_expansion_um",0);
        m.put("minimum_qv",20);
        m.put("transcripts_sha256",table.sha256());
        int[] nuclei;
        if (segment) {
            String param=opt.getOrDefault("threshold","auto");
            double t=param.equals("auto") ? otsu(data.pixels) : number(param,"threshold");
            double filter=FollowupSupport.number(opt,"dapi-filter",100);
            double area=FollowupSupport.number(opt,"min-area-um2",0);
            boolean split=FollowupSupport.bool(opt,"split",true);
            if (filter<0 || area<0 || t<0 || t>65535)
                throw new IOException("Use nonnegative filter and area with a threshold between 0 and 65535");
            m.put("threshold_strictly_above",t);
            m.put("dapi_filter",filter);
            m.put("min_area_um2",area);
            m.put("split_touching",split);
            nuclei=segment(data,t,split);
            filter(nuclei,data.pixels,filter,area,pixel,m);
            warnings.add("Independent 2D DAPI segmentation. Inspect nuclei.tif before interpretation. "
                    + "The default 100 intensity filter assumes photoelectron units. This is not the Xenium neural model.");
        } else {
            nuclei=data.pixels;
            m.put("segmentation","supplied nucleus labels");
        }
        if (!opt.containsKey("pixel-um")) warnings.add("Assumed full-resolution square 0.2125 um pixels. Verify the image scale.");
        if (!opt.containsKey("expansion-um")) warnings.add("Used R045's 15 um cell expansion. Xenium Ranger v2.0's "
                + "free expansion default is 5 um. The nuclear matrix uses zero expansion.");
        int[] cells=nuclei.clone();
        long added=expansion==0 ? 0 : CellposeLabelExpansion.expand(cells,data.w,data.h,expansion/pixel);
        m.put("pixels_added",added);
        save(dir.resolve("nuclei.tif"),nuclei,data.w,data.h);
        save(dir.resolve("cells.tif"),cells,data.w,data.h);
        Pin panel=opt.containsKey("features") ? input(opt,"features") : null;
        if (panel!=null) m.put("features_sha256",panel.sha256());
        count(dir,table.path(),panel==null ? null : panel.path(),data,cal,nuclei,cells,m,warnings);
        image.check();
        table.check();
        if (panel!=null) panel.check();
    }

    private static final Pattern EXTRA_AXES=Pattern.compile("(?m)(?:Size[CT]\\s*=\\s*[\"']|^(?:channels|frames)=)(\\d+)");
    private static int tag(TIFFDirectory d,int n,int fallback) {
        return d.containsTIFFField(n) ? d.getTIFFField(n).getAsInt(0) : fallback;
    }

    private static Image read(Path path,boolean dapi) throws IOException {
        try (var stream=ImageIO.createImageInputStream(path.toFile())) {
            if (stream==null) throw new IOException("Cannot open TIFF");
            var readers=ImageIO.getImageReaders(stream);
            if (!readers.hasNext()) throw new IOException("Supply an uncompressed or losslessly encoded grayscale TIFF");
            var r=readers.next();
            try {
                if (!r.getFormatName().toLowerCase(Locale.ROOT).startsWith("tif")) throw new IOException("Expected TIFF");
                r.setInput(stream);
                int n=r.getNumImages(true), w=r.getWidth(0), h=r.getHeight(0);
                if (!dapi && n!=1) throw new IOException("Use one plane of nonnegative nucleus labels");
                if ((long)w*h>Math.min(Integer.MAX_VALUE-8,Runtime.getRuntime().maxMemory()/96))
                    throw new IOException("Image exceeds the Java working memory estimate. Increase -Xmx or select a calibrated image region");
                int[] pixels=null;
                int firstBits=0;
                for (int k=0;k<n;k++) {
                    var tags=TIFFDirectory.createFromMetadata(r.getImageMetadata(k));
                    int bits=tag(tags,258,1);
                    if (k==0) firstBits=bits;
                    if ((bits!=8 && bits!=16 && (dapi || bits!=32)) || bits!=firstBits
                            || tag(tags,262,0)!=1 || tag(tags,277,1)!=1 || tag(tags,274,1)!=1
                            || tag(tags,339,1)!=1 || r.getWidth(k)!=w || r.getHeight(k)!=h
                            || (tag(tags,254,0)&5)!=0 || tags.containsTIFFField(330))
                        throw new IOException("Use a single-resolution top-left unsigned grayscale TIFF. DAPI accepts 8/16 bits and labels also accept 32 bits");
                    if (tags.containsTIFFField(270)) {
                        var axes=EXTRA_AXES.matcher(tags.getTIFFField(270).getAsString(0));
                        while (axes.find()) if (Long.parseLong(axes.group(1))>1)
                            throw new IOException("Separate time points and channels before analysis");
                    }
                    var raster=r.read(k).getRaster();
                    if (raster.getNumBands()!=1) throw new IOException("Expected grayscale image");
                    int[] values=raster.getSamples(0,0,w,h,0,(int[])null);
                    if (bits==32) for (int v : values) if (v<0)
                        throw new IOException("Label exceeds the supported positive signed integer range");
                    if (pixels==null) pixels=values;
                    else for (int i=0;i<values.length;i++) pixels[i]=Math.max(pixels[i],values[i]);
                }
                return new Image(w,h,n,pixels);
            } finally { r.dispose(); }
        }
    }

    private static void save(Path file,int[] labels,int w,int h) throws IOException {
        var layout=ImarisImageTiff.Layout.forImage(w,h,1,4);
        try (var out=new BufferedOutputStream(Files.newOutputStream(file))) {
            ImarisImageTiff.directories(out,layout,w,h,1,32,false);
            ByteBuffer buffer=ByteBuffer.allocate(65536).order(ByteOrder.LITTLE_ENDIAN);
            for (int value : labels) {
                if (!buffer.hasRemaining()) { out.write(buffer.array()); buffer.clear(); }
                buffer.putInt(value);
            }
            out.write(buffer.array(),0,buffer.position());
            if (layout.planeStride()>layout.planeBytes()) out.write(new byte[(int)(layout.planeStride()-layout.planeBytes())]);
        }
    }

    static int otsu(int[] values) {
        int[] hist=new int[65536];
        long sum=0,count=0,left=0;
        int best=0;
        for (int v : values) { hist[v]++; sum+=v; best=v; }
        double high=-1;
        for (int i=0;i<hist.length;i++) {
            count+=hist[i]; left+=(long)i*hist[i];
            if (count==0 || count==values.length) continue;
            double delta=(double)left/count-(double)(sum-left)/(values.length-count);
            double score=delta*delta*count*(values.length-count);
            if (score>high) { high=score; best=i; }
        }
        return best;
    }

    private record Front(int index,double level,int order) {}

    // Convert nearest-background indices to squared distances. Outside the crop is background.
    static double[] distances(Image data,double threshold) {
        int w=data.w,h=data.h;
        int[] background=new int[data.pixels.length];
        for (int i=0;i<background.length;i++) if (data.pixels[i]<=threshold) background[i]=i+1;
        CellposeLabelExpansion.expand(background,w,h,Double.POSITIVE_INFINITY);
        double[] distance=new double[background.length];
        for (int i=0;i<background.length;i++) {
            int x=i%w,y=i/w;
            double edge=Math.min(Math.min(x+1,w-x),Math.min(y+1,h-y));
            distance[i]=edge*edge;
            if (background[i]==0) continue;
            int nearest=background[i]-1;
            double dx=x-nearest%w,dy=y-nearest/w;
            distance[i]=Math.min(distance[i],dx*dx+dy*dy);
        }
        return distance;
    }

    // Use 8-connected regional maxima, including whole flat maxima, as watershed markers.
    static int[] segment(Image data,double threshold,boolean split) {
        int w=data.w,h=data.h,n=data.pixels.length;
        double[] level=split ? distances(data,threshold) : new double[n];
        if (!split) for (int i=0;i<n;i++) if (data.pixels[i]>threshold) level[i]=1;
        int[] labels=new int[n],queue=new int[n];
        boolean[] visited=new boolean[n];
        var fronts=new PriorityQueue<Front>(Comparator.comparingDouble(Front::level).reversed().thenComparingInt(Front::order));
        int next=0,clock=0;
        for (int seed=0;seed<n;seed++) {
            if (visited[seed] || level[seed]==0) continue;
            int size=1;
            queue[0]=seed;
            visited[seed]=true;
            boolean maximum=true;
            for (int j=0;j<size;j++) {
                int x=queue[j]%w,y=queue[j]/w;
                for (int row=Math.max(0,y-1);row<=Math.min(h-1,y+1);row++) {
                    for (int col=Math.max(0,x-1);col<=Math.min(w-1,x+1);col++) {
                        int near=row*w+col;
                        if (level[near]>level[seed]) maximum=false;
                        if (!visited[near] && level[near]==level[seed]) {
                            queue[size++]=near;
                            visited[near]=true;
                        }
                    }
                }
            }
            if (!maximum) continue;
            next++;
            for (int j=0;j<size;j++) {
                int i=queue[j];
                labels[i]=next;
                if (split) fronts.add(new Front(i,level[i],clock++));
            }
        }
        while (!fronts.isEmpty()) {
            var front=fronts.remove();
            int x=front.index%w,y=front.index/w;
            for (int row=Math.max(0,y-1);row<=Math.min(h-1,y+1);row++) {
                for (int col=Math.max(0,x-1);col<=Math.min(w-1,x+1);col++) {
                    int near=row*w+col;
                    if (level[near]>0 && labels[near]==0) {
                        labels[near]=labels[front.index];
                        fronts.add(new Front(near,Math.min(front.level,level[near]),clock++));
                    }
                }
            }
        }
        return labels;
    }

    static void filter(int[] labels,int[] dapi,double cutoff,double minArea,double pixel,Map<String,Object> m) {
        int max=Arrays.stream(labels).max().orElse(0);
        int[] size=new int[max+1],dim=new int[max+1],keep=new int[max+1];
        for (int i=0;i<labels.length;i++) {
            int id=labels[i];
            size[id]++;
            if (dapi[i]<cutoff) dim[id]++;
        }
        int small=0,low=0,newId=0;
        for (int id=1;id<=max;id++) {
            if (20L*dim[id]>=19L*size[id]) low++;
            else if (size[id]*pixel*pixel<minArea) small++;
            else keep[id]=++newId;
        }
        for (int i=0;i<labels.length;i++) labels[i]=keep[labels[i]];
        m.put("candidate_nuclei",max);
        m.put("rejected_dim",low);
        m.put("rejected_small_after_dapi",small);
    }

    private static final class Counts {
        long area,sumX,sumY,total;
        final Map<String,Long> byFeature=new TreeMap<>();
        void add(String feature) {
            byFeature.merge(feature,1L,Long::sum);
            total++;
        }
    }

    private static Map<Integer,Counts> measure(int[] labels,int width) {
        Map<Integer,Counts> result=new TreeMap<>();
        for (int i=0;i<labels.length;i++) if (labels[i]!=0) {
            var c=result.computeIfAbsent(labels[i],k->new Counts());
            c.area++;
            c.sumX+=i%width;
            c.sumY+=i/width;
        }
        return result;
    }

    private static void report(Path dir,String prefix,Map<Integer,Counts> objects,Calibration cal) throws IOException {
        try (var stats=output(dir,prefix+"-objects.tsv","label","centroid_x_um","centroid_y_um","area_um2",
                     "pixels","total_features_counted","distinct_features");
             var matrix=output(dir,prefix+"-counts.tsv","label","feature_name","count")) {
            for (var entry : objects.entrySet()) {
                int label=entry.getKey();
                Counts c=entry.getValue();
                stats.printRecord(label,cal.x+cal.pixel*(0.5+(double)c.sumX/c.area),
                        cal.y+cal.pixel*(0.5+(double)c.sumY/c.area),c.area*cal.pixel*cal.pixel,
                        c.area,c.total,c.byFeature.size());
                for (var feature : c.byFeature.entrySet())
                    matrix.printRecord(label,feature.getKey(),feature.getValue());
            }
        }
    }

    private static void count(Path dir,Path table,Path panel,Image data,Calibration cal,int[] nuclei,int[] cells,
                              Map<String,Object> m,List<String> warnings) throws IOException {
        var nuclear=measure(nuclei,data.w);
        var cellular=measure(cells,data.w);
        Map<String,String> features=new LinkedHashMap<>();
        if (panel!=null) {
            try (var rows=open(panel,"feature_name","feature_type")) {
                for (var r : rows) {
                    String gene=field(r,"feature_name");
                    if (features.put(gene,field(r,"feature_type"))!=null)
                        throw new IOException("Duplicate panel feature "+gene);
                }
            }
            if (features.isEmpty()) throw new IOException("Empty feature panel");
        } else {
            warnings.add("No panel supplied. features.tsv lists observed names only. Provide --features for "
                    + "zero-count panel features and control annotations. Counts include all feature types.");
        }
        Set<String> unique=new HashSet<>();
        long low=0,outside=0,nuclearTotal=0,cellTotal=0,passing=0;
        try (var rows=open(table,"transcript_id","feature_name","x_location","y_location","qv");
             var log=output(dir,"assignments.tsv","transcript_id","feature_name","x_location","y_location","qv",
                     "nucleus_label","cell_label","location","pass_q20")) {
            for (var r : rows) {
                String id=field(r,"transcript_id"),gene=field(r,"feature_name");
                if (!unique.add(id)) throw new IOException("Duplicate transcript_id "+id);
                if (panel!=null && !features.containsKey(gene)) throw new IOException("Unknown feature "+gene+" in transcript "+id);
                features.putIfAbsent(gene,"untyped");
                double x=number(field(r,"x_location"),"x_location"), y=number(field(r,"y_location"),"y_location");
                double q=number(field(r,"qv"),"qv");
                if (q<0) throw new IOException("Negative qv for "+id);
                int col=cal.index(x,cal.x,data.w),row=cal.index(y,cal.y,data.h);
                int index=col<0 || row<0 ? -1 : row*data.w+col;
                int n=index<0 ? 0 : nuclei[index],c=index<0 ? 0 : cells[index];
                if (index<0) outside++;
                String location=index<0 ? "outside" : n!=0 ? "nuclear" : c!=0 ? "expanded" : "background";
                log.printRecord(id,gene,x,y,q,n,c,location,q>=20);
                if (q<20) { low++; continue; }
                passing++;
                if (n!=0) { nuclear.get(n).add(gene); nuclearTotal++; }
                if (c!=0) { cellular.get(c).add(gene); cellTotal++; }
            }
        }
        try (var list=output(dir,"features.tsv","feature_name","feature_type")) {
            for (var e : features.entrySet()) list.printRecord(e.getKey(),e.getValue());
        }
        report(dir,"nucleus",nuclear,cal);
        report(dir,"cell",cellular,cal);
        m.put("nuclei",nuclear.size());
        m.put("cells",cellular.size());
        m.put("transcripts",unique.size());
        m.put("passing_q20",passing);
        m.put("below_q20",low);
        m.put("outside_image",outside);
        m.put("nuclear_q20",nuclearTotal);
        m.put("cell_q20",cellTotal);
        if (outside>0) warnings.add(outside+" transcripts outside the image. Check registration, --origin-um and --pixel-um.");
        if (nuclear.isEmpty()) warnings.add("No nuclei remain. Check the image plane, DAPI units and segmentation filters.");
        else if (nuclearTotal==0) warnings.add("No Q20 transcript overlaps a nucleus. Verify coordinates and the quality scores.");
    }
}
