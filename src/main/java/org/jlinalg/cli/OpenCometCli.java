/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** OpenComet 1.3.1 measurements from prepared background-corrected ImageJ ROI column profiles. */
final class OpenCometCli {
    private OpenCometCli() {}
    private static final String[] METRICS={
            "comet_area","comet_intensity","comet_length","comet_dna",
            "head_area","head_intensity","head_length","head_dna","head_dna_percent",
            "tail_area","tail_intensity","tail_length","tail_dna","tail_dna_percent",
            "tail_moment","olive_moment"};

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || List.of(args).contains("--help")) {
            out.print("""
                    opencomet measure --input COLUMNS.tsv --out NEW
                    opencomet masks --image SIGNAL.png --comet WHOLE.png --head HEAD.png
                        --tail TAIL.png [--outliers 3,7] --out NEW
                    Use aligned grayscale 8-bit PNGs. Mask values are object IDs, 0 is background.
                    Required columns: object, status, region, x, pixels, intensity_sum.
                    Use normal or outlier and separate comet, head and tail ROI profiles.
                    Supply each bounding-box column in ascending pixel coordinates.
                    Use corrected 8-bit intensities. Omit tail only for an empty tail.
                    See docs/literature/opencomet.md for masks and the even-group median warning.
                    SKIP3. Restore missing files. FAIL2. Check profiles and output path.
                    """);
            return 0;
        }
        try {
            boolean images=args[0].equals("masks");
            if (!images && !args[0].equals("measure")) throw new IOException("Choose measure or masks");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    images ? Set.of("image","comet","head","tail","outliers","out") : Set.of("input","out"));
            return VariantScoreAnalysis.execute("opencomet",args[0],opt,out,err,(dir,m,warnings)->{
                Map<String,Profile> objects;
                if (images) {
                    objects=masks(opt,m,warnings);
                } else {
                    Pin pin=input(opt,"input");
                    objects=read(pin.path());
                    pin.check();
                    m.put("input_sha256",pin.sha256());
                }
                var normal=new ArrayList<double[]>();
                var all=new ArrayList<double[]>();
                var header=new ArrayList<>(List.of("object","status"));
                header.addAll(List.of(METRICS));
                header.addAll(List.of("head_centroid_x","tail_centroid_x"));
                Set<String> notices=new LinkedHashSet<>();
                try (var table=output(dir,"measurements.tsv",header.toArray(String[]::new))) {
                    for (var obj:objects.values()) {
                        var measurement=obj.measure(notices);
                        double[] v=measurement.values;
                        all.add(v);
                        if (obj.status.equals("normal")) normal.add(v);
                        Object[] fields=new Object[header.size()];
                        fields[0]=obj.id;
                        fields[1]=obj.status;
                        for (int i=0;i<v.length;i++) fields[i+2]=v[i];
                        fields[v.length+2]=measurement.head;
                        fields[v.length+3]=measurement.tail;
                        table.printRecord(fields);
                    }
                }
                try (var table=output(dir,"summary.tsv","group","metric","n","mean","plugin_median",
                        "stddev","min","max","conventional_median")) {
                    if (normal.isEmpty()) notices.add("No normal objects. Only the normal+outlier group was summarized.");
                    else summarize(table,"normal",normal,notices);
                    summarize(table,"normal+outlier",all,notices);
                }
                warnings.addAll(notices);
                if (normal.size()!=all.size()) warnings.add("Review "+(all.size()-normal.size())+
                        " supplied outlier flags before interpreting the combined statistics.");
                m.put("opencomet","1.3.1");
                m.put("objects",all.size());
                m.put("normal",normal.size());
                m.put("outliers",all.size()-normal.size());
            });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See opencomet --help.");
            return 2;
        }
    }

    private static java.awt.image.BufferedImage gray(Pin input) throws IOException {
        try (var bytes=Files.newInputStream(input.path());
             var stream=new javax.imageio.stream.MemoryCacheImageInputStream(bytes)) {
            if (stream.readLong()!=0x89504e470d0a1a0aL) throw new IOException("Supply a PNG file for "+input.path());
            stream.seek(0);
            var reader=javax.imageio.ImageIO.getImageReadersByFormatName("png").next();
            try {
                reader.setInput(stream,true,true);
                long pixels=(long)reader.getWidth(0)*reader.getHeight(0);
                if (pixels>Integer.MAX_VALUE || pixels>Runtime.getRuntime().maxMemory()/8)
                    throw new IOException("PNG exceeds the available workspace. Increase the heap or supply column profiles");
                var image=reader.read(0);
                if (image.getType()!=java.awt.image.BufferedImage.TYPE_BYTE_GRAY)
                    throw new IOException("Use single-channel 8-bit grayscale PNG for "+input.path());
                return image;
            } finally {reader.dispose();}
        }
    }

    private static Map<String,Profile> masks(Map<String,String> opt,Map<String,Object> manifest,List<String> warnings) throws IOException {
        var outliers=new HashSet<Integer>();
        if (opt.containsKey("outliers")) {
            for (String token:opt.get("outliers").split(",",-1)) {
                int label=(int)whole(token,"outlier label",255);
                if (label==0 || !outliers.add(label)) throw new IOException("Supply unique nonzero --outliers IDs");
            }
        }
        var profiles=new TreeMap<Integer,Profile>();
        Pin source=input(opt,"image");
        var signal=gray(source);
        manifest.put("image_sha256",source.sha256());
        int[] counts=new int[256];
        long[] sums=new long[256];
        java.awt.image.Raster whole=null,head=null;
        long outside=0,mismatch=0;
        for (String key:List.of("comet","head","tail")) {
            Pin file=input(opt,key);
            var mask=gray(file);
            if (mask.getWidth()!=signal.getWidth() || mask.getHeight()!=signal.getHeight())
                throw new IOException("Match the "+key+" mask dimensions to the signal image");
            if (key.equals("comet")) whole=mask.getRaster();
            if (key.equals("head")) head=mask.getRaster();
            boolean compare=key.equals("tail");
            for (int x=0;x<signal.getWidth();x++) {
                Arrays.fill(counts,0);
                Arrays.fill(sums,0);
                for (int y=0;y<signal.getHeight();y++) {
                    int label=mask.getRaster().getSample(x,y,0);
                    if (compare) {
                        int object=whole.getSample(x,y,0),part=head.getSample(x,y,0);
                        if (part!=0 && part!=object) outside++;
                        if (label!=(part==object ? 0 : object)) mismatch++;
                    }
                    if (label==0) continue;
                    counts[label]++;
                    sums[label]+=signal.getRaster().getSample(x,y,0);
                }
                for (int label=1;label<=255;label++) {
                    if (counts[label]==0) continue;
                    var profile=profiles.computeIfAbsent(label,id->new Profile(id.toString(),
                            outliers.contains(id) ? "outlier" : "normal"));
                    var region=switch (key) {
                        case "comet" -> profile.comet;
                        case "head" -> profile.head;
                        default -> profile.tail;
                    };
                    while (!region.columns.isEmpty() && region.end()<x) region.add(region.end(),0,0,profile.id);
                    region.add(x,counts[label],sums[label],profile.id);
                }
            }
            file.check();
            manifest.put(key+"_sha256",file.sha256());
        }
        source.check();
        if (outside!=0 || mismatch!=0)
            warnings.add("Check mask alignment and object IDs. Head pixels outside the matching object = "+outside+
                    ". Tail pixels differing from whole minus head = "+mismatch+
                    ". The supplied masks were measured independently without changes.");
        if (profiles.isEmpty() || !profiles.keySet().containsAll(outliers))
            throw new IOException("Supply at least one labeled object and check all --outliers IDs");
        var result=new LinkedHashMap<String,Profile>();
        for (var profile:profiles.values()) result.put(profile.id,profile);
        return result;
    }

    private static long whole(String s,String field,long max) throws IOException {
        try {
            long n=Long.parseLong(s);
            if (n>=0 && n<=max) return n;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected "+field+" as an integer from 0 through "+max);
    }

    private static Map<String,Profile> read(Path input) throws IOException {
        Map<String,Profile> objects=new LinkedHashMap<>();
        try (var rows=open(input,"object","status","region","x","pixels","intensity_sum")) {
            for (var row:rows) {
                String id=field(row,"object"),status=field(row,"status");
                if (!status.equals("normal") && !status.equals("outlier"))
                    throw new IOException("Use normal or outlier for "+id);
                var profile=objects.computeIfAbsent(id,key->new Profile(key,status));
                if (!profile.status.equals(status)) throw new IOException("Inconsistent status for "+id);
                Region region=switch (field(row,"region")) {
                    case "comet" -> profile.comet;
                    case "head" -> profile.head;
                    case "tail" -> profile.tail;
                    default -> throw new IOException("Expected comet, head or tail for "+id);
                };
                int x=(int)whole(field(row,"x"),"x",Integer.MAX_VALUE-1);
                int pixels=(int)whole(field(row,"pixels"),"pixels",Integer.MAX_VALUE);
                long sum=whole(field(row,"intensity_sum"),"intensity_sum",255L*pixels);
                region.add(x,pixels,sum,id);
            }
        }
        if (objects.isEmpty()) throw new IOException("Supply at least one object");
        return objects;
    }

    private static final class Region {
        int start,area;
        long sum;
        final List<Long> columns=new ArrayList<>();
        int end() { return start+columns.size(); }
        void add(int x,int pixels,long intensity,String id) throws IOException {
            if (columns.isEmpty()) start=x;
            if (x!=end()) throw new IOException("Supply consecutive ascending x once per region for "+id);
            if (pixels>Integer.MAX_VALUE-area) throw new IOException("ROI exceeds ImageJ pixel capacity for "+id);
            area+=pixels;
            sum+=intensity;
            columns.add(intensity);
        }
        double mean() {return (double)sum/area;}
        double integrated() {return area*mean();}

        // OpenComet uses ImageJ's measured mean times area, then a strict half-intensity crossing.
        int centroid(Set<String> warnings) {
            double half=integrated()/2;
            long cumulative=0;
            int x=start;
            for (long value:columns) {
                cumulative+=value;
                if (cumulative>half) return x;
                x++;
            }
            warnings.add("A nonempty ROI has zero intensity. Its OpenComet centroid is one column beyond the right edge. Check the mask and background.");
            return end();
        }
    }

    private record Measurement(double[] values,int head,int tail) {}
    private static final class Profile {
        final String id,status;
        final Region comet=new Region(),head=new Region(),tail=new Region();
        Profile(String id,String status) { this.id=id; this.status=status; }

        Measurement measure(Set<String> warnings) throws IOException {
            if (comet.area==0 || comet.sum==0 || head.area==0)
                throw new IOException("Need a positive whole-object signal and nonempty head for "+id);
            if (head.start<comet.start || head.end()>comet.end() || head.area>comet.area || head.sum>comet.sum)
                throw new IOException("Check head bounds, area and intensity against comet for "+id);
            int area=comet.area-head.area;
            boolean empty=tail.columns.isEmpty();
            if (empty && (area!=0 || comet.sum!=head.sum))
                throw new IOException("Missing tail profile for "+id);
            if (!empty && (tail.start<comet.start || tail.end()>comet.end() || tail.area==0))
                throw new IOException("Check tail bounds and pixel counts for "+id);
            if (tail.area!=area || tail.sum!=comet.sum-head.sum)
                warnings.add("Independent ROI totals differ. Verify the masks. OpenComet uses the measured tail profile for its centroid and subtraction for tail area and signal.");
            double total=comet.integrated(),h=head.integrated(),t=total-h;
            double fraction=t/total;
            int headX=head.centroid(warnings),tailX=empty ? headX : tail.centroid(warnings);
            int length=comet.columns.size()-head.columns.size();
            double[] values={comet.area,comet.mean(),comet.columns.size(),total,
                    head.area,head.mean(),head.columns.size(),h,100*h/total,
                    area,area==0 ? 0 : t/area,length,t,fraction*100,
                    length*fraction,Math.abs(tailX-headX)*fraction};
            return new Measurement(values,headX,tailX);
        }
    }

    private static void summarize(VariantScoreAnalysis.TableWriter table,String group,List<double[]> values,
                                  Set<String> warnings) throws IOException {
        int n=values.size();
        boolean even=n%2==0;
        if (even) warnings.add("OpenComet 1.3.1 reports 1.5 times the lower middle value for even-sized groups. "+
                "For "+group+" use conventional_median for the usual median and plugin_median for comparison with the plugin.");
        double[] sorted=new double[n];
        for (int j=0;j<METRICS.length;j++) {
            for (int i=0;i<n;i++) sorted[i]=values.get(i)[j];
            Arrays.sort(sorted);
            double sum=0,squares=0;
            for (double v:sorted) {sum+=v; squares+=v*v;}
            double lower=sorted[(n-1)/2];
            double sd=n==1 ? 0 : Math.sqrt((squares-sum*sum/n)/(n-1));
            if (Double.isNaN(sd)) warnings.add("The plugin variance formula lost precision. Check NaN standard deviations in summary.tsv.");
            table.printRecord(group,METRICS[j],n,sum/n,even ? lower+lower/2 : lower,sd,
                    sorted[0],sorted[n-1],even ? (lower+sorted[n/2])/2 : lower);
        }
    }
}
