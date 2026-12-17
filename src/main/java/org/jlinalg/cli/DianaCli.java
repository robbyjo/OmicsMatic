/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** DiAna 1.54 object overlap on registered single-plane masks and P062 area summaries. */
final class DianaCli {
    private DianaCli() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    diana area --a A.tif --b B.tif --mode labels|binary --out NEW
                      [--gate C.tif] [--normalizer D.tif] [--pixel-size-um S] [--page N]
                      Use registered 8- or 16-bit grayscale TIFF masks. Zero is background.
                      labels preserves object IDs. binary identifies 8-connected components.
                      The gate adds inside/outside totals. Normalization uses whole-plane positive area.
                      Check areas.tsv, pairs.tsv, objects.tsv and the binary overlap.tif.
                      SKIP3 missing input. FAIL2 invalid data. See docs/literature/diana.md.""");
            return 0;
        }
        try {
            if (!args[0].equals("area")) throw new IOException("Choose area");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("a","b","mode","out","gate","normalizer","pixel-size-um","page"));
            return VariantScoreAnalysis.execute("diana","area",opt,out,err,(d,m,w)->measure(opt,d,m,w));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". Check diana --help.");
            return 2;
        }
    }

    private record Plane(int width,int height,int[] values) {}

    private static Plane load(Map<String,String> opt,Map<String,Object> m,String key,int page,Plane reference)
            throws IOException {
        var pin=input(opt,key);
        var tiff=CellProfilerTiff.read(pin.path(),page);
        if (tiff.format()!=1 || (tiff.bits()!=8 && tiff.bits()!=16))
            throw new IOException("Supply unsigned 8- or 16-bit masks for --"+key);
        int width=tiff.width(),height=tiff.height();
        if (reference!=null && (width!=reference.width || height!=reference.height))
            throw new IOException("Align --"+key+" with --a and match image dimensions");
        Math.multiplyExact(width,height);
        int[] pixels=tiff.raster().getSamples(0,0,width,height,0,(int[])null);
        pin.check();
        m.put(key+"_sha256",pin.sha256());
        return new Plane(width,height,pixels);
    }

    // Mark unseen foreground with -1 so every foreground pixel enters the queue once.
    private static void components(Plane plane) throws IOException {
        int[] p=plane.values;
        int width=plane.width;
        int foreground=0,id=0;
        for (int i=0;i<p.length;i++) if (p[i]!=0) {
            if (foreground!=0 && p[i]!=foreground)
                throw new IOException("Use one foreground value per binary mask or select --mode labels");
            foreground=p[i];
            p[i]=-1;
        }
        int[] queue=new int[Math.min(4096,p.length)];
        for (int seed=0;seed<p.length;seed++) if (p[seed]<0) {
            queue[0]=seed;
            p[seed]=++id;
            int size=1;
            for (int j=0;j<size;j++) {
                int x=queue[j]%width,y=queue[j]/width;
                for (int row=Math.max(0,y-1);row<=Math.min(plane.height-1,y+1);row++) {
                    for (int col=Math.max(0,x-1);col<=Math.min(width-1,x+1);col++) {
                        int pos=row*width+col;
                        if (p[pos]<0) {
                            if (size==queue.length) queue=Arrays.copyOf(queue,(int)Math.min(p.length,2L*size));
                            queue[size++]=pos;
                            p[pos]=id;
                        }
                    }
                }
            }
        }
    }

    private static final class Region {
        long size,x,y,shared;
        int partners;

        void include(int i,int width,boolean intersects) {
            size++;
            x+=i%width;
            y+=i/width;
            if (intersects) shared++;
        }

        double centerDistance(Region other) {
            return Math.hypot((double)x/size-(double)other.x/other.size,(double)y/size-(double)other.y/other.size);
        }
    }

    private static final class Totals {
        long a,b,both,plane;

        void include(boolean inA,boolean inB) {
            plane++;
            if (inA) a++;
            if (inB) b++;
            if (inA && inB) both++;
        }
    }

    private static void measure(Map<String,String> opt,Path dir,Map<String,Object> m,List<String> w) throws IOException {
        var mode=FollowupSupport.required(opt,"mode");
        if (!Set.of("binary","labels").contains(mode)) throw new IOException("Choose --mode labels or binary");
        int page=positive(opt.getOrDefault("page","1"),"page");
        double side=number(opt.getOrDefault("pixel-size-um","1"),"pixel-size-um");
        var a=load(opt,m,"a",page,null);
        var b=load(opt,m,"b",page,a);
        double area=side*side;
        if (side<=0 || area==0 || !Double.isFinite(area*a.values.length))
            throw new IOException("Choose a positive, representable square pixel size");
        var gate=opt.containsKey("gate")?load(opt,m,"gate",page,a):null;
        long normalizer=-1;
        if (opt.containsKey("normalizer")) {
            var reference=load(opt,m,"normalizer",page,a);
            normalizer=Arrays.stream(reference.values).filter(v->v>0).count();
            if (normalizer==0) w.add("Empty normalizer. Ratios are NA. Supply a positive reference mask and rerun.");
        }
        if (mode.equals("binary")) {
            components(a);
            components(b);
        }
        var objectsA=new TreeMap<Integer,Region>();
        var objectsB=new TreeMap<Integer,Region>();
        var pairs=new TreeMap<Long,Integer>();
        var all=new Totals();
        var inside=new Totals();
        var outside=new Totals();
        var overlap=new BufferedImage(a.width,a.height,BufferedImage.TYPE_BYTE_GRAY);
        for (int i=0;i<a.values.length;i++) {
            int x=a.values[i],y=b.values[i];
            all.include(x>0,y>0);
            if (gate!=null) (gate.values[i]>0?inside:outside).include(x>0,y>0);
            if (x>0) objectsA.computeIfAbsent(x,k->new Region()).include(i,a.width,y>0);
            if (y>0) objectsB.computeIfAbsent(y,k->new Region()).include(i,a.width,x>0);
            if (x>0 && y>0) {
                long pair=((long)x<<32)|y;
                pairs.merge(pair,1,Integer::sum);
                overlap.getRaster().setSample(i%a.width,i/a.width,0,255);
            }
        }
        String unit=opt.containsKey("pixel-size-um")?"um":"px";
        m.put("width",a.width);
        m.put("height",a.height);
        m.put("page",page);
        m.put("length_unit",unit);
        m.put("pixel_area",area);
        m.put("objects_a",objectsA.size());
        m.put("objects_b",objectsB.size());
        m.put("overlapping_pairs",pairs.size());
        m.put("overlap_pixels",all.both);
        if (all.a==0 || all.b==0)
            w.add("Empty input foreground. Verify the selected page and masks. Percentages with zero denominators are NA.");
        if (gate!=null && (inside.plane==0 || outside.plane==0))
            w.add("The gate selects all or no pixels. Verify alignment and the selected gate page.");
        if (!ImageIO.write(overlap,"TIFF",dir.resolve("overlap.tif").toFile()))
            throw new IOException("A TIFF writer is required");
        try (var table=output(dir,"pairs.tsv","label_a","label_b","a_pixels","b_pixels","overlap_pixels",
                "percent_a","percent_b","percent_union","overlap_area","center_distance")) {
            for (var entry:pairs.entrySet()) {
                long pair=entry.getKey();
                int x=(int)(pair>>>32),y=(int)pair,count=entry.getValue();
                var u=objectsA.get(x);
                var v=objectsB.get(y);
                u.partners++;
                v.partners++;
                table.printRecord(x,y,u.size,v.size,count,100.0*count/u.size,100.0*count/v.size,
                        100.0*count/(u.size+v.size-count),area*count,side*u.centerDistance(v));
            }
        }
        try (var table=output(dir,"objects.tsv","channel","label","pixels","area","overlap_pixels","partners")) {
            for (String channel:List.of("A","B")) {
                var map=channel.equals("A")?objectsA:objectsB;
                for (var item:map.entrySet()) {
                    Region r=item.getValue();
                    table.printRecord(channel,item.getKey(),r.size,r.size*area,r.shared,r.partners);
                }
                m.put("touching_"+channel.toLowerCase(Locale.ROOT),map.values().stream().filter(r->r.partners>0).count());
            }
        }
        try (var table=output(dir,"areas.tsv","selection","region_pixels","a_pixels","b_pixels","overlap_pixels",
                "a_only_pixels","b_only_pixels","area_unit","a_area","b_area","overlap_area","a_only_area","b_only_area",
                "percent_a","percent_b","percent_union","normalizer_pixels","overlap_ratio")) {
            var regions=new LinkedHashMap<String,Totals>();
            regions.put("all",all);
            if (gate!=null) {
                regions.put("gate_positive",inside);
                regions.put("gate_negative",outside);
            }
            for (var item:regions.entrySet()) {
                Totals t=item.getValue();
                table.printRecord(item.getKey(),t.plane,t.a,t.b,t.both,t.a-t.both,t.b-t.both,unit+"2",
                        area*t.a,area*t.b,area*t.both,area*(t.a-t.both),area*(t.b-t.both),
                        percent(t.both,t.a),percent(t.both,t.b),percent(t.both,t.a+t.b-t.both),
                        normalizer<0?"NA":normalizer,normalizer<=0?"NA":(double)t.both/normalizer);
            }
        }
    }

    private static String percent(long shared,long size) {
        return size==0?"NA":Double.toString(100.0*shared/size);
    }
}
