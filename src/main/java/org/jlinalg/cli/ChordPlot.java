/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Numerical layouts for supplied weighted edges and paired intervals. */
final class ChordPlot {
    private ChordPlot() {}

    static final class Sector {
        final String name;
        final int index;
        final double start;
        double end, from, to, gap;
        Sector(String name,int index,double start,double end) {
            this.name=name;
            this.index=index;
            this.start=start;
            this.end=end;
        }
        double angle(double v) {
            return from+(to-from)*((v-start)/(end-start));
        }
    }
    static final class Edge {
        final String id;
        final Sector source,target;
        final double weight;
        double a,b,c,d;
        int o1,o2;
        Edge(String id,Sector source,Sector target,double weight) {
            this.id=id;
            this.source=source;
            this.target=target;
            this.weight=weight;
        }
    }
    record Bin(String name,Sector sector,double a,double b,double value) {}
    private record Input(String id,String source,String target,double weight) {}

    static void run(String mode,Path file,Path dir,Map<String,String> opts,Map<String,Object> meta,
                    List<String> warnings) throws IOException {
        var sectors=new LinkedHashMap<String,Sector>();
        var edges=new ArrayList<Edge>();
        var bins=new ArrayList<Bin>();
        boolean chord=mode.equals("chord"), circos=mode.equals("circos");
        double gap=number(opts.getOrDefault("gap","1"),"gap");
        if (gap<0 || gap>=360) throw new IOException("Use a sector gap from 0 to less than 360 degrees");
        double rotation=circos?90:360;
        if (chord) {
            rotation=weighted(file,sectors,edges,opts,gap,meta,warnings);
        } else {
            Pin bounds=input(opts,"sectors");
            meta.put("sectors_sha256",bounds.sha256());
            Pin tracks=opts.containsKey("tracks")?input(opts,"tracks"):null;
            if (circos) parseCircos(bounds.path(),file,tracks,sectors,edges,bins,warnings);
            else parseTables(bounds.path(),file,tracks,sectors,edges,bins);
            bounds.check();
            if (tracks!=null) {
                tracks.check();
                meta.put("tracks_sha256",tracks.sha256());
                if (bins.isEmpty()) throw new IOException("The specified track file has no bins");
            }
            for (Sector s:sectors.values()) s.gap=gap;
        }
        if (edges.isEmpty()) throw new IOException("Supply at least one link");
        if (sectors.size()<2) throw new IOException("Supply at least two sectors");
        layout(sectors.values(),rotation);
        meta.put("sectors",sectors.size());
        meta.put("links",edges.size());
        meta.put("bins",bins.size());
        meta.put("mode",mode);
        meta.put("gap_degrees",gap);
        meta.put("starting_angle",rotation);
        if (sectors.size()>40) warnings.add("Dense plot. Zoom in and check sectors.tsv for full sector labels.");
        if (edges.stream().anyMatch(e->e.source.angle(e.a)==e.source.angle(e.b)
                || e.target.angle(e.c)==e.target.angle(e.d)))
            warnings.add("Point or extremely narrow endpoints are drawn as lines. Check full values in links.tsv.");
        var tracks=new LinkedHashMap<String,Double>();
        for (Bin v:bins) tracks.merge(v.name,v.value,Math::max);
        if (tracks.size()>12) throw new IOException("Choose at most 12 tracks for one diagram");
        if (tracks.containsValue(0.0)) warnings.add("A track contains only zeros. Check tracks.tsv.");
        write(dir,sectors.values(),edges,bins,tracks);
        CircleSvg.render(dir.resolve("plot.svg"),sectors.values(),edges,bins,tracks,chord);
    }

    private static void layout(Collection<Sector> sectors,double angle) throws IOException {
        double extent=0,available=360;
        for (Sector s:sectors) {
            extent+=s.end-s.start;
            available-=s.gap;
        }
        if (!(available>0) || !(extent>0) || !Double.isFinite(extent))
            throw new IOException("Reduce the gaps or check sector totals");
        for (Sector s:sectors) {
            s.from=angle;
            s.to=angle-available*((s.end-s.start)/extent);
            if (!(s.to<s.from)) throw new IOException("Sector is too small to distinguish numerically");
            angle=s.to-s.gap;
        }
    }

    private static double weighted(Path file,Map<String,Sector> sectors,List<Edge> edges,
            Map<String,String> opts,double gap,Map<String,Object> meta,List<String> warnings) throws IOException {
        String sort=opts.getOrDefault("sort","default");
        if (!Set.of("default","asis","weight").contains(sort)) throw new IOException("Choose default, asis or weight");
        meta.put("sort",sort);
        var inputs=new ArrayList<Input>();
        var left=new LinkedHashSet<String>();
        var right=new LinkedHashSet<String>();
        var ids=new HashSet<String>();
        try (var data=open(file,"id","source","target","weight")) {
            for (var row:data) {
                String id=field(row,"id"), a=field(row,"source"), b=field(row,"target");
                double weight=number(field(row,"weight"),"weight");
                if (!(weight>0) || !ids.add(id)) throw new IOException("Supply unique IDs and positive edge weights");
                inputs.add(new Input(id,a,b,weight));
                left.add(a);
                right.add(b);
            }
        }
        boolean separate=Collections.disjoint(left,right);
        double big=number(opts.getOrDefault("big-gap","10"),"big-gap");
        if (big<0 || big>=360) throw new IOException("Invalid --big-gap");
        if (!separate && opts.containsKey("big-gap"))
            warnings.add("Shared source and target sectors. Only --gap applies.");
        int split=left.size();
        var names=new LinkedHashSet<>(left);
        names.addAll(right);
        for (String name:names) {
            Sector s=new Sector(name,sectors.size(),0,0);
            s.gap=separate && (s.index==split-1 || s.index==names.size()-1)?big:gap;
            sectors.put(name,s);
        }
        var out=new HashMap<Sector,List<Edge>>();
        var in=new HashMap<Sector,List<Edge>>();
        for (Input row:inputs) {
            Edge e=new Edge(row.id,sectors.get(row.source),sectors.get(row.target),row.weight);
            edges.add(e);
            out.computeIfAbsent(e.source,k->new ArrayList<>()).add(e);
            in.computeIfAbsent(e.target,k->new ArrayList<>()).add(e);
        }
        for (Sector s:sectors.values()) {
            var first=out.getOrDefault(s,List.of());
            var second=in.getOrDefault(s,List.of());
            allocate(s,first,true,0,sectors.size(),sort);
            allocate(s,second,false,first.size(),sectors.size(),sort);
        }
        meta.put("separate_groups",separate);
        if (!separate) return 360;
        meta.put("big_gap_degrees",big);
        double firstSpan=(360-gap*(names.size()-2)-2*big)/2+gap*(split-1);
        double start=360-(180-firstSpan)/2;
        return start>360?start-360:start;
    }

    // circlize reports the permutation in input order, but assigns positions in sorted order.
    private static void allocate(Sector s,List<Edge> group,boolean first,int offset,int count,String sort)
            throws IOException {
        var order=new ArrayList<Integer>();
        for (int i=0;i<group.size();i++) order.add(i);
        if (!sort.equals("asis")) {
            Comparator<Integer> key=sort.equals("weight")?Comparator.comparingDouble(i->group.get(i).weight)
                    :Comparator.comparingInt(i->Math.floorMod(
                            (first?group.get(i).target:group.get(i).source).index-s.index,count));
            if (!first || sort.equals("weight")) key=key.thenComparingInt(i->i);
            order.sort(key.reversed());
        }
        for (int i=0;i<order.size();i++) {
            int j=order.get(i);
            Edge edge=group.get(j);
            double start=s.end;
            s.end+=edge.weight;
            if (!Double.isFinite(s.end) || s.end<=start)
                throw new IOException("Rescale weights to avoid losing an endpoint in "+s.name);
            if (first) {
                group.get(i).o1=offset+j+1;
                edge.a=start;
                edge.b=s.end;
            } else {
                group.get(i).o2=offset+j+1;
                edge.c=start;
                edge.d=s.end;
            }
        }
    }

    private static void sector(Map<String,Sector> sectors,String name,double a,double b) throws IOException {
        if (a<0 || b<=a || sectors.putIfAbsent(name,new Sector(name,sectors.size(),a,b))!=null)
            throw new IOException("Supply each sector once with 0 <= start < end. Check "+name);
    }

    private static Sector bounds(Map<String,Sector> sectors,String key,double a,double b) throws IOException {
        Sector s=sectors.get(key);
        if (s==null || a<s.start || b<a || b>s.end)
            throw new IOException("Check sector name, coordinate system and limits for "+key+" ["+a+", "+b+"]");
        return s;
    }

    private static void link(Map<String,Sector> sectors,List<Edge> edges,Set<String> ids,String id,
            String left,double a,double b,String right,double c,double d) throws IOException {
        if (!ids.add(id)) throw new IOException("Repeated link identifier "+id);
        Edge edge=new Edge(id,bounds(sectors,left,a,b),bounds(sectors,right,c,d),Double.NaN);
        edge.a=a;
        edge.b=b;
        edge.c=c;
        edge.d=d;
        edges.add(edge);
    }

    private static void bin(Map<String,Sector> sectors,List<Bin> bins,String track,String key,
                            double a,double b,double value) throws IOException {
        if (value<0 || b<=a) throw new IOException("Use nonnegative values and positive bin widths");
        bins.add(new Bin(track,bounds(sectors,key,a,b),a,b,value));
    }

    private static void parseTables(Path sizes,Path input,Pin tracks,Map<String,Sector> sectors,
                                    List<Edge> edges,List<Bin> bins) throws IOException {
        try (var data=open(sizes,"sector","start","end")) {
            for (var r:data) sector(sectors,field(r,"sector"),
                    number(field(r,"start"),"start"),number(field(r,"end"),"end"));
        }
        var ids=new HashSet<String>();
        try (var data=open(input,"id","source","start1","end1","target","start2","end2")) {
            for (var r:data) link(sectors,edges,ids,field(r,"id"),
                    field(r,"source"),number(field(r,"start1"),"start1"),number(field(r,"end1"),"end1"),
                    field(r,"target"),number(field(r,"start2"),"start2"),number(field(r,"end2"),"end2"));
        }
        if (tracks!=null) {
            try (var data=open(tracks.path(),"track","sector","start","end","value")) {
                for (var r:data) bin(sectors,bins,field(r,"track"),field(r,"sector"),
                        number(field(r,"start"),"start"),number(field(r,"end"),"end"),number(field(r,"value"),"value"));
            }
        }
    }

    private static String[] recordFields(String line) {
        String s=line.strip();
        return s.isEmpty() || s.startsWith("#")?null:s.split("\\s+");
    }

    private static int style(String[] fields,int size) throws IOException {
        if (fields.length==size) return 0;
        if (fields.length==size+1 && fields[size].contains("=")) return 1;
        throw new IOException("Check Circos column count and optional key=value styles");
    }

    private static void parseCircos(Path sizes,Path input,Pin tracks,Map<String,Sector> sectors,
                                    List<Edge> edges,List<Bin> bins,List<String> warnings) throws IOException {
        int bands=0,styled=0;
        try (var reader=FollowupSupport.textReader(sizes)) {
            for (String line;(line=reader.readLine())!=null;) {
                String[] f=recordFields(line);
                if (f==null) continue;
                if (f[0].equals("band")) {
                    bands++;
                    continue;
                }
                if (!f[0].equals("chr") || f.length!=7)
                    throw new IOException("Use chr - identifier label start end color records");
                sector(sectors,f[2],number(f[4],"start"),number(f[5],"end"));
            }
        }
        var ids=new HashSet<String>();
        try (var reader=FollowupSupport.textReader(input)) {
            String[] first=null;
            for (String line;(line=reader.readLine())!=null;) {
                String[] f=recordFields(line);
                if (f==null) continue;
                if (f.length<6) {
                    styled+=style(f,4);
                    if (first==null) {
                        first=f;
                        continue;
                    }
                    if (!first[0].equals(f[0])) throw new IOException("Keep two lines per link together with the same ID");
                    link(sectors,edges,ids,f[0],first[1],number(first[2],"start1"),number(first[3],"end1"),
                            f[1],number(f[2],"start2"),number(f[3],"end2"));
                    first=null;
                } else {
                    if (first!=null) throw new IOException("Incomplete paired link "+first[0]);
                    styled+=style(f,6);
                    link(sectors,edges,ids,"link"+(edges.size()+1),f[0],number(f[1],"start1"),number(f[2],"end1"),
                            f[3],number(f[4],"start2"),number(f[5],"end2"));
                }
            }
            if (first!=null) throw new IOException("Missing second record for "+first[0]);
        }
        if (tracks!=null) {
            try (var reader=FollowupSupport.textReader(tracks.path())) {
                for (String line;(line=reader.readLine())!=null;) {
                    String[] f=recordFields(line);
                    if (f==null) continue;
                    styled+=style(f,4);
                    bin(sectors,bins,"value",f[0],number(f[1],"start"),number(f[2],"end"),number(f[3],"value"));
                }
            }
        }
        warnings.add("Using Circos sector identifiers and numeric bounds. Ignored display labels, colors, "
                +bands+" bands and "+styled+" style fields. Check the native SVG before publication.");
    }

    private static void write(Path dir,Collection<Sector> sectors,List<Edge> edges,List<Bin> bins,
                              Map<String,Double> tracks) throws IOException {
        try (var t=output(dir,"sectors.tsv","sector","start","end","angle_start","angle_end","gap")) {
            for (Sector s:sectors) t.printRecord(s.name,s.start,s.end,s.from,s.to,s.gap);
        }
        try (var t=output(dir,"links.tsv","id","source","target","weight","o1","o2","start1","end1",
                           "start2","end2","angle_start1","angle_end1","angle_start2","angle_end2")) {
            for (Edge e:edges) t.printRecord(e.id,e.source.name,e.target.name,
                    e.o1==0?"":e.weight,e.o1==0?"":e.o1,e.o2==0?"":e.o2,e.a,e.b,e.c,e.d,
                    e.source.angle(e.a),e.source.angle(e.b),e.target.angle(e.c),e.target.angle(e.d));
        }
        if (!bins.isEmpty()) {
            try (var t=output(dir,"tracks.tsv","track","sector","start","end","value","max","angle_start","angle_end")) {
                for (Bin v:bins) t.printRecord(v.name,v.sector.name,v.a,v.b,v.value,tracks.get(v.name),
                        v.sector.angle(v.a),v.sector.angle(v.b));
            }
        }
    }
}
