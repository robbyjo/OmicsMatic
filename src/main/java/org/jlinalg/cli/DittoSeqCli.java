/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P040 categorical dittoDimPlot and unsplit dittoBarPlot on complete prepared data. */
final class DittoSeqCli {
    private DittoSeqCli() {}

    private static final String HELP = """
            ditto-seq embedding --input CELLS.tsv --label COL [--x UMAP1 --y UMAP2]
                      [--size 0.2 --opacity 1] [--seed INT] [--palette COLORS.tsv] --out NEW
            ditto-seq bars --input CELLS.tsv --label COL --group COL [--scale percent|count]
                      [--palette COLORS.tsv] --out NEW
              Require cell IDs in column cell and complete categorical metadata.
              Supply existing coordinates for embedding. Adding --seed requests
              R-compatible random draw order. Size is a point diameter in mm.
              Bars emit counts and fractions, including unobserved combinations.
              Optional palette columns label and hex (#RRGGBB) override the default cycle.
              SKIP3. Restore missing input or palette. FAIL2. Check headers, IDs and values.
              See docs/literature/ditto-seq.md.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var allowed=switch (args[0]) {
                case "bars" -> Set.of("input","label","group","palette","scale","out");
                case "embedding" -> Set.of("input","label","x","y","size","opacity","seed","palette","out");
                default -> throw new IllegalArgumentException("Choose bars or embedding");
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("ditto-seq",args[0],opts,out,err,(dir,m,w) -> {
                Pin file=input(opts,"input");
                m.put("input_sha256",file.sha256());
                String label=FollowupSupport.required(opts,"label");
                m.put("label",label);
                if (args[0].equals("bars")) bars(file.path(),dir,opts,label,m,w);
                else embedding(file.path(),dir,opts,label,m,w);
                file.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See ditto-seq --help.");
            return 2;
        }
    }

    private static String clean(CSVRecord row,String column) throws IOException {
        String s=field(row,column);
        if (!s.equals(s.strip()) || s.chars().anyMatch(c -> Character.isISOControl(c) || c==0xffff || c==0xfffe))
            throw new IOException("Invalid text in "+column+" at row "+row.getRecordNumber());
        return s;
    }

    private static String identify(CSVRecord row,Set<String> ids) throws IOException {
        String id=clean(row,"cell");
        if (!ids.add(id)) throw new IOException("Duplicate cell at row "+row.getRecordNumber());
        return id;
    }

    // dittoSeq 1.21.1 dittoColors() hex values. Attribution in docs/literature/ditto-seq.md.
    private static final String[] COLORS={
        "#E69F00","#56B4E9","#009E73","#F0E442","#0072B2","#D55E00","#CC79A7","#666666",
        "#AD7700","#1C91D4","#007756","#D5C711","#005685","#A04700","#B14380","#4D4D4D",
        "#FFBE2D","#80C7EF","#00F6B3","#F4EB71","#06A5FF","#FF8320","#D99BBD","#8C8C8C",
        "#FFCB57","#9AD2F2","#2CFFC6","#F6EF8E","#38B7FF","#FF9B4D","#E0AFCA","#A3A3A3",
        "#8A5F00","#1674A9","#005F45","#AA9F0D","#00446B","#803800","#8D3666","#3D3D3D"
    };

    private static Map<String,String> palette(Path dir,Map<String,String> opts,SortedSet<String> labels,
                                              Map<String,Object> m,List<String> warnings) throws IOException {
        if (labels.isEmpty()) throw new IOException("Provide at least one cell");
        Map<String,String> colors=new TreeMap<>();
        if (opts.containsKey("palette")) {
            Pin file=input(opts,"palette");
            m.put("palette_sha256",file.sha256());
            try (var rows=open(file.path(),"label","hex")) {
                for (var row : rows) {
                    String name=clean(row,"label"), hex=clean(row,"hex");
                    if (!hex.matches("#[0-9a-fA-F]{6}") || colors.putIfAbsent(name,hex)!=null)
                        throw new IOException("Supply a unique palette entry and #RRGGBB value per label");
                }
            }
            file.check();
            if (!colors.keySet().containsAll(labels)) throw new IOException("Missing palette entry for an observed label");
            colors.keySet().retainAll(labels);
        } else {
            for (String s : labels) colors.put(s,COLORS[colors.size()%COLORS.length]);
        }
        if (new HashSet<>(colors.values()).size()!=labels.size())
            warnings.add("Several labels share colors. Supply distinct colors via --palette to disambiguate them.");
        m.put("labels",colors.size());
        try (var table=output(dir,"colors.tsv","label","hex")) {
            for (var c : colors.entrySet()) table.printRecord(c.getKey(),c.getValue());
        }
        return colors;
    }

    private static String xml(String s) {
        return s.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;");
    }

    private static void text(Writer svg,int x,int y,String anchor,String value) throws IOException {
        svg.write("<text x='"+x+"' y='"+y+"' text-anchor='"+anchor+"'>"+xml(value)+"</text>\n");
    }

    private static int span(Collection<String> names) {
        return names.stream().mapToInt(String::length).max().orElseThrow()*10;
    }

    private static void start(Writer svg,String title,Map<String,String> colors,int right) throws IOException {
        int width=Math.max(right+Math.max(180,span(colors.keySet())+86),title.length()*10+96);
        int height=Math.max(620,85+colors.size()*21);
        svg.write("<svg xmlns='http://www.w3.org/2000/svg' width='"+width+"' height='"+height
                +"' viewBox='0 0 "+width+" "+height+"' font-family='sans-serif' font-size='13' fill='#162536'>\n"
                +"<title>"+xml(title)+"</title><rect width='100%' height='100%' fill='white'/>\n");
        text(svg,68,30,"start",title);
        int y=65;
        for (var c : colors.entrySet()) {
            svg.write("<rect x='"+(right+28)+"' y='"+(y-11)+"' width='12' height='12' fill='"+c.getValue()+"'/>\n");
            text(svg,right+48,y,"start",c.getKey());
            y+=21;
        }
        svg.write("<path d='M68 55V535H"+right+"' stroke='#162536' fill='none'/>\n");
    }

    private static void bars(Path input,Path dir,Map<String,String> opts,String label,
                             Map<String,Object> m,List<String> w) throws IOException {
        String group=FollowupSupport.required(opts,"group");
        requireDistinct("cell",group,label);
        String scale=opts.getOrDefault("scale","percent");
        if (!Set.of("percent","count").contains(scale)) throw new IOException("Choose --scale percent or count");
        Map<String,Map<String,Integer>> counts=new TreeMap<>();
        var totals=new HashMap<String,Integer>();
        var ids=new HashSet<String>();
        var labels=new TreeSet<String>();
        try (var rows=open(input,"cell",group,label)) {
            for (var row : rows) {
                identify(row,ids);
                String key=clean(row,group), name=clean(row,label);
                totals.merge(key,1,Integer::sum);
                labels.add(name);
                counts.computeIfAbsent(key,k -> new HashMap<>()).merge(name,1,Integer::sum);
            }
        }
        m.put("cells",ids.size());
        m.put("group",group);
        m.put("scale",scale);
        var colors=palette(dir,opts,labels,m,w);
        boolean fractions=scale.equals("percent");
        int max=Collections.max(totals.values());
        int stride=Math.max(Math.max(95,span(counts.keySet())+18),600/counts.size());
        int right=Math.addExact(68,Math.multiplyExact(stride,counts.size()));
        try (var table=output(dir,"bars.tsv","label","grouping","count","label.count.total.per.facet","percent");
             var svg=Files.newBufferedWriter(dir.resolve("bars.svg"))) {
            start(svg,label+" by "+group+(fractions?" (fraction of cells)":" (number of cells)"),colors,right);
            for (int i=0;i<=2;i++) text(svg,56,540-240*i,"end",Double.toString((i/2.0)*(fractions?1:max)));
            int x=68+stride/2;
            for (var entry : counts.entrySet()) {
                String key=entry.getKey();
                int total=totals.get(key), used=0;
                for (String name : labels) {
                    int count=entry.getValue().getOrDefault(name,0);
                    double ratio=(double)count/total;
                    table.printRecord(name,key,count,total,ratio);
                    double factor=480.0/(fractions?total:max);
                    // ggplot2 stacks the first legend item at the top.
                    double y=535-(total-used)*factor;
                    svg.write("<rect x='"+(x-stride*.38)+"' y='"+y+"' width='"+stride*.76
                            +"' height='"+count*factor+"' fill='"+colors.get(name)+"'><title>"
                            +xml(key)+" / "+xml(name)+" ("+count+" of "+total+")</title></rect>\n");
                    used+=count;
                }
                text(svg,x,559,"middle",key);
                x+=stride;
            }
            text(svg,(right+68)/2,592,"middle",group);
            svg.write("</svg>\n");
        }
    }

    private static void requireDistinct(String... names) throws IOException {
        if (new HashSet<>(Arrays.asList(names)).size()!=names.length)
            throw new IOException("Specify distinct cell, categorical and coordinate columns");
    }

    private record Point(String id,double x,double y,String label) {}

    private static double unit(double value,DoubleSummaryStatistics axis) {
        if (axis.getMin()==axis.getMax()) return 0.5;
        double difference=axis.getMax()-axis.getMin();
        if (Double.isFinite(difference)) return (value-axis.getMin())/difference;
        return (value/2-axis.getMin()/2)/(axis.getMax()/2-axis.getMin()/2);
    }

    private static String tick(double value) {
        return String.format(Locale.ROOT,"%.3g",value);
    }

    private static void embedding(Path input,Path dir,Map<String,String> opts,String label,
                                  Map<String,Object> m,List<String> w) throws IOException {
        String x=opts.getOrDefault("x","UMAP1"), y=opts.getOrDefault("y","UMAP2");
        requireDistinct("cell",label,x,y);
        double size=number(opts.getOrDefault("size","0.2"),"size");
        double opacity=number(opts.getOrDefault("opacity","1"),"opacity");
        if (size<=0 || size>100 || opacity<=0 || opacity>1)
            throw new IOException("Require 0 < size <= 100 mm and 0 < opacity <= 1");
        var points=new ArrayList<Point>();
        var ids=new HashSet<String>();
        var names=new TreeMap<String,String>();
        var xs=new DoubleSummaryStatistics();
        var ys=new DoubleSummaryStatistics();
        try (var rows=open(input,"cell",x,y,label)) {
            for (var row : rows) {
                String id=identify(row,ids), key=clean(row,label);
                double a=number(field(row,x),x), b=number(field(row,y),y);
                xs.accept(a);
                ys.accept(b);
                points.add(new Point(id,a,b,names.computeIfAbsent(key,k -> k)));
            }
        }
        var colors=palette(dir,opts,names.navigableKeySet(),m,w);
        m.put("cells",points.size());
        m.put("x",x);
        m.put("y",y);
        m.put("opacity",opacity);
        m.put("size_mm",size);
        m.put("order",opts.containsKey("seed")?"randomize":"unordered");
        int n=points.size();
        int[] pool=new int[n];
        for (int i=0;i<n;i++) pool[i]=i;
        StudyMediation.BootstrapRng rng=null;
        if (opts.containsKey("seed")) {
            int seed=FollowupSupport.integer(opts,"seed",0,0,Integer.MAX_VALUE);
            rng=new StudyMediation.BootstrapRng(seed);
            m.put("seed",seed);
        }
        try (var table=output(dir,"points.tsv","cell","X","Y","color");
             var svg=Files.newBufferedWriter(dir.resolve("embedding.svg"))) {
            start(svg,"Embedding by "+label,colors,728);
            text(svg,398,585,"middle",x);
            text(svg,68,49,"start",y);
            text(svg,68,556,"middle",tick(xs.getMin()));
            text(svg,728,556,"middle",tick(xs.getMax()));
            text(svg,65,535,"end",tick(ys.getMin()));
            text(svg,65,63,"end",tick(ys.getMax()));
            svg.write("<g fill-opacity='"+opacity+"'>\n");
            for (int i=0;i<n;i++) {
                int index=i;
                if (rng!=null) {
                    int j=rng.index(n-i);
                    index=pool[j];
                    pool[j]=pool[n-i-1];
                }
                Point v=points.get(index);
                table.printRecord(v.id(),v.x(),v.y(),v.label());
                double px=77+642*unit(v.x(),xs), py=526-462*unit(v.y(),ys);
                svg.write("<circle cx='"+px+"' cy='"+py+"' r='"+(size*48/25.4)
                        +"' fill='"+colors.get(v.label())+"'/>\n");
            }
            svg.write("</g>\n</svg>\n");
        }
    }
}
