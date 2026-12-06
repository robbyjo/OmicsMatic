/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.PlotsrBlocks.Block;
import org.jlinalg.cli.PlotsrBlocks.Selection;

/** Standalone SVG from the oriented plotsr structural blocks, with native labels and axes. */
final class PlotsrSvg {
    private PlotsrSvg() { }
    private static final String[] PALETTE = {"#1f77b4","#ff7f0e","#2ca02c","#d62728","#9467bd","#8c564b","#e377c2","#7f7f7f","#bcbd22","#17becf"};
    private static final Map<String,String> COLORS = Map.of("SYN","#DEDEDE","INV","#FFA500","TRANS","#9ACD32","INVTR","#9ACD32","DUP","#00BBFF","INVDP","#00BBFF");
    private static final Set<String> CSS_NAMES = Set.of(("""
        aliceblue antiquewhite aqua aquamarine azure beige bisque black blanchedalmond blue blueviolet brown burlywood
        cadetblue chartreuse chocolate coral cornflowerblue cornsilk crimson cyan darkblue darkcyan darkgoldenrod darkgray
        darkgreen darkgrey darkkhaki darkmagenta darkolivegreen darkorange darkorchid darkred darksalmon darkseagreen
        darkslateblue darkslategray darkslategrey darkturquoise darkviolet deeppink deepskyblue dimgray dimgrey dodgerblue
        firebrick floralwhite forestgreen fuchsia gainsboro ghostwhite gold goldenrod gray green greenyellow grey honeydew
        hotpink indianred indigo ivory khaki lavender lavenderblush lawngreen lemonchiffon lightblue lightcoral lightcyan
        lightgoldenrodyellow lightgray lightgreen lightgrey lightpink lightsalmon lightseagreen lightskyblue lightslategray
        lightslategrey lightsteelblue lightyellow lime limegreen linen magenta maroon mediumaquamarine mediumblue
        mediumorchid mediumpurple mediumseagreen mediumslateblue mediumspringgreen mediumturquoise mediumvioletred
        midnightblue mintcream mistyrose moccasin navajowhite navy oldlace olive olivedrab orange orangered orchid
        palegoldenrod palegreen paleturquoise palevioletred papayawhip peachpuff peru pink plum powderblue purple
        rebeccapurple red rosybrown royalblue saddlebrown salmon sandybrown seagreen seashell sienna silver skyblue
        slateblue slategray slategrey snow springgreen steelblue tan teal thistle tomato turquoise violet wheat white
        whitesmoke yellow yellowgreen none
        """).strip().split("\\s+"));
    private static final List<String> CLASSES=List.of("SYN","INV","TRANS","DUP");
    private record Ribbon(int pair, Block block, String color, double width, double layer) { }
    private record Axis(double level, double start, double end, long ribbonOffset) { }
    private record Layout(boolean vertical, boolean itx, double min, double max, int rows, List<Map<String,Axis>> axes) {
        double across(double bp) { return (bp-min)/(max-min)*940; }
        double cross(double level) { return level * rowHeight(); }
        int rowHeight() {
            int required = Math.max(110,axes.size()*21);
            return vertical ? Math.max(required,(500+rows-1)/rows) : required;
        }
        String point(double bp, double level) {
            return vertical ? (80+cross(level))+","+(1010-across(bp)) : (140+across(bp))+","+(82+cross(level));
        }
    }

    static void write(Path output, Selection s, Map<String,String> options) throws IOException {
        Layout layout = layout(s,options);
        List<Ribbon> ribbons = new ArrayList<>();
        for (int i=0; i<s.pairs().size(); i++) for (var b : s.pairs().get(i)) ribbons.add(style(i,b));
        ribbons.sort(Comparator.comparingDouble(Ribbon::layer));
        int stacks = layout.rows*layout.rowHeight();
        int width=layout.vertical ? Math.max(620,stacks+200) : 1140;
        int height=layout.vertical ? 1120 : stacks+165;
        try (var out = Files.newBufferedWriter(output)) {
            out.write("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\""+width+"\" height=\""+height+"\" viewBox=\"0 0 "+width+" "+height+"\" role=\"img\" aria-labelledby=\"title desc\">\n");
            out.write("<title id=\"title\">Chromosome synteny and rearrangements</title><desc id=\"desc\">Adjacent genomes in input order. Each filled path connects one selected structural block on two chromosomes.</desc>\n");
            out.write("<rect width=\"100%\" height=\"100%\" fill=\"white\"/><g font-family=\"sans-serif\" font-size=\"12\" fill=\"#252525\">\n");
            label(out,18,24,"Chromosome synteny and rearrangements",16);
            String[] names={"Synteny","Inversion","Translocation","Duplication"};
            Set<String> present = new HashSet<>();
            for (Ribbon r : ribbons) present.add(switch (r.block.type()) {
                case "INVTR" -> "TRANS";
                case "INVDP" -> "DUP";
                default -> r.block.type();
            });
            int legendX=18;
            for (int i=0; i<CLASSES.size(); i++) {
                if (!present.contains(CLASSES.get(i))) continue;
                int x=legendX;
                legendX+=134;
                out.write("<rect x=\""+x+"\" y=\"39\" width=\"15\" height=\"9\" fill=\""+COLORS.get(CLASSES.get(i))+"\"/>\n");
                label(out,x+21,48,names[i],12);
            }
            int drawn=0;
            while (drawn<ribbons.size() && ribbons.get(drawn).layer<2) path(out,layout,ribbons.get(drawn++));
            for (int i=0; i<s.genomes().size(); i++) {
                var genome=s.genomes().get(i);
                String color=color(genome.color()==null ? PALETTE[i%PALETTE.length] : genome.color());
                double lineWidth=nonNegative(genome.lineWidth(),"genome line width");
                for (var e : layout.axes.get(i).entrySet()) {
                    var a=e.getValue();
                    String p=layout.point(a.start,a.level), q=layout.point(a.end,a.level);
                    out.write("<path class=\"chromosome\" data-genome=\""+esc(genome.id())+"\" data-chr=\""+esc(e.getKey())
                        +"\" data-start=\""+a.start+"\" data-end=\""+a.end+"\" d=\"M"+p+" L"+q+"\" fill=\"none\" stroke=\""+color+"\" stroke-width=\""+lineWidth+"\"/>\n");
                    if (!layout.itx || i==0) {
                        double middle=(a.start+a.end)/2;
                        if (layout.vertical) {
                            if (layout.itx) label(out,6,1014-layout.across(middle),e.getKey(),10);
                            else if (i==0) label(out,73+layout.cross(a.level),1040,e.getKey(),11);
                        } else if (layout.itx) label(out,125+layout.across(middle),70,e.getKey(),11);
                        else label(out,8,86+layout.cross(a.level),genome.id()+"  "+e.getKey(),10);
                    }
                }
            }
            while (drawn<ribbons.size()) path(out,layout,ribbons.get(drawn++));
            drawScale(out,layout);
            if (layout.vertical && layout.itx) {
                for (int i=0; i<s.genomes().size(); i++) {
                    Axis first=layout.axes.get(i).values().iterator().next();
                    label(out,77+layout.cross(first.level),1038,s.genomes().get(i).id(),11);
                }
            } else if (layout.vertical || layout.itx) {
                label(out,18,height-52,"Genome order: "+String.join(" → ",s.genomes().stream().map(PlotsrGenomes.Genome::id).toList()),12);
            }
            String axisLabel = layout.itx ? "Concatenated chromosome coordinates (bp)" : "Chromosome coordinates (bp)";
            label(out,18,height-32,axisLabel+"   "+(long)layout.min+" – "+(long)layout.max,12);
            out.write("</g></svg>\n");
        }
    }

    private static Layout layout(Selection s, Map<String,String> options) throws IOException {
        boolean itx=options.containsKey("itx"), vertical=options.containsKey("v");
        double spacing=Double.parseDouble(options.getOrDefault("S","0.7"));
        if (!Double.isFinite(spacing) || spacing<=0 || spacing>1) throw new IOException("Use a finite spacing -S greater than zero and at most one for the native SVG.");
        int n=s.genomes().size(), groups=s.groups().size();
        if (groups==0) throw new IOException("No chromosome groups to draw.");
        long max=0, min=0;
        for (int i=0; i<n; i++) {
            long total=0;
            for (var group:s.groups()) {
                Long length=s.genomes().get(i).lengths().get(group.get(i));
                if (length==null || length<=0) throw new IOException("Missing positive chromosome length for " + group.get(i));
                total=Math.addExact(total,length);
                if (!itx) max=Math.max(max,length);
            }
            if (itx) max=Math.max(max,total);
        }
        if (itx) {
            double usable=1.01-0.01*groups;
            if (usable<=0) throw new IOException("The plotsr interchromosomal spacing cannot fit this many chromosomes.");
            max=(long)(max/usable);
        } else if (options.containsKey("reg")) {
            min=Long.MAX_VALUE; max=Long.MIN_VALUE;
            for (var pair:s.pairs()) for (var b:pair) {
                min=Math.min(min,Math.min(b.a0(),b.b0()));
                max=Math.max(max,Math.max(b.a1(),b.b1()));
            }
        }
        if (max<=min) throw new IOException("The requested view has no positive coordinate span.");
        List<Map<String,Axis>> axes=new ArrayList<>();
        for (int i=0; i<n; i++) {
            var map=new LinkedHashMap<String,Axis>();
            double position=0;
            long offset=0;
            for (int j=0; j<groups; j++) {
                int index=itx && vertical ? groups-1-j : j;
                String name=s.groups().get(index).get(i);
                long length=s.genomes().get(i).lengths().get(name);
                double level=(itx ? 0 : index)+0.1+spacing*i/(n-1);
                double start=itx ? position : min, end=itx ? position+length : options.containsKey("reg") ? max : length;
                if (map.putIfAbsent(name,new Axis(level,start,end,itx ? offset : 0))!=null)
                    throw new IOException("Ambiguous plotted chromosome "+name+" appears in multiple groups; use a unique homolog chain for native drawing.");
                position+=length+0.01*max;
                offset=(long)(offset+length+0.01*max);
            }
            axes.add(map);
        }
        return new Layout(vertical,itx,min,max,itx ? 1 : groups,axes);
    }

    private static void drawScale(Writer out, Layout layout) throws IOException {
        java.text.NumberFormat number=java.text.NumberFormat.getIntegerInstance(Locale.ROOT);
        for (int i=0; i<=4; i++) {
            double bp=layout.min+(layout.max-layout.min)*i/4;
            String label=number.format(Math.round(bp));
            if (layout.vertical) {
                double y=1010-layout.across(bp);
                out.write("<path stroke='#555' d='M66,"+y+" h6'/>");
                out.write("<text x='62' y='"+(y+4)+"' text-anchor='end' font-size='10'>"+label+"</text>\n");
            } else {
                double x=140+layout.across(bp), y=82+layout.rows*layout.rowHeight();
                out.write("<path stroke='#555' d='M"+x+","+y+" v5'/>");
                out.write("<text x='"+x+"' y='"+(y+18)+"' text-anchor='middle' font-size='10'>"+label+"</text>\n");
            }
        }
    }

    private static Ribbon style(int pair, Block b) throws IOException {
        String color=COLORS.get(b.type());
        double width=b.syn()?0:0.1, z=b.syn()?0:1;
        if (!b.style().equals("-")) {
            for (String tag:b.style().split(";")) {
                String[] kv=tag.split(":",2);
                if (kv.length!=2) throw new IOException("Invalid alignment style: "+tag);
                switch (kv[0]) {
                    case "cl" -> color=kv[1];
                    case "lw" -> width=Double.parseDouble(kv[1]);
                    case "z" -> z=Double.parseDouble(kv[1]);
                    default -> { /* Unused styling tag in the upstream plotsr drawing routine. */ }
                }
            }
        }
        if (!Double.isFinite(z)) throw new IOException("Nonfinite alignment z-order.");
        return new Ribbon(pair,b,color(color),nonNegative(width,"alignment line width"),z);
    }

    private static void path(Writer out, Layout layout, Ribbon r) throws IOException {
        var b=r.block;
        Axis a=layout.axes.get(r.pair).get(b.a()), q=layout.axes.get(r.pair+1).get(b.b());
        if (a==null || q==null) throw new IOException("Selected block has no axis for "+b.a()+" to "+b.b()+".");
        double rs=a.ribbonOffset+b.a0(), re=a.ribbonOffset+b.a1(), qs=q.ribbonOffset+b.b0(), qe=q.ribbonOffset+b.b1();
        double mid=(a.level+q.level)/2;
        String d="M"+layout.point(rs,a.level)+" C"+layout.point(rs,mid)+" "+layout.point(qs,mid)+" "+layout.point(qs,q.level)
            +" L"+layout.point(qe,q.level)+" C"+layout.point(qe,mid)+" "+layout.point(re,mid)+" "+layout.point(re,a.level)+" Z";
        out.write("<path class=\"block\" data-pair=\""+(r.pair+1)+"\" data-type=\""+b.type()+"\" data-ref=\""+esc(b.a())+"\" data-query=\""+esc(b.b())
          +"\" data-coordinates=\""+b.a0()+","+b.a1()+","+b.b0()+","+b.b1()+"\" d=\""+d+"\" fill=\""+r.color+"\" stroke=\""+r.color+"\" stroke-width=\""+r.width+"\" opacity=\"0.8\"/>\n");
    }

    private static double nonNegative(double x,String field) throws IOException {
        if (!Double.isFinite(x) || x<0) throw new IOException("Invalid "+field+".");
        return x;
    }
    private static String color(String value) throws IOException {
        if (value.matches("#(?:[0-9a-fA-F]{3}|[0-9a-fA-F]{4}|[0-9a-fA-F]{6}|[0-9a-fA-F]{8})")) return value;
        if (value.matches("[A-Za-z]+")) {
            return switch (value) { case "r" -> "red"; case "g" -> "green"; case "b" -> "blue"; case "c" -> "#00bfbf";
                case "m" -> "#bf00bf"; case "y" -> "#bfbf00"; case "k" -> "black"; case "w" -> "white"; default -> {
                    String name=value.toLowerCase(Locale.ROOT);
                    if (!CSS_NAMES.contains(name)) throw new IOException("Unknown SVG colour "+value+". Use a hex colour or plotsr render.");
                    yield name;
                } };
        }
        throw new IOException("Use a named SVG colour or a hex colour, or use plotsr render for upstream colour syntax.");
    }
    private static void label(Writer out,double x,double y,String text,int size) throws IOException {
        out.write("<text x=\""+x+"\" y=\""+y+"\" font-size=\""+size+"\">"+esc(text)+"</text>\n");
    }
    private static String esc(String s) { return s.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;").replace("\"","&quot;"); }
}
