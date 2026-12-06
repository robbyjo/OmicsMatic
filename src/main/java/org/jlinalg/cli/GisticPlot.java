/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Draw genome-wide signed amplification/deletion displays from the reported scores. */
final class GisticPlot {
    private GisticPlot() {}
    private record Point(String direction,String chr,long start,long end,Double global,double g,double q) {}
    private record Gene(String chr,String type,double global,String name) {}
    private static final class Chrom {
        long extent;
        Double base;
        void anchor(double offset,long local) throws IOException {
            double b=offset-local;
            if(!Double.isFinite(b) || b<0 || (base!=null && Math.abs(b-base)>0.01)) throw new IOException("Inconsistent published chromosome offset.");
            base=b;
        }
    }
    private static String xml(String v) {
        return v.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;").replace("\"","&quot;");
    }
    private static int rank(String chr) {
        String s=GisticTable.chromosome(chr);
        try{return Integer.parseInt(s);} catch(NumberFormatException e) {
            return switch(s){case "X" -> 100;case "Y" -> 101;case "MT","M" -> 102;default -> 103;};
        }
    }
    private static double number(String raw) throws IOException {
        if(GisticTable.missing(raw)) return Double.NaN;
        if(Set.of("Inf","+Inf","Infinity","+Infinity").contains(raw))return Double.POSITIVE_INFINITY;
        double v=Double.parseDouble(raw);
        if(v<0) throw new IOException("Expected unsigned score magnitude, found "+raw);
        return v;
    }
    private static String num(double v) {return Double.toString(Math.rint(v*1e5)/1e5);}
    private static double x(double global,double length){return 100+1000*global/length;}
    static void write(Path out,Map<String,String> opts) throws IOException {
        double cutoff=FollowupSupport.number(opts,"plot-q",0.01);
        if(cutoff<=0 || cutoff>1)throw new IOException("--plot-q must be in (0,1].");
        double line=-Math.log10(cutoff);
        Map<String,Chrom> chroms=new TreeMap<>(Comparator.comparingInt(GisticPlot::rank).thenComparing(Comparator.naturalOrder()));
        List<Point> points=new ArrayList<>(); List<Gene> genes=new ArrayList<>();
        boolean unbounded=false; double gmax=0,qmax=0;
        try(var in=new GisticTable(out.resolve("scores.tsv"),"direction","chromosome","start","end","g_score","neg_log10_q","position_offset")) {
            while(in.next()) {
                String chr=GisticTable.chromosome(in.get("chromosome"));
                long start=Long.parseLong(in.get("start")),end=Long.parseLong(in.get("end"));
                Chrom c=chroms.computeIfAbsent(chr,k->new Chrom()); c.extent=Math.max(c.extent,end);
                String off=in.get("position_offset"); Double global=off.isEmpty()?null:Double.valueOf(off);
                if(global!=null)c.anchor(global,start);
                double g=number(in.get("g_score")),q=number(in.get("neg_log10_q"));
                if(Double.isFinite(g))gmax=Math.max(gmax,g);
                if(Double.isFinite(q))qmax=Math.max(qmax,q);
                unbounded |= Double.isInfinite(g) || Double.isInfinite(q);
                points.add(new Point(in.get("direction"),chr,start,end,global,g,q));
            }
        }
        Path annot=out.resolve("score-annotations.tsv");
        if(Files.exists(annot))try(var in=new GisticResults.Input(annot)) {
            in.required(); String[] row;
            while((row=in.next())!=null) {
                String chr=GisticTable.chromosome(row[2]); Chrom c=chroms.computeIfAbsent(chr,k->new Chrom());
                long local=Long.parseLong(row[3]); double global=Double.parseDouble(row[4]); c.anchor(global,local);
                c.extent=Math.max(c.extent,local);
                if(!row[1].equalsIgnoreCase("Chr")) genes.add(new Gene(chr,row[1],global,row[7]));
            }
        }
        if(points.isEmpty()) throw new IOException("No AMP or DEL scores to draw.");
        boolean offsets=points.get(0).global!=null;
        double length=0;
        for(Chrom c:chroms.values()) {
            if(c.base==null)c.base=length;
            length=Math.max(length,c.base+c.extent);
        }
        if(length<=0) throw new IOException("Genome display needs positive genomic positions.");
        gmax=gmax>0?gmax:1;qmax=qmax>0?qmax:1;
        double publishedMax=qmax;
        qmax=FollowupSupport.number(opts,"max-neg-log10-q",qmax);
        if(qmax<=0)throw new IOException("--max-neg-log10-q must be positive.");
        int height=genes.isEmpty()?640:674+genes.size()*17;
        try(var svg=Files.newBufferedWriter(out.resolve("scores.svg"))) {
            svg.write("<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 1150 "+height+"\" role=\"img\" font-family=\"sans-serif\"><title>GISTIC genome-wide scores</title><desc>Amplification above zero in red, deletion below zero in blue. Genome coordinates follow "+(offsets?"the published offsets":"the observed chromosome extents")+".</desc><rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n");
            svg.write("<text x=\"100\" y=\"36\" font-size=\"23\">Genome-wide copy-number alterations</text><text x=\"100\" y=\"66\" fill=\"#a73535\">Amplification (+)</text><text x=\"260\" y=\"66\" fill=\"#246493\">Deletion (−)</text>\n");
            for(var entry:chroms.entrySet()) {
                Chrom c=entry.getValue(); double x0=x(c.base,length),mid=x(c.base+c.extent/2d,length);
                svg.write("<path d=\"M"+num(x0)+" 93V574\" stroke=\"#e6e6e6\"/><text x=\""+num(mid)+"\" y=\"599\" text-anchor=\"middle\" font-size=\"11\">"+xml(entry.getKey())+"</text>\n");
            }
            for(int metric=0;metric<2;metric++) {
                String field=metric==0?"g_score":"neg_log10_q"; int center=metric==0?204:455; double max=metric==0?gmax:qmax;
                svg.write("<text x=\"100\" y=\""+(center-104)+"\" font-size=\"15\">"+(metric==0?"G-score":"−log₁₀(q)")+"</text>");
                svg.write("<path d=\"M100 "+center+"H1100\" stroke=\"#868686\"/>");
                if(metric==1 && line<=max) {
                    double offset=87*line/max;
                    for(double y:new double[]{center-offset,center+offset})svg.write("<path data-q=\""+cutoff+"\" d=\"M100 "+num(y)+"H1100\" stroke=\"#187649\" stroke-dasharray=\"4 4\"><title>q = "+cutoff+"</title></path>");
                }
                for(int sign=-1;sign<=1;sign++)svg.write("<text x=\"90\" y=\""+(center-sign*87+4)+"\" text-anchor=\"end\" font-size=\"12\">"+num(sign*max)+"</text>");
                Map<String,List<Point>> groups=new LinkedHashMap<>();
                for(Point p:points) groups.computeIfAbsent(p.chr+"\t"+p.direction,k->new ArrayList<>()).add(p);
                for(List<Point> group:groups.values()) {
                    Point first=group.get(0); Chrom c=chroms.get(first.chr);boolean amp=first.direction.equals("AMP");
                    StringBuilder path=new StringBuilder();boolean connected=false; double previous=Double.NEGATIVE_INFINITY;
                    for(Point p:group) {
                        double value=metric==0?p.g:p.q;
                        if(Double.isNaN(value)){connected=false;continue;}
                        double begin=p.global==null?c.base+p.start:p.global;
                        double y=center+(amp?-1:1)*87*Math.min(value,max)/max;
                        path.append(p.global!=null&&connected&&begin>=previous?'L':'M').append(num(x(begin,length))).append(' ').append(num(y));
                        if(p.global==null)path.append('H').append(num(x(c.base+p.end,length)));
                        if(group.size()==1 || p.global==null && p.start==p.end)path.append('h').append(0.2);
                        previous=begin;connected=true;
                    }
                    svg.write("<path data-field=\""+field+"\" data-direction=\""+first.direction+"\" data-chromosome=\""+xml(first.chr)+"\" data-count=\""+group.size()+"\" d=\""+path+"\" fill=\"none\" stroke=\""+(amp?"#a73535":"#246493")+"\" stroke-width=\"1.3\"/>\n");
                }
            }
            svg.write("<text x=\"600\" y=\"626\" text-anchor=\"middle\">Chromosome · "+(offsets?"published genome-wide position":"concatenated observed extents (bp)")+"</text>\n");
            int k=0;
            for(Gene gene:genes) {
                String label=gene.type+"  chr"+gene.chr+"  "+gene.name; String xpos=num(x(gene.global,length));
                svg.write("<path d=\"M"+xpos+" 565v10\" stroke=\"#5c5246\"><title>"+xml(label)+"</title></path><text x=\"100\" y=\""+(654+k++*17)+"\" font-size=\"12\">"+xml(label)+"</text>\n");
            }
            svg.write("</svg>\n");
        }
        if(publishedMax>qmax)Files.writeString(out.resolve("plot-warning.txt"),"The requested −log10(q) display range clips scores above "+qmax+". See scores.tsv for the original values.\n");
        if(unbounded)Files.writeString(out.resolve("plot-warning.txt"),"The source contains infinite scores. The SVG clips them at the largest finite displayed value for that metric. Inspect scores.tsv for their source values.\n",StandardOpenOption.CREATE,StandardOpenOption.APPEND);
    }
}
