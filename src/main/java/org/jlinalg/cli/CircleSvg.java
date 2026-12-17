/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.ChordPlot.*;

/** Standalone SVG with aligned callouts and separate histogram scales. */
final class CircleSvg {
    private CircleSvg() {}
    private static final String[] PALETTE={"#4e79a7","#f28e2b","#e15759","#76b7b2","#59a14f",
            "#edc948","#b07aa1","#ff9da7","#9c755f","#bab0ac"};
    private static String color(int i) { return PALETTE[i%PALETTE.length]; }
    private static String xml(String label) {
        return label.replaceAll("[^\\x09\\x0A\\x0D\\x20-\\x{D7FF}\\x{E000}-\\x{FFFD}\\x{10000}-\\x{10FFFF}]","\uFFFD")
                .replace("&","&amp;").replace("<","&lt;").replace(">","&gt;");
    }
    private static String shortLabel(String name) {
        return xml(name.codePointCount(0,name.length())>20?name.substring(0,name.offsetByCodePoints(0,19))+"…":name);
    }
    private static String fmt(double v) { return Double.toString(Math.round(v*10000)/10000.0); }
    private static String point(double a,double r) {
        return fmt(r*Math.cos(Math.toRadians(a)))+" "+fmt(-r*Math.sin(Math.toRadians(a)));
    }
    private static String arc(double a,double b,double r) {
        return " A"+fmt(r)+" "+fmt(r)+" 0 "+(Math.abs(a-b)>180?1:0)+" "+(a>b?1:0)+" "+point(b,r);
    }
    private static String ring(double a,double b,double r,double w) {
        return "M"+point(a,r)+arc(a,b,r)+" L"+point(b,r+w)+arc(b,a,r+w)+" Z";
    }
    private static double mid(Sector s) { return (s.from+s.to)/2; }
    private static double y(Sector s) { return -Math.sin(Math.toRadians(mid(s)))*389; }

    private static String edge(Edge e,double r,boolean chord) {
        double a=e.source.angle(e.a),b=e.source.angle(e.b),c=e.target.angle(e.c),d=e.target.angle(e.d);
        String title="<title>"+xml(e.id+" · "+e.source.name+" → "+e.target.name)
                +(chord?" · "+e.weight:" · "+e.a+"–"+e.b+" / "+e.c+"–"+e.d)+"</title>";
        String col=color(e.source.index);
        if (Math.toRadians(Math.min(a-b,c-d))*r<0.8)
            return "<path fill=\"none\" stroke=\""+col+"\" stroke-width=\"1.25\" opacity=\"0.48\" d=\"M"
                    +point((a+b)/2,r)+" Q0 0 "+point((c+d)/2,r)+"\">"+title+"</path>\n";
        return "<path fill=\""+col+"\" opacity=\"0.55\" d=\"M"+point(a,r)+arc(a,b,r)
                +" Q0 0 "+point(c,r)+arc(c,d,r)+" Q0 0 "+point(a,r)+" Z\">"+title+"</path>\n";
    }

    private static void labels(java.io.Writer out,List<Sector> side,int sign,int half) throws IOException {
        side.sort(Comparator.comparingDouble(CircleSvg::y));
        double last=-half-20;
        for (int i=0;i<side.size();i++) {
            Sector s=side.get(i);
            last=Math.min(Math.max(last+20,y(s)),half-(side.size()-i-1)*20);
            String end=sign>0?"start":"end";
            out.write("<path fill=\"none\" stroke=\"#a4b4c4\" d=\"M"+point(mid(s),376)
                    +" L"+point(mid(s),388)+" L"+(sign*424)+" "+fmt(last)+" H"+(sign*445)+"\"/>\n");
            out.write("<circle cx=\""+(sign*445)+"\" cy=\""+fmt(last)+"\" r=\"3.5\" fill=\""+color(s.index)+"\"/>\n");
            out.write("<text text-anchor=\""+end+"\" x=\""+(sign*456)+"\" y=\""+fmt(last+5)+"\">"
                    +shortLabel(s.name)+"<title>"+xml(s.name)+" · "+s.start+"–"+s.end+"</title></text>\n");
        }
    }

    static void render(Path file,Collection<Sector> sectors,List<Edge> edges,List<Bin> bins,
                       Map<String,Double> tracks,boolean chord) throws IOException {
        var left=new ArrayList<Sector>();
        var right=new ArrayList<Sector>();
        for (Sector s:sectors) (Math.cos(Math.toRadians(mid(s)))>=0?right:left).add(s);
        int half=Math.max(408,10*Math.max(left.size(),right.size()));
        int height=half*2+170+26*((tracks.size()+2)/3);
        double step=tracks.isEmpty()?0:Math.min(44.0,154.0/tracks.size());
        double radius=346-step*tracks.size();
        var names=new ArrayList<>(tracks.keySet());
        try (var out=Files.newBufferedWriter(file)) {
            out.write("<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 1420 "+height
                    +"\" width=\"1420\" height=\""+height+"\" font-family=\"Arial,sans-serif\" font-size=\"15\" fill=\"#18304a\">\n");
            String title=chord?"Weighted connections":"Paired intervals";
            out.write("<title>"+title+"</title><rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n");
            out.write("<text x=\"46\" y=\"48\" font-size=\"28\" font-weight=\"bold\">"+title+"</text>\n");
            out.write("<text x=\"1374\" y=\"47\" text-anchor=\"end\" font-size=\"18\">"
                    +edges.size()+" links  ·  "+sectors.size()+" sectors</text>\n");
            out.write("<path stroke=\"#d9e1ea\" d=\"M46 70 H1374\"/>\n<g transform=\"translate(710 "+(half+99)+")\">\n");
            for (Edge e:edges) out.write(edge(e,radius,chord));
            for (Sector s:sectors) {
                out.write("<path fill=\""+color(s.index)+"\" d=\""+ring(s.from,s.to,351,21)
                        +"\"><title>"+xml(s.name)+" · "+s.start+"–"+s.end+"</title></path>\n");
                for (int i=0;i<names.size();i++)
                    out.write("<path fill=\"#eff3f7\" d=\""+ring(s.from,s.to,radius+i*step+2,step-3)+"\"/>\n");
            }
            for (Bin bin:bins) {
                if (bin.value()==0) continue;
                int i=names.indexOf(bin.name());
                Sector s=bin.sector();
                double h=(step-3)*(bin.value()/tracks.get(bin.name()));
                out.write("<path fill=\""+color(i+2)+"\" d=\""
                        +ring(s.angle(bin.a()),s.angle(bin.b()),radius+i*step+2,h)
                        +"\"><title>"+xml(bin.name()+" · "+s.name)+" · "+bin.a()+"–"+bin.b()+" · "
                        +bin.value()+"</title></path>\n");
            }
            labels(out,left,-1,half);
            labels(out,right,1,half);
            out.write("</g>\n<text x=\"46\" y=\""+(2*half+141)+"\">Links take the source color. "
                    +(chord?"Sector width shows total endpoint weight.":"Sector width shows coordinate span.")
                    +" Hover for exact values.</text>\n");
            for (int i=0;i<names.size();i++) {
                int x=46+i%3*450, y=half*2+170+i/3*26;
                String name=names.get(i);
                out.write("<rect x=\""+x+"\" y=\""+(y-12)+"\" width=\"12\" height=\"12\" fill=\""+color(i+2)+"\"/>"
                        +"<text x=\""+(x+20)+"\" y=\""+y+"\">Ring "+(i+1)+" · "+shortLabel(name)
                        +" · 0 to "+tracks.get(name)+"<title>"+xml(name)+"</title></text>\n");
            }
            out.write("</svg>\n");
        }
    }
}
