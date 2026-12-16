/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.Writer;
import java.math.BigDecimal;
import java.util.Locale;
import java.util.Map;

/** Independent SVG layout using the right-closed LD categories of LocusZoom standalone 1.4. */
final class LocusZoomRegionSvg {
    private LocusZoomRegionSvg() { }
    private static final int LEFT=90, RIGHT=940, TOP=90, BOTTOM=395;

    static void render(Writer out, LocusZoomNative.Region region, String title, String build,
                       LocusZoomNative.Associations data, Map<String,BigDecimal> ld, LocusZoomTracks tracks)
            throws IOException {
        int height=490 + tracks.extraHeight();
        double max=data.points().values().stream().mapToDouble(LocusZoomNative.Point::y).max().orElseThrow();
        double axisMax=Math.max(1,max);
        out.write("<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 980 "+height+"\" "
                +"width=\"980\" height=\""+height+"\" role=\"img\" aria-labelledby=\"title desc\">\n");
        out.write("<title id=\"title\">"+xml(title)+"</title><desc id=\"desc\">"
                +xml("Regional association, "+build+", chromosome "+region.chrom()+", reference "+data.lead().id())
                +". Symbol colors indicate supplied squared linkage disequilibrium.</desc>\n");
        out.write("<rect width=\"100%\" height=\"100%\" fill=\"white\"/><g font-family=\"sans-serif\" fill=\"#202630\">\n");
        text(out,LEFT,29,title,"start",21);
        legend(out);
        for (int i=0;i<=5;i++) {
            double fraction=i/5.0;
            double y=BOTTOM-(BOTTOM-TOP)*fraction;
            line(out,LEFT,y,RIGHT,y,"#E0E4E8");
            text(out,LEFT-10,y+4,number(axisMax*fraction),"end",12);
        }
        line(out,LEFT,TOP,LEFT,BOTTOM,"#444444");
        line(out,LEFT,BOTTOM,RIGHT,BOTTOM,"#444444");
        long span=region.end()-region.start();
        int ticks=(int)Math.min(span,5L);
        for (int i=0;i<=ticks;i++) {
            long pos=ticks==0 ? region.start() : region.start()+(span/ticks)*i+(span%ticks)*i/ticks;
            double x=x(region,pos);
            line(out,x,BOTTOM,x,BOTTOM+5,"#444444");
            text(out,x,417,Long.toString(pos),"middle",12);
        }
        text(out,(LEFT+RIGHT)/2.0,445,"Chromosome "+region.chrom()+" position (bp, "+build+")","middle",15);
        out.write("<text transform=\"translate(25 242) rotate(-90)\" text-anchor=\"middle\" font-size=\"16\">−log₁₀(P)</text>\n");
        for (var p:data.points().values()) {
            if (p!=data.lead()) point(out,region,p,false,ld.get(p.id()),axisMax);
        }
        point(out,region,data.lead(),true,ld.get(data.lead().id()),axisMax);
        tracks.paint(out,LEFT,RIGHT,475);
        out.write("</g></svg>\n");
    }

    private static void legend(Writer out) throws IOException {
        text(out,LEFT,62,"LD r²","start",13);
        int x=151;
        for (var bin:LocusZoomNative.BINS) {
            out.write("<circle cx=\""+x+"\" cy=\"58\" r=\"5\" fill=\""+bin.hex()+"\" stroke=\"#394051\"/>\n");
            text(out,x+10,62,bin.label(),"start",12);
            x+=98;
        }
        out.write("<circle cx=\""+x+"\" cy=\"58\" r=\"5\" fill=\""+LocusZoomNative.NO_LD.hex()+"\"/>\n");
        text(out,x+11,62,"LD unavailable","start",12);
        x+=130;
        out.write("<path d=\"M"+x+" 52l6 6 -6 6 -6 -6Z\" fill=\""+LocusZoomNative.LEAD.hex()+"\"/>\n");
        text(out,x+12,62,"Reference","start",12);
    }

    private static void point(Writer out, LocusZoomNative.Region reg, LocusZoomNative.Point p,
                              boolean lead, BigDecimal r2, double max) throws IOException {
        double x=x(reg,p.pos()), y=BOTTOM-(p.y()/max)*(BOTTOM-TOP);
        var color=LocusZoomNative.color(lead,r2);
        String caption=xml(p.id()+"  "+reg.chrom()+":"+p.pos()+"  −log10(P)="+p.y()
                +"  r²="+(r2==null ? "NA" : r2.toString()));
        out.write("<g class=\""+(lead ? "lead" : "association")+"\" data-variant=\""+xml(p.id())+"\">");
        if (lead) {
            out.write("<path d=\"M"+coord(x)+" "+coord(y-7)+"l7 7 -7 7 -7 -7Z\" fill=\""+color.hex()
                    +"\" stroke=\"#282334\"><title>"+caption+"</title></path>");
            if (x>0.8*RIGHT) text(out,x-11,y-7,p.id(),"end",13);
            else text(out,x+11,y-7,p.id(),"start",13);
        } else {
            out.write("<circle cx=\""+coord(x)+"\" cy=\""+coord(y)+"\" r=\"3.9\" fill=\""+color.hex()
                    +"\" stroke=\"#303740\" stroke-width=\"0.55\"><title>"+caption+"</title></circle>");
        }
        out.write("</g>\n");
    }

    private static double x(LocusZoomNative.Region r, long pos) {
        return r.start()==r.end() ? (LEFT+RIGHT)/2.0 : LEFT+(RIGHT-LEFT)*((double)(pos-r.start())/(r.end()-r.start()));
    }
    private static String xml(String s) throws IOException {
        if (s.codePoints().anyMatch(c -> !(c==9 || c==10 || c==13 || (c>=32 && c<=0xD7FF)
                || (c>=0xE000 && c<=0xFFFD) || (c>=0x10000 && c<=0x10FFFF)))) {
            throw new IOException("Label contains a character that cannot be represented in SVG");
        }
        return s.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;").replace("\"","&quot;");
    }
    private static String number(double v) {
        if (v==Math.rint(v) && v<1e8) return Long.toString((long)v);
        return String.format(Locale.ROOT,"%.3g",v);
    }
    private static String coord(double v) { return Double.toString(Math.rint(v*1000)/1000); }
    private static void text(Writer out,double x,double y,String s,String anchor,int size) throws IOException {
        out.write("<text x=\""+coord(x)+"\" y=\""+coord(y)+"\" text-anchor=\""+anchor+"\" font-size=\""+size+"\">"+xml(s)+"</text>\n");
    }
    private static void line(Writer out,double x,double y,double x2,double y2,String color) throws IOException {
        out.write("<path d=\"M"+coord(x)+" "+coord(y)+"L"+coord(x2)+" "+coord(y2)+"\" stroke=\""+color+"\"/>\n");
    }
}
