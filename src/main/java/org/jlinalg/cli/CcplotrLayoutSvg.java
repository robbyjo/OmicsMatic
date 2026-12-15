/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;
import java.util.regex.PatternSyntaxException;

/** Directional centerlines and the cell and gene-expression tracks of option C. */
final class CcplotrLayoutSvg {
    private static final double R = 330;
    private static final double CENTER = 365;
    // With the three preallocated tracks and default circlize margins, the
    // last track ends at radius .68 and the link begins at radius .66.
    private static final double LINK_R = .66 * R;
    private record Point(double x,double y) {}
    private CcplotrLayoutSvg() {}

    static void write(Path out,CcplotrLayout.Geometry geometry,Map<String,String> cellColors,
                      Map<String,String> expressionColors,List<Double> breaks,List<String> breakColors,
                      boolean legend,double cex,List<String> warnings) throws IOException {
        if (!(cex > 0 && Double.isFinite(cex))) throw new IllegalArgumentException("Label scale must be positive and finite");
        if (breaks.size() != breakColors.size()) throw new IllegalArgumentException("Expression legend requires one colour per break");
        var encountered = new LinkedHashSet<String>();
        geometry.chords().forEach(c -> encountered.add(c.input().source()));
        geometry.chords().forEach(c -> encountered.add(c.input().target()));
        List<String> cells = List.copyOf(encountered);
        double font = 13 * cex;
        double longest = geometry.sectors().stream().mapToDouble(s->s.gene().codePointCount(0,s.gene().length()) * font * .65).max().orElse(0);
        double extra = Math.max(0,longest-88), width = 2*(CENTER+extra);
        double line = Math.max(23,1.7*font);
        double height = width + (legend ? line*(4 + (cells.size()+2)/3) : 0);
        StringBuilder s = new StringBuilder();
        s.append("<svg xmlns=\"http://www.w3.org/2000/svg\" role=\"img\" font-family=\"system-ui,sans-serif\" viewBox=\"0 0 ")
            .append(n(width)).append(' ').append(n(height)).append("\"><title>Cell–cell interactions</title>")
            .append("<desc>Arrows run from ligand in the source cell to receptor in the target cell. Their widths encode the interaction score. The outer band shows cell type and the inner band shows mean expression.</desc>")
            .append("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>")
            .append("<g transform=\"translate(").append(n(CENTER+extra)).append(' ').append(n(CENTER+extra)).append(")\">\n");
        for (var chord : geometry.chords()) if (chord.visible()) arrow(s,chord);
        for (String cell : cells) highlight(s,geometry.sectors(),cell,paint(cellColors.get(cell)),warnings);
        for (var sector : geometry.sectors()) {
            sectorBand(s,sector.start(),sector.end(),.725*R,.680*R,paint(expressionColors.get(sector.key())),sector.key());
            double mid = (sector.start()+sector.end())/2;
            Point p=polar(mid,.815*R);
            boolean left = Math.cos(Math.toRadians(mid)) < 0;
            double rotation = -mid + (left?180:0);
            s.append("<g transform=\"translate(").append(n(p.x())).append(' ').append(n(p.y())).append(") rotate(")
                .append(n(rotation)).append(")\"><text x=\"0\" y=\"0\" dominant-baseline=\"central\" text-anchor=\"")
                .append(left ? "end":"start").append("\" font-size=\"").append(n(font))
                .append("\">").append(GgdistFigure.xml(sector.gene())).append("</text></g>\n");
        }
        s.append("</g>\n");
        if (legend) legend(s,cells,cellColors,breaks,breakColors,width,font,line);
        s.append("</svg>\n");
        Files.writeString(out,s,StandardCharsets.UTF_8);
    }

    private static void arrow(StringBuilder s,CcplotrLayout.Chord c) {
        double start=c.fromAngle(), end=c.toAngle();
        if(Math.abs(Math.abs(start-end)-180)<1e-3) start+=1e-3;
        Point p=polar(start,LINK_R), q=polar(end,LINK_R);
        // At the default h.ratio=1/2 and w=1 the quadratic control point
        // reduces to the circle origin. circlize samples the curve by length.
        int count=curveCount(p,q);
        double t=(count-2)/(double)(count-1);
        Point last=onCurve(p,q,t);
        Point control=new Point((1-t)*p.x(),(1-t)*p.y());
        s.append("<g class=\"interaction\"><title>").append(GgdistFigure.xml(c.input().from()+" → "+c.input().to()+"; score "+c.input().score()))
            .append("</title><path fill=\"none\" stroke=\"black\" stroke-linecap=\"butt\" stroke-width=\"")
            .append(n(Double.isFinite(c.width()) ? c.width():1)).append("\" d=\"M").append(xy(p)).append(" Q")
            .append(xy(control)).append(' ').append(xy(last)).append("\"/>");
        double dx=q.x()-last.x(), dy=q.y()-last.y(), length=Math.hypot(dx,dy);
        if(length>0) {
            double ux=dx/length,uy=dy/length;
            // shape::Arrowhead's triangle with arr.adj=1.5, lengths in cm.
            double back=1.244*.4*96/2.54, half=.622*.35*96/2.54;
            Point a=new Point(q.x()-back*ux-half*uy,q.y()-back*uy+half*ux);
            Point b=new Point(q.x()-back*ux+half*uy,q.y()-back*uy-half*ux);
            s.append("<path class=\"arrowhead\" d=\"M").append(xy(a)).append(" L").append(xy(q)).append(" L").append(xy(b))
                .append(" Z\" fill=\"black\" stroke=\"black\" stroke-width=\"0.1\"/>");
        }
        s.append("</g>\n");
    }
    private static int curveCount(Point p,Point q) {
        Point last=p;
        double len=0;
        for(int i=1;i<50;i++) {
            Point next=onCurve(p,q,i/49.0);
            len+=Math.hypot(next.x()-last.x(),next.y()-last.y());
            last=next;
        }
        int count=Math.max(3,(int)Math.floor(len/R/(2*Math.PI/500)));
        return (count&1)==0 ? count+1 : count;
    }
    private static Point onCurve(Point a,Point b,double t) {
        double l=(1-t)*(1-t),r=t*t;
        return new Point(l*a.x()+r*b.x(),l*a.y()+r*b.y());
    }

    // CCPlotR selects highlights with a regular-expression prefix. When cell
    // names overlap, its later highlights can cover an earlier group's band.
    private static void highlight(StringBuilder s,List<CcplotrLayout.Sector> sectors,String cell,String color,List<String> warnings) {
        Pattern prefix;
        try { prefix = Pattern.compile("^"+cell); }
        catch (PatternSyntaxException e) {
            warnings.add("Cell type '"+cell+"' is not a valid highlight prefix expression. Its band uses an exact cell match. Use ccplotr original to check the upstream regex, or rename the cell consistently in both input tables.");
            prefix = Pattern.compile("^"+Pattern.quote(cell)+"\\|");
        }
        boolean[] on=new boolean[sectors.size()];
        int firstOff=-1;
        for(int i=0;i<on.length;i++) {
            on[i]=prefix.matcher(sectors.get(i).key()).find();
            if(!on[i]) firstOff=i;
        }
        if(firstOff<0) {
            sectorBand(s,360,0,.795*R,.745*R,color,cell);
            return;
        }
        boolean matched=false;
        for(boolean included:on) if(included) { matched=true; break; }
        if(!matched) warnings.add("No sectors matched CCPlotR’s highlight expression for cell type \'"+cell+"\'. Check the cell label or use ccplotr original for the upstream rendering.");
        int run=-1;
        for(int j=1;j<=on.length;j++) {
            int i=(firstOff+j)%on.length;
            if(on[i] && run<0) run=i;
            if(!on[i] && run>=0) {
                int previous=(i+on.length-1)%on.length;
                double end=sectors.get(previous).end();
                if(previous<run) end-=360;
                sectorBand(s,sectors.get(run).start(),end,.795*R,.745*R,color,cell);
                run=-1;
            }
        }
    }

    private static void sectorBand(StringBuilder s,double start,double end,double outer,double inner,String color,String title) {
        String coords=" data-start-degree=\""+start+"\" data-end-degree=\""+end+"\"";
        if(start-end >= 360-1e-10) {
            s.append("<circle").append(coords).append(" r=\"").append(n((outer+inner)/2)).append("\" fill=\"none\" stroke=\"").append(color)
                .append("\" stroke-width=\"").append(n(outer-inner)).append("\"><title>").append(GgdistFigure.xml(title)).append("</title></circle>\n");
            return;
        }
        int big=start-end>180 ? 1:0;
        s.append("<path").append(coords).append(" fill=\"").append(color).append("\" d=\"M").append(xy(polar(start,outer)))
            .append(" A").append(n(outer)).append(' ').append(n(outer)).append(" 0 ").append(big).append(" 1 ").append(xy(polar(end,outer)))
            .append(" L").append(xy(polar(end,inner))).append(" A").append(n(inner)).append(' ').append(n(inner)).append(" 0 ")
            .append(big).append(" 0 ").append(xy(polar(start,inner))).append(" Z\"><title>").append(GgdistFigure.xml(title)).append("</title></path>\n");
    }

    private static void legend(StringBuilder s,List<String> cells,Map<String,String> colors,List<Double> breaks,
                               List<String> breakColors,double width,double font,double line) {
        double top=width+4;
        text(s,26,top,font,"Cell type");
        for(int i=0;i<cells.size();i++) {
            double x=26+(i%3)*(width-52)/3,y=top+line*(1+i/3);
            String cell=cells.get(i);
            swatch(s,x,y-font,paint(colors.get(cell)),font);
            text(s,x+font+7,y,font,cell);
        }
        double y=top+line*(2+(cells.size()+2)/3);
        text(s,26,y,font,"Mean expression");
        for(int i=0;i<breaks.size();i++) {
            double x=26+i*(width-52)/Math.max(1,breaks.size());
            swatch(s,x,y+line-font,paint(breakColors.get(i)),font);
            text(s,x+font+6,y+line,font,GgdistFigure.value(breaks.get(i)));
        }
    }
    private static void text(StringBuilder s,double x,double y,double font,String label) {
        s.append("<text x=\"").append(n(x)).append("\" y=\"").append(n(y)).append("\" font-size=\"")
            .append(n(font)).append("\">").append(GgdistFigure.xml(label)).append("</text>\n");
    }
    private static void swatch(StringBuilder s,double x,double y,String color,double size) {
        s.append("<rect x=\"").append(n(x)).append("\" y=\"").append(n(y)).append("\" width=\"").append(n(size))
            .append("\" height=\"").append(n(size)).append("\" fill=\"").append(color).append("\"/>");
    }
    private static Point polar(double degrees,double radius) {
        double a=Math.toRadians(degrees);
        return new Point(radius*Math.cos(a),-radius*Math.sin(a));
    }
    private static String paint(String value) {
        if(value==null || value.isBlank() || value.equals("NA") || value.equals("transparent")) return "none";
        if(!value.matches("(?:#[0-9a-fA-F]{3,4}|#[0-9a-fA-F]{6}|#[0-9a-fA-F]{8}|[a-zA-Z]+)")) throw new IllegalArgumentException("Invalid SVG colour: "+value);
        return value;
    }
    private static String n(double x) { return Double.toString(Math.round(x*1e6)/1e6); }
    private static String xy(Point p) { return n(p.x())+","+n(p.y()); }
}
