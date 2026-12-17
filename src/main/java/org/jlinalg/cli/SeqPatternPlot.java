/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.Writer;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;

/** SeqPattern's average signal line plot, given the final numerical profiles. */
final class SeqPatternPlot {
    private SeqPatternPlot() {}

    record Series(String name, double[] x, double[] y) {}

    private static final int WIDTH = 1040, LEFT = 124, SPAN = 864, HEIGHT = 440;
    private static final String[] COLORS = {
            "#0067a5", "#b7420e", "#008067", "#864497", "#ad6900", "#384a61",
            "#18628b", "#ba3260", "#537714", "#654da0", "#936136", "#00767f"
    };
    private static final String[] STYLES = {"", "", "", "", "", "",
            "10 5", "5 4", "12 4 3 4", "9 4", "3 4", "14 5"};
    private static final String X_LABEL = "Distance to reference point (bp)";
    private static final String Y_LABEL = "Relative frequency";

    static void write(Path file, List<Series> curves, int up, int down) throws IOException {
        double high = validate(curves, up, down);
        var legend = legendRows(curves);
        int top = 34 + legend.size()*32;
        int height = top + HEIGHT + 100;
        try (var out = Files.newBufferedWriter(file)) {
            out.write("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\""+WIDTH+"\" height=\""+height
                    +"\" viewBox=\"0 0 "+WIDTH+" "+height+"\" role=\"img\" aria-labelledby=\"heading description\""
                    +" data-x-min=\""+(-up)+"\" data-x-max=\""+down+"\" data-y-min=\"0\" data-y-max=\""+high
                    +"\" data-left=\""+LEFT+"\" data-top=\""+top+"\" data-plot-width=\""+SPAN
                    +"\" data-plot-height=\""+HEIGHT+"\">\n");
            out.write("<title id=\"heading\">"+Y_LABEL+" by distance to the reference point</title>\n"
                    +"<desc id=\"description\">"+curves.size()+" profiles. The dashed line marks zero distance."
                    +"</desc>\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n"
                    +"<g font-family=\"Arial, sans-serif\" font-size=\"15\" fill=\"#273746\">\n");
            drawLegend(out,legend);
            axes(out,top,up,down,high);
            for (int i=0;i<curves.size();i++)
                draw(out,curves.get(i),i,curves.size(),top,up,down,high);
            out.write("</g>\n</svg>\n");
        }
    }

    private static double validate(List<Series> curves, int up, int down) throws IOException {
        if (curves==null || curves.isEmpty() || curves.size()>COLORS.length)
            throw new IOException("Supply 1 to 12 numerical profiles");
        if (up<0 || down<0 || (up==0 && down==0))
            throw new IOException("Use nonnegative flanks with a positive total width");
        double high = 0;
        var names = new HashSet<String>();
        for (Series s : curves) {
            if (s==null || s.name==null || s.name.isBlank() || !names.add(s.name)
                    || s.name.codePoints().anyMatch(c -> Character.isISOControl(c) || c==0xfffe || c==0xffff
                            || (c>=0xd800 && c<=0xdfff)))
                throw new IOException("Use distinct printable series names");
            if (s.x==null || s.y==null || s.x.length==0 || s.x.length!=s.y.length)
                throw new IOException("Supply equal nonempty coordinate arrays for each series");
            for (int j=0;j<s.x.length;j++) {
                if (!Double.isFinite(s.x[j]) || s.x[j]<-up || s.x[j]>down
                        || !Double.isFinite(s.y[j]) || s.y[j]<0)
                    throw new IOException("Check the distance bounds and nonnegative frequencies at point "+(j+1));
                high = Math.max(high,s.y[j]);
            }
        }
        if (!Double.isFinite(1.05*high)) throw new IOException("Frequency scale exceeds the finite range");
        return high==0 ? 1 : 1.05*high;
    }

    private static String esc(String s) {
        return s.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;")
                .replace("\"","&quot;").replace("'","&apos;");
    }

    // Map every point in double precision, including centers on half-unit boundaries.
    private static double x(double value, int up, int down) {
        return LEFT + (value+up)/((double)up+down)*SPAN;
    }

    private static double y(double value, int top, double high) {
        return top + (1-value/high)*HEIGHT;
    }

    private static String stroke(int i, boolean single) {
        return " stroke=\""+(single ? "#000000" : COLORS[i])+"\" stroke-width=\"2.4\""
                +(STYLES[i].isEmpty() ? "" : " stroke-dasharray=\""+STYLES[i]+"\"")
                +" stroke-linejoin=\"round\" stroke-linecap=\"round\"";
    }

    private static void draw(Writer out, Series s, int index, int n, int top, int up, int down, double high)
            throws IOException {
        String label = esc(s.name);
        out.write("<polyline data-series=\""+label+"\" fill=\"none\""+stroke(index,n==1)+" points=\"");
        for (int j=0;j<s.x.length;j++) {
            if (j>0) out.write(' ');
            out.write(x(s.x[j],up,down)+","+y(s.y[j],top,high));
        }
        out.write("\"><title>"+label+"</title></polyline>\n");
        // SVG renders no segment for a single point.
        if (s.x.length==1)
            out.write("<circle cx=\""+x(s.x[0],up,down)+"\" cy=\""+y(s.y[0],top,high)
                    +"\" r=\"3.5\" fill=\""+(n==1 ? "#000000" : COLORS[index])+"\"><title>"
                    +label+"</title></circle>\n");
    }

    private static double step(double maximum, int desired) {
        double unit = Math.max(Double.MIN_VALUE, maximum/desired);
        double scale = Math.max(Double.MIN_VALUE,Math.pow(10,Math.floor(Math.log10(unit))));
        for (double multiple : new double[]{1,2,2.5,5,10})
            if (scale*multiple >= unit) return scale*multiple;
        return unit;
    }

    private static String tick(double value) {
        if (value==0) return "0";
        BigDecimal d = BigDecimal.valueOf(value).round(new MathContext(5)).stripTrailingZeros();
        int exponent = d.precision()-d.scale()-1;
        if (exponent < -3 || exponent >= 5) return d.scaleByPowerOfTen(-exponent).toPlainString()+"e"+exponent;
        return d.toPlainString();
    }

    private static void axes(Writer out, int top, int up, int down, double high) throws IOException {
        int base = top+HEIGHT, right = LEFT+SPAN;
        double increment = step(high,6);
        for (int i=0; i<=6; i++) {
            double value = i*increment;
            if (value>high) break;
            double pos = y(value,top,high);
            out.write("<line x1=\""+(LEFT-6)+"\" y1=\""+pos+"\" x2=\""+right+"\" y2=\""+pos
                    +"\" stroke=\""+(i==0 ? "#778694" : "#dde4eb")+"\"/>\n"
                    +"<text x=\""+(LEFT-13)+"\" y=\""+(pos+5)+"\" text-anchor=\"end\">"
                    +tick(value)+"</text>\n");
        }
        if (up>0)
            out.write("<line x1=\""+LEFT+"\" y1=\""+top+"\" x2=\""+LEFT+"\" y2=\""+base
                    +"\" stroke=\"#778694\"/>\n");
        double zero = x(0,up,down);
        out.write("<line class=\"reference\" x1=\""+zero+"\" y1=\""+top+"\" x2=\""+zero
                +"\" y2=\""+base+"\" stroke=\"#657586\" stroke-width=\"1.6\" stroke-dasharray=\"7 6\"/>\n");
        long interval = (long)Math.ceil(step((double)up+down,8));
        // Keep zero and show each endpoint when there is room for its label.
        double padding = Math.max(up,down)>=1_000_000 ? 103 : 68;
        xTick(out,0,zero,base);
        for (int side : new int[]{-1,1}) {
            long extent = side<0 ? up : down;
            double edge = x(extent*side,up,down);
            if (Math.abs(edge-zero)<padding) continue;
            for (long offset=interval; offset<extent; offset+=interval) {
                double pos = x(side*offset,up,down);
                if (Math.abs(pos-edge)>=padding) xTick(out,side*offset,pos,base);
            }
            xTick(out,side*extent,edge,base);
        }
        out.write("<g text-anchor=\"middle\" font-size=\"18\" fill=\"#182431\">\n"
                +"<text x=\""+(LEFT+SPAN/2)+"\" y=\""+(base+71)+"\">"+X_LABEL+"</text>\n"
                +"<text transform=\"translate(28 "+(top+HEIGHT/2)+") rotate(-90)\">"+Y_LABEL+"</text>\n"
                +"</g>\n");
    }

    private static void xTick(Writer out, long value, double pos, int base) throws IOException {
        out.write("<line x1=\""+pos+"\" x2=\""+pos+"\" y1=\""+base+"\" y2=\""+(base+6)
                +"\" stroke=\"#778694\"/><text x=\""+pos+"\" y=\""+(base+28)
                +"\" text-anchor=\"middle\">"+value+"</text>\n");
    }

    private record Key(int index, String name, String display, int width) {}

    // Conservative width estimates keep the layout independent of the machine's installed fonts.
    private static int textWidth(String name) {
        return name.codePoints().map(c -> {
            if (" .:/,ijltI-".indexOf(c)>=0) return 6;
            if (c>127 || "WwMm@%".indexOf(c)>=0) return 17;
            return Character.isUpperCase(c) ? 12 : 10;
        }).sum();
    }

    private static List<List<Key>> legendRows(List<Series> curves) {
        var rows = new ArrayList<List<Key>>();
        if (curves.size()==1) return rows;
        int used = 0;
        for (int i=0;i<curves.size();i++) {
            String name = curves.get(i).name;
            String label = name;
            if (name.codePointCount(0,name.length())>100 || textWidth(name)>SPAN-65) {
                int end = name.offsetByCodePoints(name.length(),-12);
                int start = name.offsetByCodePoints(0,32);
                label = name.substring(0,start)+"…"+name.substring(end);
            }
            int width = textWidth(label)+64;
            if (rows.isEmpty() || used+width>SPAN) {
                rows.add(new ArrayList<>());
                used=0;
            }
            rows.get(rows.size()-1).add(new Key(i,name,label,width));
            used+=width;
        }
        return rows;
    }

    private static void drawLegend(Writer out, List<List<Key>> rows) throws IOException {
        for (int i=0; i<rows.size(); i++) {
            List<Key> row = rows.get(i);
            int x = LEFT + (SPAN-row.stream().mapToInt(Key::width).sum())/2 + 10;
            int y = 31+i*32;
            for (Key key : row) {
                out.write("<g class=\"legend\"><title>"+esc(key.name)+"</title>"
                        +"<line x1=\""+x+"\" x2=\""+(x+28)+"\" y1=\""+y+"\" y2=\""+y+"\""
                        +stroke(key.index,false)+"/><text x=\""+(x+38)+"\" y=\""+(y+5)+"\">"
                        +esc(key.display)+"</text></g>\n");
                x+=key.width;
            }
        }
    }
}
