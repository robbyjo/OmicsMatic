/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import org.jlinalg.cli.MatplotlibQtlDiscovery.Point;

final class MatplotlibDiscoverySvg {
    private static final int LEFT=70, RIGHT=686, TOP=52, BOTTOM=375;

    static void write(Path file, String title, Point[] points) throws IOException {
        try (var w=Files.newBufferedWriter(file)) {
            w.write("<svg xmlns=\"http://www.w3.org/2000/svg\" role=\"img\" viewBox=\"0 0 770 455\" font-family=\"sans-serif\" font-size=\"12\">\n");
            w.write("<title>"+MatplotlibNativeFigure.escape(title)+"</title><desc>Fraction of tested features whose minimum P value is strictly below each threshold. Shading shows bounds on incomplete counts.</desc>\n");
            w.write("<rect width=\"770\" height=\"455\" fill=\"white\"/>\n");
            text(w,LEFT,27,title,"start");
            for (int i=0;i<=5;i++) {
                double fraction=i/5.0;
                double y=y(fraction);
                w.write("<path stroke=\"#e1e1e1\" d=\"M "+LEFT+" "+y+" H "+RIGHT+"\"/>\n");
                text(w,LEFT-8,y+4,String.format(Locale.ROOT,"%.1f",fraction),"end");
            }
            double max=points[points.length-1].exponent();
            int increment=(int)Math.max(1,Math.ceil(max/20));
            for (int i=0;i<=max;i+=increment) {
                double x=LEFT+i*(RIGHT-LEFT)/max;
                w.write("<path stroke=\"black\" d=\"M "+x+" "+BOTTOM+" v 4\"/>\n");
                text(w,x,BOTTOM+20,Integer.toString(i),"middle");
            }
            boolean bounded=false;
            StringBuilder low=new StringBuilder(), upper=new StringBuilder();
            for (int i=0;i<points.length;i++) {
                var point=points[i];
                double x=LEFT+point.exponent()*(RIGHT-LEFT)/max;
                low.append(i==0 ? "M " : " L ").append(x).append(' ').append(y(point.lowFraction()));
                var reverse=points[points.length-1-i];
                upper.append(" L ").append(LEFT+reverse.exponent()*(RIGHT-LEFT)/max).append(' ').append(y(reverse.highFraction()));
                bounded |= point.lower()!=point.upper();
            }
            if (bounded) {
                w.write("<path id=\"bounds\" fill=\"#dae6ef\" d=\""+low+upper+" Z\"/>\n");
                text(w,LEFT,445,"Shading spans the possible discovery fraction for incompletely reported thresholds.","start");
            }
            long n=points[0].tested();
            for (long count:new long[]{1000,2000}) if (count<n) {
                double y=y((double)count/n);
                w.write("<path stroke=\"#666\" stroke-dasharray=\"2 4\" d=\"M "+LEFT+" "+y+" H "+RIGHT+"\"/>\n");
                text(w,RIGHT+5,y+4,"n="+count,"start");
            }
            w.write("<path id=\"discovery\" stroke=\"#111\" stroke-width=\"2\" fill=\"none\" d=\""+low+"\"/>\n");
            w.write("<path d=\"M "+LEFT+" "+TOP+" V "+BOTTOM+" H "+RIGHT+"\" fill=\"none\" stroke=\"black\"/>\n");
            text(w,RIGHT+5,TOP+4,"n="+n,"start");
            text(w,(LEFT+RIGHT)/2,BOTTOM+45,"−log₁₀(P threshold)","middle");
            w.write("<text text-anchor=\"middle\" transform=\"translate(17 215) rotate(-90)\">Fraction of tested features</text>\n</svg>\n");
        }
    }
    private static double y(double fraction) {return BOTTOM-fraction*(BOTTOM-TOP);}
    private static void text(BufferedWriter w,double x,double y,String value,String anchor) throws IOException {
        w.write("<text x=\""+x+"\" y=\""+y+"\" text-anchor=\""+anchor+"\">"+MatplotlibNativeFigure.escape(value)+"</text>\n");
    }
    private MatplotlibDiscoverySvg() {}
}
