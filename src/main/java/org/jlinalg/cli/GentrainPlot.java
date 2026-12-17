/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;

/** One normalized theta/R scatter plot per selected locus. */
final class GentrainPlot {
    private GentrainPlot() {}
    private static final int LEFT=80, TOP=55, WIDTH=540, HEIGHT=325;
    private static String color(GentrainReview.Call c) {
        return switch(c) {
            case AA -> "#0072b2"; case AB -> "#009e73"; case BB -> "#d55e00";
            case NC -> "#555555"; case UNREPORTED -> "#92709e";
        };
    }
    private static double x(double theta) {return LEFT+theta*WIDTH;}
    private static double y(double r,double max) {return TOP+(1-r/max)*HEIGHT;}
    static void write(Path path,String marker,GentrainReview.Locus locus) throws IOException {
        double max=0;
        for (var point:locus.points.values()) if (point.plottable()) max=Math.max(max,point.r());
        for (var center:locus.centers.values()) max=Math.max(max,center.r());
        if (max==0) max=1;
        try (var w=Files.newBufferedWriter(path)) {
            String title=ComplexHeatmapSvg.esc(marker);
            w.write("<svg xmlns='http://www.w3.org/2000/svg' width='680' height='490' viewBox='0 0 680 490' role='img'>\n");
            w.write("<title>"+title+" genotype clusters</title><rect width='680' height='490' fill='white'/>\n");
            w.write("<g font-family='sans-serif' fill='#203040'><text x='80' y='32' font-size='19'>"+title+"</text>\n");
            for (int i=0;i<=4;i++) {
                double fraction=i/4.0,xx=x(fraction),yy=y(fraction,1);
                w.write("<path d='M "+LEFT+" "+yy+" h "+WIDTH+" M "+xx+" "+TOP+" v "+HEIGHT+"' fill='none' stroke='#d9e0e4'/>\n");
                w.write("<text x='"+xx+"' y='402' text-anchor='middle'>"+fraction+"</text>");
                w.write("<text x='69' y='"+(yy+4)+"' text-anchor='end'>"+String.format(Locale.ROOT,"%.3g",fraction*max)+"</text>\n");
            }
            w.write("<text x='350' y='431' text-anchor='middle'>Normalized theta</text>");
            w.write("<text transform='translate(19 221) rotate(-90)' text-anchor='middle'>Normalized R</text>\n");
            var seen=java.util.EnumSet.noneOf(GentrainReview.Call.class);
            for (var row:locus.points.entrySet()) {
                var p=row.getValue();if (!p.plottable()) continue;
                seen.add(p.call());
                w.write("<circle class='sample' cx='"+x(p.theta())+"' cy='"+y(p.r(),max)+"' r='2.9' opacity='0.65' fill='"+color(p.call())+"'>");
                w.write("<title>"+ComplexHeatmapSvg.esc(row.getKey())+" "+p.call()+"</title></circle>\n");
            }
            for (var row:locus.centers.entrySet()) {
                var c=row.getValue();double xx=x(c.theta()),yy=y(c.r(),max);
                seen.add(row.getKey());
                w.write("<path class='model-center' d='M "+(xx-6)+" "+yy+" h 12 M "+xx+" "+(yy-6)+" v 12' ");
                w.write("fill='none' stroke='"+color(row.getKey())+"' stroke-width='3'><title>Fitted "+row.getKey()+" center, n="+c.count()+"</title></path>\n");
            }
            int pos=LEFT;
            for (var c:seen) {
                w.write("<circle cx='"+pos+"' cy='458' r='4' fill='"+color(c)+"'/><text x='"+(pos+8)+"' y='462' font-size='12'>"+c+"</text>");pos+=c==GentrainReview.Call.UNREPORTED?101:50;
            }
            if (!locus.centers.isEmpty()) w.write("<text x='"+pos+"' y='462' font-size='12'>+ fitted center</text>");
            w.write("</g></svg>\n");
        }
    }
}
