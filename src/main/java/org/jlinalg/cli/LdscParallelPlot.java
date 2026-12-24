/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.LdscParallel.Retention;

/** One row per simulation model. The second panel directly shows the retention rule. */
final class LdscParallelPlot {
    private LdscParallelPlot() {}

    record Row(String mode, double[] observed, Retention comparison) {}

    static void write(Path dir, List<Row> rows, double percentile, int replicates) throws IOException {
        int height=122+rows.size()*288;
        try (var writer=Files.newBufferedWriter(dir.resolve("scree.svg"))) {
            Formatter f=new Formatter(writer,Locale.ROOT);
            f.format("""
                    <svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1080 %d" width="1080" height="%d" role="img">
                    <title>Parallel analysis of genetic covariance</title>
                    <desc>Observed and simulated eigenvalues by rank with differences and first crossings</desc>
                    <style>text{font:14px sans-serif;fill:#203349}.title{font:bold 24px sans-serif}.head{font:bold 16px sans-serif}.sub{fill:#54687a}.axis{font-size:12px;fill:#415268}</style>
                    <rect width="100%%" height="100%%" fill="#f8fafb"/>
                    <text class="title" x="28" y="36">Parallel analysis</text>
                    <text class="sub" x="28" y="62">%d simulations per model · percentile %.6g · horizontal axis shows rank</text>
                    <text class="head" x="30" y="94">Eigenvalues</text>
                    <text class="head" x="564" y="94">Observed minus simulated threshold</text>
                    """,height,height,replicates,percentile*100);
            for (int i=0;i<2;i++) {
                int x=180+i*135;
                f.format("<path stroke='%s' stroke-width='3' d='M%d 89h22'/><text x='%d' y='94'>%s</text>%n",
                        i==0 ? "#086766" : "#b45309",x,x+28,i==0 ? "Observed" : "Threshold");
            }
            int y=110;
            for (Row row:rows) {
                double[] a=row.observed,b=row.comparison.thresholds(),diff=new double[a.length];
                for (int j=0;j<a.length;j++) diff[j]=a[j]-b[j];
                int first=row.comparison.beforeFirstBelow(),last=row.comparison.lastAbove();
                String model=row.mode.startsWith("FA_") ? "MINRES" : "PCA";
                String errors=row.mode.endsWith("DIAGONAL") ? "diagonal V" : "full V";
                f.format("<g transform='translate(0,%d)'><rect x='16' width='1048' height='274' rx='8' fill='white'/>%n",y);
                f.format("<text class='head' x='30' y='26'>%s · %s</text>%n",model,errors);
                f.format("<text x='564' y='26'>Before first below = %s    ·    Last above = %s</text>%n",
                        first<0 ? "Inf" : first,last<0 ? "NA" : last);
                graph(f,90,a,b,-1);
                graph(f,615,diff,null,first);
                f.format("</g>%n");
                y+=288;
            }
            f.format("</svg>%n");
            f.flush();
            if (f.ioException()!=null) throw f.ioException();
        }
    }

    private static void graph(Formatter f,int left,double[] a,double[] b,int first) {
        double scale=0;
        for (int i=0;i<a.length;i++) {
            scale=Math.max(scale,Math.abs(a[i]));
            if (b!=null) scale=Math.max(scale,Math.abs(b[i]));
        }
        if (scale==0) scale=1;
        double lo=0,hi=0;
        for (int i=0;i<a.length;i++) {
            lo=Math.min(lo,a[i]/scale);
            hi=Math.max(hi,a[i]/scale);
            if (b!=null) {
                lo=Math.min(lo,b[i]/scale);
                hi=Math.max(hi,b[i]/scale);
            }
        }
        if (hi==lo) hi=1;
        double step=420.0/(a.length-1);
        for (int j=0;j<5;j++) {
            int y=53+j*45;
            f.format("<path stroke='#dee7ec' d='M%d %dh420'/><text class='axis' x='%d' y='%d' text-anchor='end'>%.3g</text>%n",
                    left,y,left-8,y+4,scale*(hi-(hi-lo)*j/4));
        }
        f.format("<path stroke='#6a7c8c' d='M%d %.2fh420'/>%n",left,53+180*hi/(hi-lo));
        if (first>=0) f.format("<path stroke='#883966' stroke-dasharray='5 4' d='M%.2f 45v193'/>%n",
                left+step*Math.max(0,first-.5));
        for (int series=0;series<(b==null ? 1 : 2);series++) {
            String color=b==null ? "#385ca0" : series==0 ? "#086766" : "#b45309";
            double[] values=series==0 ? a : b;
            StringJoiner line=new StringJoiner(" ");
            for (int i=0;i<a.length;i++) {
                double x=left+step*i,y=53+180*(hi-values[i]/scale)/(hi-lo);
                line.add(String.format(Locale.ROOT,"%.2f,%.2f",x,y));
                f.format("<circle cx='%.2f' cy='%.2f' r='3.7' fill='%s'><title>Rank %d, %.9g</title></circle>%n",
                        x,y,color,i+1,values[i]);
                if (series==0) f.format("<text class='axis' x='%.2f' y='255' text-anchor='middle'>%d</text>%n",x,i+1);
            }
            f.format("<polyline fill='none' stroke='%s' stroke-width='2' points='%s'/>%n",color,line);
        }
    }
}
