/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.Color;
import java.awt.Graphics2D;
import java.awt.image.BufferedImage;
import java.io.BufferedWriter;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Base64;
import java.util.List;
import javax.imageio.ImageIO;

/** All-site scatter with separate rasterized rank layers and searchable SVG axes. */
final class NucfreqNativeFigure {
    private static final int WIDTH = 900, HEIGHT = 160, LEFT = 72, ROW = 252;
    private NucfreqNativeFigure() { }

    static void write(Path dir,List<NucfreqNativeRegions.Region> regions,long[] peaks,
                      boolean freey,double ylim,boolean zero) throws IOException {
        long global = Arrays.stream(peaks).max().orElse(0);
        try (var rows = Files.newBufferedReader(dir.resolve("counts.tsv"));
             BufferedWriter svg = Files.newBufferedWriter(dir.resolve("nucleotide-frequencies.svg"))) {
            rows.readLine();
            svg.write("<svg xmlns='http://www.w3.org/2000/svg' width='1000' height='"+(50L+ROW*(long)regions.size())+"'>\n");
            svg.write("<title>Nucleotide support across assembly positions</title><g font-family='sans-serif' font-size='13'>");
            svg.write("<text x='72' y='20' font-weight='bold'>Nucleotide support across assembly positions</text>"
                    +"<text x='480' y='20'>● Most frequent</text><text x='640' y='20' fill='red'>● Second most frequent</text>");
            for (int group = 0; group < regions.size(); group++) {
                var region = regions.get(group);
                double max = Double.isNaN(ylim) ? Math.max(1,Math.floor(1.05 * (freey ? peaks[group] : global))) : ylim;
                long top = 55L + ROW * (long) group;
                BufferedImage black = new BufferedImage(WIDTH,HEIGHT,BufferedImage.TYPE_INT_ARGB);
                BufferedImage red = new BufferedImage(WIDTH,HEIGHT,BufferedImage.TYPE_INT_ARGB);
                Graphics2D first = black.createGraphics(), second = red.createGraphics();
                try {
                    first.setColor(Color.BLACK);
                    second.setColor(Color.RED);
                    for (int pos = region.start(); pos < region.end(); pos++) {
                        String line = rows.readLine();
                        if (line == null) throw new IOException("Incomplete native count table during plot");
                        String[] cols = line.split("\t",-1);
                        int x = pixel(pos,region.start(),region.end());
                        dot(first,x,Long.parseLong(cols[7]),max);
                        dot(second,x,Long.parseLong(cols[8]),max);
                    }
                    first.drawImage(red,0,0,null);
                } finally {
                    first.dispose();
                    second.dispose();
                }
                svg.write("<g transform='translate(0,"+top+")'><text x='"+LEFT+"' y='-8'>"
                        + escape(region.contig()) + ":" + region.start() + "–" + region.end() + " (end exclusive)</text>");
                var png = new ByteArrayOutputStream();
                ImageIO.write(black,"png",png);
                svg.write("<image x='"+LEFT+"' y='0' width='"+WIDTH+"' height='"+HEIGHT
                        +"' href='data:image/png;base64,"+Base64.getEncoder().encodeToString(png.toByteArray())+"'/>");
                svg.write("<path stroke='black' fill='none' d='M "+LEFT+" 0 V "+HEIGHT+" H "+(LEFT+WIDTH)+"'/>");
                tick(svg,LEFT-8,HEIGHT,"end","0");
                tick(svg,LEFT-8,10,"end",Math.rint(max)==max ? Long.toString((long)max) : Double.toString(max));
                int begin = zero ? 1 : region.start();
                int last = zero ? region.end()-region.start() : region.end()-1;
                tick(svg,LEFT,HEIGHT+19,"start",Integer.toString(begin));
                if (region.end()-region.start()>1) tick(svg,LEFT+WIDTH,HEIGHT+19,"end",Integer.toString(last));
                tick(svg,LEFT+WIDTH/2,HEIGHT+38,"middle",zero ? "Position within region (bp, first = 1)" : "Assembly position (bp, zero-based)");
                svg.write("<text transform='translate(20,80) rotate(-90)' text-anchor='middle'>Aligned reads</text></g>\n");
            }
            svg.write("</g></svg>\n");
        }
    }

    private static int pixel(int pos,int start,int end) {
        if (end-start == 1) return WIDTH/2;
        return (int)Math.round((pos-(double)start) * (WIDTH-1) / (end-start-1));
    }

    private static void dot(Graphics2D layer,int x,long count,double max) {
        if (count > max) return;
        int y = (int)Math.round((1-count/max)*(HEIGHT-1));
        layer.fillOval(x-1,y-1,3,3);
    }

    private static String escape(String value) {
        return value.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;");
    }

    private static void tick(BufferedWriter svg,int x,int y,String anchor,String value) throws IOException {
        svg.write("<text x='"+x+"' y='"+y+"' text-anchor='"+anchor+"'>"+value+"</text>");
    }
}
