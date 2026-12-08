/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.Color;
import java.awt.Font;
import java.awt.Graphics2D;
import java.awt.RenderingHints;
import java.awt.geom.Line2D;
import java.awt.image.BufferedImage;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.Locale;
import javax.imageio.ImageIO;

/** Draws both axis trees on the exact centers of the displayed heatmap cells. */
final class SeabornHeatmapImage {
    private SeabornHeatmapImage() {}

    static void draw(Path png, SeabornHeatmap.Matrix matrix, SeabornLinkage.Tree rowTree,
            SeabornLinkage.Tree colTree, double min, double max, String palette, int width, int height,
            String title) throws IOException {
        Color[] colors = palette(palette);
        BufferedImage image = new BufferedImage(width,height,BufferedImage.TYPE_INT_RGB);
        Graphics2D g = image.createGraphics();
        try {
            g.setColor(Color.WHITE); g.fillRect(0,0,width,height);
            g.setRenderingHint(RenderingHints.KEY_ANTIALIASING,RenderingHints.VALUE_ANTIALIAS_ON);
            g.setFont(new Font(Font.SANS_SERIF,Font.PLAIN,12));
            int left = rowTree.merges().length == 0 ? 28 : Math.max(60,width/6);
            int titlePad = title.isEmpty() ? 0 : 24;
            int top = (colTree.merges().length == 0 ? 14 : Math.max(50,height/7)) + titlePad;
            int right = width - Math.min(180,width/4), bottom = height - Math.min(150,height/5);
            int[] rows = rowTree.order(), cols = colTree.order();
            double w = (right-left)/(double)cols.length, h = (bottom-top)/(double)rows.length;
            for (int i = 0; i < rows.length; i++) {
                int y = top + (int)Math.round(i*h), yEnd = top + (int)Math.round((i+1)*h);
                if (yEnd == y) continue;
                for (int j = 0; j < cols.length; j++) {
                    double value = matrix.values()[rows[i]][cols[j]];
                    if (Double.isNaN(value)) continue;
                    double fraction = min == max ? 0 : (value-min)/(max-min);
                    g.setColor(colors[Math.max(0,Math.min(255,(int)(fraction*256)))]);
                    int x = left+(int)Math.round(j*w);
                    g.fillRect(x,y,left+(int)Math.round((j+1)*w)-x,yEnd-y);
                }
            }
            g.setColor(new Color(55,55,55));
            tree(g,rowTree,left,top,h,left-10,true);
            tree(g,colTree,top,left,w,top-titlePad-10,false);
            if (!title.isEmpty()) {
                g.setFont(g.getFont().deriveFont(Font.BOLD,15f));
                g.drawString(fit(g,title,width-20),left,19);
                g.setFont(g.getFont().deriveFont(Font.PLAIN,12f));
            }
            int rowStride = Math.max(1,(int)Math.ceil(15/h));
            for (int i = 0; i < rows.length; i += rowStride)
                g.drawString(fit(g,matrix.rows().get(rows[i]),width-right-10),right+5,(int)(top+(i+.5)*h+4));
            int colStride = Math.max(1,(int)Math.ceil(15/w));
            for (int i = 0; i < cols.length; i += colStride) {
                var old = g.getTransform();
                g.translate(left+(i+.5)*w,bottom+6); g.rotate(Math.PI/2);
                g.drawString(fit(g,matrix.columns().get(cols[i]),height-bottom-36),0,4);
                g.setTransform(old);
            }
            int bar = Math.max(65,(right-left)/3), y = height-23;
            for (int i = 0; i < bar; i++) {
                g.setColor(colors[Math.min(255,(int)(256.0*i/bar))]);
                g.fillRect(left+i,y,1,8);
            }
            g.setColor(Color.DARK_GRAY);
            g.setFont(g.getFont().deriveFont(10f));
            g.drawString(String.format(Locale.ROOT,"%.4g",min),left,y+20);
            String end = String.format(Locale.ROOT,"%.4g",max);
            g.drawString(end,left+bar-g.getFontMetrics().stringWidth(end),y+20);
        } finally { g.dispose(); }
        if (!ImageIO.write(image,"png",png.toFile())) throw new IOException("PNG writer unavailable.");
    }

    private static String fit(Graphics2D g,String text,int pixels) {
        if (g.getFontMetrics().stringWidth(text) <= pixels) return text;
        int end = 0;
        while (end < text.length() && g.getFontMetrics().stringWidth(text.substring(0,end+1)+"…") <= pixels) end++;
        return text.substring(0,end)+"…";
    }

    private static void tree(Graphics2D g, SeabornLinkage.Tree tree, int edge, int first,
            double cellSize, int extent, boolean row) {
        var merges = tree.merges();
        if (merges.length == 0) return;
        int n = tree.order().length;
        double[] along = new double[2*n-1], depth = new double[2*n-1];
        for (int i = 0; i < n; i++) { along[tree.order()[i]] = first+(i+.5)*cellSize; depth[i] = edge; }
        double max = merges[merges.length-1].height();
        for (int k = 0; k < merges.length; k++) {
            var m = merges[k];
            int l=m.left(), r=m.right(), node=n+k;
            along[node] = (along[l]+along[r])/2;
            depth[node] = edge-(max>0 ? extent*m.height()/max : 0);
            line(g,row,depth[l],along[l],depth[node],along[l]);
            line(g,row,depth[node],along[l],depth[node],along[r]);
            line(g,row,depth[node],along[r],depth[r],along[r]);
        }
    }
    private static void line(Graphics2D g,boolean row,double d1,double a1,double d2,double a2) {
        g.draw(row ? new Line2D.Double(d1,a1,d2,a2) : new Line2D.Double(a1,d1,a2,d2));
    }

    private static Color[] palette(String requested) throws IOException {
        boolean reverse = requested.endsWith("_r");
        String name = reverse ? requested.substring(0,requested.length()-2) : requested;
        var stream = SeabornHeatmapImage.class.getResourceAsStream("/org/jlinalg/seaborn/palettes.tsv");
        if (stream == null) throw new IOException("Missing packaged color table. Rebuild the complete OmicsMatic JAR.");
        try (var in = new BufferedReader(new InputStreamReader(stream,StandardCharsets.UTF_8))) {
            for (String line; (line=in.readLine()) != null;) {
                String[] fields = line.split("\t",2);
                if (!fields[0].equals(name)) continue;
                Color[] colors = new Color[256];
                for (int i=0; i<256; i++) colors[reverse ? 255-i : i] =
                        new Color(Integer.parseInt(fields[1].substring(6*i,6*i+6),16));
                return colors;
            }
        }
        throw new IllegalArgumentException("Unknown --cmap '"+requested+"'. See seaborn --help for supported maps.");
    }
}
