/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import org.jlinalg.plot.PheatmapPreparation;

final class PheatmapSvg {
    record Style(String title, boolean rowLabels, boolean colLabels, boolean numbers, boolean legend,
                 double cellWidth, double cellHeight, int angle) {
        static Style from(Map<String,String> opts) throws IOException {
            double w = FollowupSupport.number(opts,"cellwidth",18), h = FollowupSupport.number(opts,"cellheight",18);
            if (!(w > 0 && h > 0 && Double.isFinite(w) && Double.isFinite(h)))
                throw new IOException("Cell sizes must be finite positive numbers");
            int angle = switch (opts.getOrDefault("angle-col","270")) {
                case "0" -> 0; case "45" -> 45; case "90" -> 90; case "270" -> 270; case "315" -> 315;
                default -> throw new IOException("--angle-col accepts 0, 45, 90, 270 or 315");
            };
            return new Style(opts.getOrDefault("title",""), FollowupSupport.bool(opts,"show-rownames",true),
                    FollowupSupport.bool(opts,"show-colnames",true), FollowupSupport.bool(opts,"display-numbers",false),
                    FollowupSupport.bool(opts,"legend",true), w, h, angle);
        }
    }

    static void write(Path destination, Style style, List<String> rows, List<String> cols,
                      PheatmapPreparation.Result result) throws IOException {
        final double treeSpace = 62, margin = 12;
        double labelWidth = style.colLabels ? labelSpace(cols) : 0;
        double leftLabelRoom = switch (style.angle) {case 45 -> labelWidth*0.72; case 0 -> labelWidth/2; default -> 0;};
        double rightLabelRoom = switch (style.angle) {case 315 -> labelWidth*0.72; case 0 -> labelWidth/2; default -> 0;};
        double left = margin + leftLabelRoom + (result.rowTree() == null ? 0 : treeSpace);
        double top = margin + (style.title.isEmpty() ? 0 : 26) + (result.columnTree() == null ? 0 : treeSpace);
        double right = left + cols.size()*style.cellWidth, bottom = top + rows.size()*style.cellHeight;
        double legendX = right + (style.rowLabels ? labelSpace(rows) : 0) + margin;
        double width = Math.max(legendX + (style.legend ? 135 : 0) + margin, labelSpace(List.of(style.title)) + 2*margin);
        width = Math.max(width, right + rightLabelRoom + margin);
        double height = Math.max(bottom + (style.colLabels ? labelSpace(cols) : 0), top + (style.legend ? 150 : 0)) + margin;
        if (!Double.isFinite(width) || !Double.isFinite(height)) throw new IOException("Requested plot dimensions overflow");
        try (var w = Files.newBufferedWriter(destination)) {
            var svg = new PheatmapSvg(w);
            w.write("<svg xmlns=\"http://www.w3.org/2000/svg\" role=\"img\" font-family=\"sans-serif\" font-size=\"12\" viewBox=\"0 0 "
                    +width+" "+height+"\" width=\""+width+"\" height=\""+height+"\">\n");
            w.write("<title>"+ComplexHeatmapSvg.esc(style.title.isEmpty() ? "Heatmap" : style.title)+"</title>\n");
            w.write("<desc>"+rows.size()+" rows and "+cols.size()+" columns. Ordered values and colors accompany this figure.</desc>\n");
            svg.rect(0,0,width,height,"#FFFFFF");
            if (!style.title.isEmpty()) svg.text(margin,23,style.title);
            svg.tree(result.rowTree(),true,left,top,style.cellHeight,treeSpace);
            svg.tree(result.columnTree(),false,left,top,style.cellWidth,treeSpace);
            if (Math.min(style.cellWidth,style.cellHeight) >= 3)
                w.write("<style>#matrix rect { stroke: #999999; stroke-width: 0.5px; }</style>\n");
            w.write("<g id=\"matrix\">\n");
            double[][] values = result.values();
            String[][] colors = result.colors();
            for (int i = 0; i < rows.size(); i++) for (int j = 0; j < cols.size(); j++) {
                double x = left+j*style.cellWidth, y = top+i*style.cellHeight;
                svg.rect(x,y,style.cellWidth,style.cellHeight,colors[i][j]);
                if (style.numbers) {
                    String num = Double.isNaN(values[i][j]) ? "NA" : String.format(Locale.ROOT,"%.2f",values[i][j]);
                    w.write("<text x=\""+(x+style.cellWidth/2)+"\" y=\""+(y+style.cellHeight/2)
                            +"\" text-anchor=\"middle\" dominant-baseline=\"central\" font-size=\""
                            +Math.min(10,style.cellHeight*0.8)+"\" fill=\"#4D4D4D\">"+num+"</text>\n");
                }
            }
            w.write("</g>\n");
            if (style.rowLabels) for (int i = 0; i < rows.size(); i++)
                svg.text(right+5,top+(i+0.5)*style.cellHeight+4,rows.get(i));
            if (style.colLabels) {
                String anchor = switch (style.angle) {case 45, 90 -> "end"; case 0 -> "middle"; default -> "start";};
                int rotation = style.angle > 180 ? 360-style.angle : -style.angle;
                for (int j = 0; j < cols.size(); j++)
                    w.write("<text text-anchor=\""+anchor+"\" transform=\"translate("+(left+(j+0.5)*style.cellWidth)+" "+(bottom+12)
                            +") rotate("+rotation+")\">"+ComplexHeatmapSvg.esc(cols.get(j))+"</text>\n");
            }
            if (style.legend) svg.legend(legendX,top,result.breaks(),result.palette());
            w.write("</svg>\n");
        }
    }

    private final BufferedWriter writer;
    private PheatmapSvg(BufferedWriter writer) { this.writer = writer; }
    private static double labelSpace(List<String> labels) {
        return 10 + labels.stream().mapToInt(s -> s.codePointCount(0,s.length())).max().orElse(0)*8.5;
    }
    private void rect(double x, double y, double width, double height, String color) throws IOException {
        writer.write("<rect x=\""+x+"\" y=\""+y+"\" width=\""+width+"\" height=\""+height+"\" fill=\""+color+"\"/>\n");
    }
    private void text(double x, double y, String label) throws IOException {
        writer.write("<text x=\""+x+"\" y=\""+y+"\">"+ComplexHeatmapSvg.esc(label)+"</text>\n");
    }
    private void tree(PheatmapPreparation.Tree tree, boolean rowAxis, double left, double top,
                      double cell, double space) throws IOException {
        if (tree == null) return;
        int[] order = tree.order();
        int n = order.length;
        double[] position = new double[2*n-1], depth = new double[2*n-1];
        for (int k = 0; k < n; k++) position[order[k]] = (k+0.5)*cell;
        int[][] joins = tree.merge();
        double[] heights = tree.height();
        double max = Arrays.stream(heights).max().orElse(0);
        writer.write("<g id=\""+(rowAxis ? "row-tree" : "column-tree")+"\" stroke=\"#444444\" fill=\"none\">\n");
        for (int k = 0; k < joins.length; k++) {
            int a = node(joins[k][0],n), b = node(joins[k][1],n), parent = n+k;
            depth[parent] = max > 0 ? heights[k]/max*(space-6) : 0;
            position[parent] = (position[a]+position[b])/2;
            String path = rowAxis
                    ? "M "+(left-depth[a])+" "+(top+position[a])+" H "+(left-depth[parent])+" V "+(top+position[b])+" H "+(left-depth[b])
                    : "M "+(left+position[a])+" "+(top-depth[a])+" V "+(top-depth[parent])+" H "+(left+position[b])+" V "+(top-depth[b]);
            writer.write("<path d=\""+path+"\"/>\n");
        }
        writer.write("</g>\n");
    }
    private static int node(int mergeId, int leaves) {
        return mergeId < 0 ? -mergeId-1 : leaves+mergeId-1;
    }
    private void legend(double x, double y, double[] breaks, String[] colors) throws IOException {
        double[] finite = Arrays.stream(breaks).filter(Double::isFinite).toArray();
        double height = 140;
        if (finite.length < 2) {
            for (int i = 0; i < colors.length; i++) {
                rect(x,y+18*i,14,14,colors[i]);
                text(x+20,y+18*i+11,PheatmapNative.number(breaks[i])+" … "+PheatmapNative.number(breaks[i+1]));
            }
            return;
        }
        double low = finite[0], high = finite[finite.length-1];
        for (int i = 0; i < colors.length; i++) {
            double begin = Math.max(low,breaks[i]), end = Math.min(high,breaks[i+1]);
            if (end <= begin) continue;
            double a = fraction(begin,low,high), b = fraction(end,low,high);
            rect(x,y+height*(1-b),14,height*(b-a),colors[i]);
        }
        text(x+20,y+9,String.format(Locale.ROOT,"%.4g",high));
        text(x+20,y+height,String.format(Locale.ROOT,"%.4g",low));
    }
    private static double fraction(double value, double min, double max) {
        if (Double.isFinite(max-min)) return (value-min)/(max-min);
        return (value*0.5-min*0.5)/(max*0.5-min*0.5);
    }
}
