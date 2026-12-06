/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.plot;

import de.erichseifert.vectorgraphics2d.VectorGraphics2D;
import de.erichseifert.vectorgraphics2d.svg.SVGProcessor;
import de.erichseifert.vectorgraphics2d.util.PageSize;
import java.awt.BasicStroke;
import java.awt.Color;
import java.awt.Font;
import java.awt.Graphics2D;
import java.awt.RenderingHints;
import java.awt.Shape;
import java.awt.geom.AffineTransform;
import java.awt.geom.Ellipse2D;
import java.awt.geom.Line2D;
import java.awt.geom.Path2D;
import java.awt.geom.Rectangle2D;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import org.knowm.xchart.internal.chartpart.IChart;

/** Venn region labels and weighted UpSet plots for Intervene genomic expression counts. */
public final class IntervenePlots {
    private IntervenePlots() {}

    private static final Color INK = new Color(45, 45, 45);
    private static final Color INTERSECTION_BAR = new Color(0xea5d4e);
    private static final Color SET_BAR = new Color(0x317eab);
    private static final Color[] PALETTE = {new Color(92,192,98), new Color(90,155,212),
        new Color(246,236,86), new Color(241,90,96), new Color(255,117,0), new Color(82,82,190)};

    private record LayoutMark(String kind, int index, double[] coords) {}

    public static void save(Path target, String mode, List<String> names, long[] counts, String order,
                            int ninter, boolean showZero, int widthInches, int heightInches, int dpi,
                            int fontSize, List<Color> colors, String title) throws IOException {
        boolean venn = "venn".equalsIgnoreCase(mode);
        if (!venn && !"upset".equalsIgnoreCase(mode)) throw new IllegalArgumentException("Choose venn or upset");
        if (names.size() < 2 || names.size() > (venn ? 6 : 20) || counts.length != 1 << names.size())
            throw new IllegalArgumentException("Supply one count per membership mask");
        if (widthInches < 1 || heightInches < 1 || dpi < 1 || fontSize < 1 || ninter == 0 || ninter < -1)
            throw new IllegalArgumentException("Invalid Intervene plotting dimensions or intersection limit");
        if (!"freq".equals(order) && !"degree".equals(order)) throw new IllegalArgumentException("Unknown UpSet order");
        for (long count : counts) if (count < 0) throw new IllegalArgumentException("Negative intersection size");
        List<LayoutMark> marks = venn ? loadLayout(names.size()) : List.of();
        String extension = target.getFileName().toString().toLowerCase(Locale.ROOT);
        boolean raster = extension.endsWith(".png");
        if (!raster && !extension.endsWith(".svg") && !extension.endsWith(".pdf"))
            throw new IllegalArgumentException("Use PDF, SVG or PNG for an Intervene plot");
        int width = Math.multiplyExact(widthInches, 72);
        int height = Math.multiplyExact(heightInches, 72);
        int outputWidth = Math.multiplyExact(widthInches, raster ? dpi : 72);
        int outputHeight = Math.multiplyExact(heightInches, raster ? dpi : 72);
        if (raster && (long)outputWidth * outputHeight > 64_000_000L)
            throw new IllegalArgumentException("PNG exceeds 64 million pixels; use vector output or reduce the DPI");
        var chart = new IChart() {
            public int getWidth() { return outputWidth; }
            public int getHeight() { return outputHeight; }
            public String getTitle() { return title == null ? "" : title; }
            public void paint(Graphics2D source, int w, int h) {
                Graphics2D g = (Graphics2D) source.create();
                try {
                    g.scale((double)w / width, (double)h / height);
                    g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
                    g.setColor(Color.WHITE);
                    g.fillRect(0, 0, width, height);
                    g.setFont(new Font(Font.SANS_SERIF, Font.PLAIN, fontSize));
                    double top = getTitle().isBlank() ? 6 : fontSize * 1.8 + 6;
                    if (!getTitle().isBlank()) {
                        g.setColor(INK);
                        center(g, getTitle(), width / 2., top / 2.);
                    }
                    if (venn) drawVenn(g, width, height, top, names, counts, colors, marks);
                    else drawUpSet(g, width, height, top, names, counts, order, ninter, showZero);
                } finally { g.dispose(); }
            }
        };
        if (extension.endsWith(".svg")) {
            // SVGProcessor's page and user units are millimetres. Keep the layout in typographic points.
            var vector = new VectorGraphics2D();
            vector.scale(25.4 / 72., 25.4 / 72.);
            chart.paint(vector, width, height);
            vector.dispose();
            var page = new PageSize(0, 0, widthInches * 25.4, heightInches * 25.4);
            try (var output = Files.newOutputStream(target, StandardOpenOption.CREATE_NEW)) {
                new SVGProcessor().getDocument(vector.getCommands(), page).writeTo(output);
            }
        } else {
            new Plot(chart).save(target);
        }
    }

    private static List<LayoutMark> loadLayout(int sets) throws IOException {
        var resource = IntervenePlots.class.getResourceAsStream("intervene/venn-layout.tsv");
        if (resource == null) throw new IOException("Packaged Intervene region layout is missing");
        var marks = new ArrayList<LayoutMark>();
        try (var reader = new BufferedReader(new InputStreamReader(resource, StandardCharsets.UTF_8))) {
            for (String line; (line = reader.readLine()) != null;) {
                if (line.startsWith("#")) continue;
                String[] fields = line.split("\t");
                if (Integer.parseInt(fields[0]) != sets) continue;
                double[] coords = new double[fields.length - 3];
                for (int i = 0; i < coords.length; i++) coords[i] = Double.parseDouble(fields[i + 3]);
                marks.add(new LayoutMark(fields[1], Integer.parseInt(fields[2]), coords));
            }
        }
        return marks;
    }

    private static void drawVenn(Graphics2D g, int width, int height, double top, List<String> names,
                                 long[] counts, List<Color> colors, List<LayoutMark> marks) {
        int n = names.size();
        double bottom = n == 6 ? .230 : 0, left = n == 6 ? .173 : 0;
        double xRange = n == 6 ? .615 : 1, yRange = n == 6 ? .615 : n == 2 ? .7 : 1;
        double padding = Math.max(12, g.getFont().getSize() * 1.5);
        double scale = Math.min((width - 2 * padding) / xRange, (height - top - 2 * padding) / yRange);
        double x0 = (width - scale * xRange) / 2.;
        double y0 = top + (height - top + scale * yRange) / 2.;
        AffineTransform axes = new AffineTransform();
        axes.translate(x0, y0);
        axes.scale(scale, -scale);
        axes.translate(-left, -bottom);
        Shape oldClip = g.getClip();
        for (LayoutMark mark : marks) {
            double[] c = mark.coords();
            if (mark.kind().equals("ellipse") || mark.kind().equals("triangle")) {
                Shape shape;
                if (mark.kind().equals("ellipse")) {
                    var ellipse = new Ellipse2D.Double(c[0] - c[2]/2, c[1] - c[3]/2, c[2], c[3]);
                    shape = AffineTransform.getRotateInstance(Math.toRadians(c[4]), c[0], c[1]).createTransformedShape(ellipse);
                } else {
                    var path = new Path2D.Double();
                    path.moveTo(c[0], c[1]); path.lineTo(c[2], c[3]); path.lineTo(c[4], c[5]); path.closePath();
                    shape = path;
                }
                Color base = color(colors, mark.index());
                g.clip(new Rectangle2D.Double(x0, y0 - scale * yRange, scale * xRange, scale * yRange));
                g.setColor(new Color(base.getRed(), base.getGreen(), base.getBlue(), 82));
                Shape output = axes.createTransformedShape(shape);
                g.fill(output);
                g.setColor(base.darker());
                g.setStroke(new BasicStroke(.7f));
                g.draw(output);
                g.setClip(oldClip);
            } else {
                boolean name = mark.kind().equals("name");
                String label = name ? names.get(mark.index()) : Long.toString(counts[mark.index()]);
                g.setColor(name ? color(colors, mark.index()).darker() : INK);
                center(g, label, x0 + (c[0]-left)*scale, y0 - (c[1]-bottom)*scale);
            }
        }
    }

    private static Color color(List<Color> colors, int index) {
        return colors != null && index < colors.size() ? colors.get(index) : PALETTE[index];
    }

    private static void center(Graphics2D g, String text, double x, double y) {
        var fm = g.getFontMetrics();
        g.drawString(text, (float)(x - fm.stringWidth(text)/2.), (float)(y + (fm.getAscent()-fm.getDescent())/2.));
    }

    private static void drawUpSet(Graphics2D g, int width, int height, double top, List<String> names,
                                  long[] counts, String order, int limit, boolean showZero) {
        int n = names.size();
        long[] totals = new long[n];
        var sets = new ArrayList<Integer>();
        for (int i = 0; i < n; i++) sets.add(i);
        var masks = new ArrayList<Integer>();
        for (int m = 1; m < counts.length; m++) {
            if (counts[m] > 0 || showZero) masks.add(m);
            if (counts[m] == 0) continue;
            for (int i = 0; i < n; i++) if (contains(m, i, n))
                totals[i] = Math.addExact(totals[i], counts[m]);
        }
        sets.sort(Comparator.comparingLong((Integer i) -> totals[i]).reversed());
        // Positive rows originate in plyr::count order. Empty combinations are appended by R's expand.grid.
        Comparator<Integer> priority = "degree".equals(order)
                ? Comparator.comparingInt(Integer::bitCount) : Comparator.comparingLong(m -> counts[m]);
        masks.sort(priority.reversed().thenComparingInt(m -> counts[m] > 0 ? 0 : 1)
                .thenComparingInt(m -> displayOrder(m, sets, n, counts[m] == 0)));
        List<Integer> shown = limit < 0 ? masks : masks.subList(0, Math.min(limit, masks.size()));

        int requestedSize = g.getFont().getSize();
        double left = Math.max(62, width * .27), right = width - 6;
        double matrixTop = top + (height - top) * .62, bottom = height - 8;
        double row = (bottom - matrixTop) / n;
        double col = (right - left) / Math.max(1, shown.size());
        float labelSize = (float)Math.max(2., Math.min(requestedSize, row * .60));
        g.setFont(g.getFont().deriveFont(labelSize));
        double labelWidth = 0;
        for (String name : names) labelWidth = Math.max(labelWidth, g.getFontMetrics().stringWidth(name));
        double labelX = left - 5, barsEnd = Math.max(14, labelX - labelWidth - 5);
        long maxSet = Math.max(1, totals[sets.get(0)]);
        long maxCount = Math.max(1, shown.stream().mapToLong(m -> counts[m]).max().orElse(1));
        double base = matrixTop - 7, head = top + labelSize * 2.3;
        g.setColor(INK);
        center(g, "No. of Intersections", (left + right) / 2, top + labelSize / 2);
        center(g, "Set size", barsEnd / 2, matrixTop - labelSize);
        // Both bar panels have independent count scales. Tick labels remain meaningful when
        // the complete expression margins exceed the number of rows in any input BED.
        float tickSize = Math.min(labelSize, 8);
        g.setFont(g.getFont().deriveFont(tickSize));
        g.setStroke(new BasicStroke(.5f));
        g.draw(new Line2D.Double(left, head, left, base));
        for (long value : maxCount > 1 ? new long[] {0, maxCount / 2, maxCount} : new long[] {0, 1}) {
            double y = base - (base - head) * value / maxCount;
            g.draw(new Line2D.Double(left - 2, y, left, y));
            String tick = Long.toString(value);
            g.drawString(tick, (float)(left - 3 - g.getFontMetrics().stringWidth(tick)), (float)(y + tickSize / 3));
        }
        g.draw(new Line2D.Double(6, bottom, barsEnd, bottom));
        g.drawString(Long.toString(maxSet), 6, (float)(bottom + tickSize * .85));
        g.drawString("0", (float)(barsEnd - g.getFontMetrics().stringWidth("0")), (float)(bottom + tickSize * .85));
        g.setFont(g.getFont().deriveFont(labelSize));
        for (int r = 0; r < n; r++) {
            int i = sets.get(r);
            double y = bottom - (r + .5) * row;
            if (r % 2 == 1) {
                g.setColor(new Color(243, 243, 243));
                g.fill(new Rectangle2D.Double(left, y-row/2, right-left, row));
            }
            g.setColor(INK);
            float baseline = (float)(y + (g.getFontMetrics().getAscent()-g.getFontMetrics().getDescent())/2.);
            g.drawString(names.get(i), (float)(labelX-g.getFontMetrics().stringWidth(names.get(i))), baseline);
            double size = (barsEnd - 6) * totals[i] / maxSet;
            g.setColor(SET_BAR);
            g.fill(new Rectangle2D.Double(barsEnd - size, y - .23*row, size, .46*row));
        }
        double radius = Math.min(col * .32, row * .28);
        int maxLabelWidth = Math.max(1, g.getFontMetrics().stringWidth(Long.toString(maxCount)));
        float numberSize = (float)Math.max(1., labelSize * Math.min(1., .85 * col / maxLabelWidth));
        g.setFont(g.getFont().deriveFont(numberSize));
        for (int c = 0; c < shown.size(); c++) {
            int mask = shown.get(c);
            double x = left + (c+.5)*col, barHeight = (base-head)*counts[mask]/maxCount;
            g.setColor(INTERSECTION_BAR);
            g.fill(new Rectangle2D.Double(x-.38*col, base-barHeight, .76*col, barHeight));
            String number = Long.toString(counts[mask]);
            center(g, number, x, base-barHeight-numberSize*.7);
            double firstY = Double.NaN, lastY = Double.NaN;
            for (int r = 0; r < n; r++) {
                double y = bottom - (r + .5) * row;
                boolean included = contains(mask, sets.get(r), n);
                if (included) {
                    if (Double.isNaN(firstY)) firstY = y;
                    lastY = y;
                }
                g.setColor(included ? INK : new Color(212, 212, 212));
                g.fill(new Ellipse2D.Double(x-radius,y-radius,2*radius,2*radius));
            }
            if (!Double.isNaN(firstY)) {
                g.setColor(INK); g.setStroke(new BasicStroke((float)Math.min(2., radius)));
                g.draw(new Line2D.Double(x, firstY, x, lastY));
            }
        }
    }

    private static boolean contains(int mask, int set, int n) { return (mask & (1 << (n - set - 1))) != 0; }

    private static int displayOrder(int mask, List<Integer> sets, int n, boolean empty) {
        int key = 0;
        for (int i = 0; i < n; i++) {
            int index = sets.get(empty ? n - i - 1 : i);
            key = (key << 1) | (contains(mask, index, n) ? 1 : 0);
        }
        return key;
    }
}
