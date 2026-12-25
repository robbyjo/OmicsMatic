/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.Color;
import java.awt.RenderingHints;
import java.awt.geom.Ellipse2D;
import java.awt.image.BufferedImage;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Base64;
import java.util.Locale;
import javax.imageio.ImageIO;

/** Self-contained SVG for a regular MASS kde2d grid. The input arrays stay in data coordinates. */
final class MassKdePlot {
    private static final int LEFT = 150, TOP = 120, WIDTH = 650, HEIGHT = 480;
    private static final int RIGHT = LEFT + WIDTH, BOTTOM = TOP + HEIGHT, KEY = RIGHT + 64;
    private static final String INK = "#152d40", MUTED = "#476075";
    // Uniformly spaced viridis samples. The raster and SVG key interpolate the same sRGB values.
    private static final int[] COLORS = {0x440154, 0x482475, 0x414487, 0x355f8d, 0x2a788e,
            0x21918c, 0x22a884, 0x44bf70, 0x7ad151, 0xbddf26, 0xfde725};
    private final StringBuilder svg = new StringBuilder();

    private MassKdePlot() {}

    static void write(Path path, String group, double[] gx, double[] gy, double[][] z,
            double[] x, double[] y, boolean[] selected, String profile, String assignment,
            double cutoff) throws IOException {
        var plot = new MassKdePlot();
        plot.draw(group, gx, gy, z, x, y, selected, profile, assignment, cutoff);
        Files.writeString(path, plot.svg);
    }

    private void draw(String group, double[] gx, double[] gy, double[][] z,
            double[] x, double[] y, boolean[] selected, String profile, String assignment,
            double cutoff) throws IOException {
        if (group.codePoints().anyMatch(c -> (c < 32 && c != 9 && c != 10 && c != 13)
                || (c >= 0xd800 && c <= 0xdfff) || c == 0xfffe || c == 0xffff))
            throw new IOException("The density plot group label contains an invalid XML character");
        int nx = gx.length, ny = gy.length;
        double peak = 0;
        for (double[] column : z) {
            for (double density : column) {
                if (!Double.isFinite(density) || density < 0) throw new IOException("Invalid density in plot grid");
                peak = Math.max(peak, density);
            }
        }
        svg.append("""
                <svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink"
                     width="1160" height="724" viewBox="0 0 1160 724" role="img" aria-labelledby="title desc">
                """);
        svg.append("<title id=\"title\">Bivariate kernel density for ").append(escape(group)).append("</title>\n");
        svg.append("<desc id=\"desc\">").append(nx).append(" by ").append(ny)
                .append(" grid. Density increases from purple to yellow. ")
                .append(selected == null ? "Grid only." : "White dots mark selected observations.")
                .append("</desc>\n<defs>\n<clipPath id=\"grid\"><rect x=\"").append(LEFT)
                .append("\" y=\"").append(TOP).append("\" width=\"").append(WIDTH)
                .append("\" height=\"").append(HEIGHT).append("\"/></clipPath>\n")
                .append("<linearGradient id=\"scale\" x1=\"0\" y1=\"1\" x2=\"0\" y2=\"0\">\n");
        for (int i = 0; i < COLORS.length; i++) {
            svg.append("<stop offset=\"").append((double) i / (COLORS.length - 1))
                    .append("\" stop-color=\"#").append(String.format(Locale.ROOT, "%06x", COLORS[i])).append("\"/>\n");
        }
        svg.append("""
                </linearGradient>
                </defs>
                <rect width="1160" height="724" fill="white"/>
                <g font-family="sans-serif">
                """);
        label(LEFT, 55, "Bivariate kernel density", 30, INK, "start", true);
        String shortGroup = group.codePointCount(0, group.length()) <= 39 ? group
                : group.substring(0, group.offsetByCodePoints(0, 38)) + "…";
        label(LEFT, 87, "Group  ·  " + shortGroup, 17, MUTED, "start", false);
        label(1112, 55, "MASS::kde2d", 17, INK, "end", true);
        label(1112, 87, nx + " × " + ny + " grid", 16, MUTED, "end", false);

        var raster = new BufferedImage(nx, ny, BufferedImage.TYPE_INT_RGB);
        for (int ix = 0; ix < nx; ix++) {
            for (int iy = 0; iy < ny; iy++) {
                raster.setRGB(ix, ny - 1 - iy, color(peak == 0 ? 0 : z[ix][iy] / peak));
            }
        }
        // Grid coordinates are pixel centers. Crop the outer half cells at the data limits.
        double dx = nx > 1 ? (double) WIDTH / (nx - 1) : 0;
        double dy = ny > 1 ? (double) HEIGHT / (ny - 1) : 0;
        svg.append("<g clip-path=\"url(#grid)\">\n");
        image(raster, LEFT - dx / 2, TOP - dy / 2, WIDTH + dx, HEIGHT + dy,
                "image-rendering=\"optimizeSpeed\" style=\"image-rendering:pixelated\"");
        svg.append("</g>\n");
        svg.append("<rect x=\"").append(LEFT).append("\" y=\"").append(TOP)
                .append("\" width=\"").append(WIDTH).append("\" height=\"").append(HEIGHT)
                .append("\" fill=\"none\" stroke=\"").append(INK).append("\"/>\n");
        axis(gx, true);
        axis(gy, false);
        legend(peak);
        if (selected == null) {
            int inside = 0;
            for (int i = 0; i < x.length; i++) {
                if (x[i] >= gx[0] && x[i] <= gx[nx - 1] && y[i] >= gy[0] && y[i] <= gy[ny - 1]) inside++;
            }
            label(KEY, 402, "Observations", 18, INK, "start", true);
            label(KEY, 438, Integer.toString(x.length), 26, INK, "start", true);
            label(KEY, 472, inside + " inside plot limits", 15, MUTED, "start", false);
            label(KEY, 500, (x.length - inside) + " outside plot limits", 15, MUTED, "start", false);
            label(KEY, 551, "All observations contribute", 15, MUTED, "start", false);
            label(KEY, 574, "to the density estimate.", 15, MUTED, "start", false);
        } else {
            int count = 0;
            for (boolean keep : selected) if (keep) count++;
            if (count > 0) overlay(gx, gy, x, y, selected, count);
            boolean core = profile.equals("core");
            label(KEY, 397, core ? "Core selection" : "Display selection", 18, INK, "start", true);
            svg.append("<circle cx=\"").append(KEY + 6).append("\" cy=\"425\" r=\"5\" fill=\"white\" stroke=\"")
                    .append(INK).append("\" stroke-width=\"2\"/>\n");
            label(KEY + 22, 431, count + " of " + x.length + " selected", 15, INK, "start", true);
            label(KEY, 468, core ? "Density > 80th percentile" : "Density ≥ 15th percentile", 16, INK, "start", false);
            label(KEY, 493, "Cutoff  " + number(cutoff), 15, MUTED, "start", false);
            label(KEY, 535, "Approximate point densities", 15, INK, "start", true);
            label(KEY, 559, assignment.equals("nearest") ? "Nearest grid point" : "Bilinear interpolation",
                    15, MUTED, "start", false);
            label(KEY, 599, "Coincident points overlap.", 14, MUTED, "start", false);
        }
        svg.append("</g>\n</svg>\n");
    }

    private void axis(double[] grid, boolean horizontal) {
        double low = grid[0], high = grid[grid.length - 1];
        // An offset keeps ticks distinct for a narrow window far from the origin.
        boolean offset = high > low && high - low < Math.abs(low) * .001;
        String caption = (horizontal ? "X" : "Y") + (offset ? "  (offset from " + low + ")" : "");
        int intervals = high == low ? 0 : Math.min(4, grid.length - 1);
        for (int i = 0; i <= intervals; i++) {
            int index = intervals == 0 ? 0 : (int) Math.round((double) i * (grid.length - 1) / intervals);
            double t = intervals == 0 ? .5 : (double) index / (grid.length - 1);
            double px = horizontal ? LEFT + t * WIDTH : LEFT;
            double py = horizontal ? BOTTOM : BOTTOM - t * HEIGHT;
            svg.append("<path d=\"M").append(px).append(' ').append(py).append(horizontal ? "v6" : "h-6")
                    .append("\" stroke=\"").append(INK).append("\"/>\n");
            label(px - (horizontal ? 0 : 13), py + (horizontal ? 26 : 5),
                    number(offset ? grid[index] - low : grid[index]), 14, INK, horizontal ? "middle" : "end", false);
        }
        if (horizontal) label(LEFT + WIDTH / 2, BOTTOM + 64, caption, 17, INK, "middle", true);
        else {
            svg.append("<g transform=\"translate(27 ").append(TOP + HEIGHT / 2).append(") rotate(-90)\">");
            label(0, 0, caption, 17, INK, "middle", true);
            svg.append("</g>\n");
        }
    }

    private void legend(double peak) {
        label(KEY, 135, "Density", 18, INK, "start", true);
        svg.append("<rect x=\"").append(KEY).append("\" y=\"157\" width=\"22\" height=\"168\" fill=\"")
                .append(peak == 0 ? "#440154" : "url(#scale)").append("\"/>\n");
        int intervals = peak == 0 ? 0 : peak < 4 * Double.MIN_VALUE ? 1 : 4;
        for (int i = 0; i <= intervals; i++) {
            double t = intervals == 0 ? 0 : (double) i / intervals;
            double y = 325 - t * 168;
            svg.append("<path d=\"M").append(KEY + 22).append(' ').append(y).append("h6\" stroke=\"")
                    .append(MUTED).append("\"/>\n");
            label(KEY + 37, y + 5, number(t * peak), 14, INK, "start", false);
        }
        svg.append("<path d=\"M").append(KEY).append(" 359h248\" stroke=\"#cad6dd\"/>\n");
    }

    // Keep the overlay independent of grid resolution and bound its size for large sample counts.
    private void overlay(double[] gx, double[] gy, double[] x, double[] y, boolean[] selected, int count)
            throws IOException {
        int pad = 5;
        var image = new BufferedImage(2 * (WIDTH + 2 * pad), 2 * (HEIGHT + 2 * pad), BufferedImage.TYPE_INT_ARGB);
        var g = image.createGraphics();
        try {
            g.scale(2, 2);
            g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
            double radius = count < 500 ? 3.6 : count < 5000 ? 2.3 : 1.4;
            Color outline = new Color(0x152d40);
            for (int i = 0; i < selected.length; i++) {
                if (!selected[i]) continue;
                double px = pad + WIDTH * fraction(x[i], gx);
                double py = pad + HEIGHT * (1 - fraction(y[i], gy));
                g.setColor(outline);
                g.fill(new Ellipse2D.Double(px - radius, py - radius, radius * 2, radius * 2));
                g.setColor(Color.WHITE);
                double r = radius * .63;
                g.fill(new Ellipse2D.Double(px - r, py - r, r * 2, r * 2));
            }
        } finally {
            g.dispose();
        }
        image(image, LEFT - pad, TOP - pad, WIDTH + 2 * pad, HEIGHT + 2 * pad, "opacity=\"0.9\"");
    }

    private static double fraction(double value, double[] grid) {
        double lo = grid[0], hi = grid[grid.length - 1];
        if (hi == lo) return .5;
        return Double.isFinite(hi - lo) ? (value - lo) / (hi - lo)
                : (value * .5 - lo * .5) / (hi * .5 - lo * .5);
    }

    private static int color(double fraction) {
        double u = fraction * (COLORS.length - 1);
        int i = Math.min((int) u, COLORS.length - 2), rgb = 0;
        for (int shift = 0; shift <= 16; shift += 8) {
            int a = COLORS[i] >> shift & 255, b = COLORS[i + 1] >> shift & 255;
            rgb |= (int) Math.round(a + (b - a) * (u - i)) << shift;
        }
        return rgb;
    }

    private void image(BufferedImage image, double x, double y, double w, double h, String rendering)
            throws IOException {
        var png = new ByteArrayOutputStream();
        if (!ImageIO.write(image, "png", png)) throw new IOException("PNG writer unavailable for density plot");
        svg.append("<image x=\"").append(x).append("\" y=\"").append(y).append("\" width=\"").append(w)
                .append("\" height=\"").append(h).append("\" preserveAspectRatio=\"none\" ").append(rendering)
                .append(" xlink:href=\"data:image/png;base64,").append(Base64.getEncoder().encodeToString(png.toByteArray()))
                .append("\"/>\n");
    }

    private void label(double x, double y, String text, int size, String color, String anchor, boolean bold) {
        svg.append("<text x=\"").append(x).append("\" y=\"").append(y).append("\" fill=\"").append(color)
                .append("\" text-anchor=\"").append(anchor).append("\" font-size=\"").append(size)
                .append("\" font-weight=\"").append(bold ? 700 : 400).append("\">").append(escape(text)).append("</text>\n");
    }

    private static String number(double value) {
        if (value == 0) return "0";
        if (Math.abs(value) < .001 || Math.abs(value) >= 100000)
            return String.format(Locale.ROOT, "%.4e", value);
        return BigDecimal.valueOf(value).round(new MathContext(5)).stripTrailingZeros().toPlainString();
    }

    private static String escape(String text) {
        return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
                .replace("\"", "&quot;").replace("'", "&apos;");
    }
}
