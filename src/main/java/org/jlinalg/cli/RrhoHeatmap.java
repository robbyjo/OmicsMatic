/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Base64;
import java.util.Locale;
import javax.imageio.ImageIO;

/** Keeps the complete grid in the TSV and bounds the memory used by the visual summary. */
final class RrhoHeatmap {
    private final int size, pixels;
    private final double[] hyper, odds;
    private double peak, limit;

    RrhoHeatmap(int size) {
        this.size = size;
        pixels = Math.min(900, size);
        hyper = new double[pixels*pixels];
        odds = new double[pixels*pixels];
        Arrays.fill(hyper,Double.NaN);
        Arrays.fill(odds,Double.NaN);
    }

    void add(int row, int column, double p, double logOdds) {
        int x = (int)((long)row*pixels/size);
        int y = pixels-1-(int)((long)column*pixels/size);
        int at = y*pixels+x;
        if (Double.isNaN(hyper[at]) || p > hyper[at]) hyper[at] = p;
        if (Double.isNaN(odds[at]) || Math.abs(logOdds) > Math.abs(odds[at])) odds[at] = logOdds;
        peak = Math.max(peak,p);
        limit = Math.max(limit,Math.abs(logOdds));
    }

    private static int blend(int from, int to, double f) {
        int color = 0;
        for (int shift = 0; shift <= 16; shift += 8) {
            double a = (from >>> shift) & 255, b = (to >>> shift) & 255;
            color |= (int)Math.round(a + f*(b-a)) << shift;
        }
        return color;
    }

    private String raster(double[] values, double max, boolean signed) throws IOException {
        var image = new BufferedImage(pixels,pixels,BufferedImage.TYPE_INT_RGB);
        for (int i = 0; i < values.length; i++) {
            double d = max == 0 ? 0 : values[i]/max;
            int color = signed ? blend(0xf6f6fa,d < 0 ? 0x0d598e : 0xab2940,Math.abs(d))
                    : blend(0xe9f5fa,0x243780,d);
            image.setRGB(i%pixels,i/pixels,Double.isNaN(values[i]) ? 0xffffff : color);
        }
        var bytes = new ByteArrayOutputStream();
        if (!ImageIO.write(image,"png",bytes)) throw new IOException("Enable a PNG image writer for RRHO heatmaps");
        return Base64.getEncoder().encodeToString(bytes.toByteArray());
    }

    private static String label(double x) { return String.format(Locale.ROOT,"%.4g",x); }

    private String panel(int dx, boolean signed) throws IOException {
        String max = label(signed ? limit : peak);
        return """
                <g transform="translate(%d 0)">
                <text x="180" y="67" font-size="16" font-weight="bold">%s</text>
                <text x="180" y="88" fill="#51637b">MDD down</text>
                <image x="0" y="98" width="360" height="360" style="image-rendering:pixelated"
                    xlink:href="data:image/png;base64,%s"/>
                <rect x="0" y="98" width="360" height="360" fill="none" stroke="#8499af"/>
                <text x="180" y="478">MDD up</text>
                <text transform="translate(-12 278) rotate(-90)">PTSD up</text>
                <text transform="translate(22 278) rotate(90)" x="0" y="-350">PTSD down</text>
                <rect x="62" y="500" width="236" height="10" fill="url(#%s)"/>
                <text x="62" y="528">%s</text><text x="298" y="528">%s</text>
                </g>
                """.formatted(dx, signed ? "log₁₀ odds ratio" : "−log₁₀ enrichment p",
                raster(signed ? odds : hyper,signed ? limit : peak,signed),signed ? "div" : "seq",
                signed ? "−"+max : "0",max);
    }

    void render(Path dir) throws IOException {
        String svg = """
                <svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink"
                  viewBox="0 0 922 580" font-family="sans-serif" font-size="13" text-anchor="middle" fill="#172d4a">
                <title>PTSD and MDD ranked expression signatures</title>
                <defs>
                <linearGradient id="seq"><stop stop-color="#e9f5fa"/><stop offset="1" stop-color="#243780"/></linearGradient>
                <linearGradient id="div"><stop stop-color="#0d598e"/><stop offset=".5" stop-color="#f6f6fa"/>
                  <stop offset="1" stop-color="#ab2940"/></linearGradient>
                </defs>
                <rect width="922" height="580" fill="white"/>
                <text x="461" y="30" font-size="20" font-weight="bold">Rank–rank overlap of expression signatures</text>
                """ + panel(56,false) + panel(506,true)
                + "<text x=\"461\" y=\"560\">Unadjusted RRHO2 scores · See grid.tsv for every tested rank pair"
                + (pixels < size ? " · Cells reduced by largest absolute score" : "") + "</text></svg>\n";
        Files.writeString(dir.resolve("maps.svg"),svg);
    }
}
