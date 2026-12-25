/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;

/** Standalone founder-panel LD decay figure. A missing bin breaks the curve. */
final class PlinkLdDecayPlot {
    private PlinkLdDecayPlot() {}

    private static final int LEFT = 108, RIGHT = 1052, TOP = 124, BOTTOM = 526;
    private static final String[] COLORS = {"#00639e", "#bf4500", "#00745e", "#77449e", "#926000", "#ad3163"};
    private static final String[] DASHES = {"", "9 4", "2 4", "10 4 2 4"};
    private static final MathContext LABEL = new MathContext(6);

    static void write(Path dir, int maxBp, int width, Map<String,double[]> series) throws IOException {
        int bins = 1 + (maxBp - 1) / width;
        int longest = 0;
        double peak = 0;
        boolean any = false;
        for (var entry : series.entrySet()) {
            String name = entry.getKey();
            if (!name.matches("[A-Za-z0-9][A-Za-z0-9._-]{0,63}") || entry.getValue().length != bins)
                throw new IOException("Check panel labels and distance bin counts before plotting LD decay");
            boolean present = false;
            for (double value : entry.getValue()) {
                if (Double.isNaN(value)) continue;
                if (value < 0 || value > 1) throw new IOException("Mean squared correlation outside [0,1] in " + name);
                peak = Math.max(peak, value);
                present = true;
            }
            any |= present;
            longest = Math.max(longest, name.length() + (present ? 0 : 8));
        }
        int columns = Math.max(1, Math.min(4, (RIGHT - LEFT) / (82 + 9 * longest)));
        int height = 682 + 32 * ((series.size() + columns - 1) / columns);
        var svg = new StringBuilder();
        svg.append("""
                <svg xmlns="http://www.w3.org/2000/svg" width="1120" height="%d" viewBox="0 0 1120 %d"
                     role="img" aria-labelledby="title desc">
                  <title id="title">Linkage disequilibrium decay</title>
                  <desc id="desc">Mean squared genotype correlation by distance for %s. Points are at bin midpoints.
                    Lines stop at bins without defined pairs. Panel names and line styles appear below the plot.</desc>
                  <style>
                    text { font-family: Arial, Helvetica, sans-serif; font-size: 14px; fill: #364e60 }
                    .heading { font-size: 30px; font-weight: bold; fill: #112f42 }
                    .axis { font-size: 16px; font-weight: bold; fill: #19384b }
                    .legend { font-family: Consolas, 'Liberation Mono', monospace; fill: #183346 }
                    .guide { stroke: #dce5ea; stroke-width: 1 }
                    .curve { fill: none; stroke-width: 2.4; stroke-linejoin: round; stroke-linecap: round }
                    circle:hover { stroke: #102e40; stroke-width: 2 }
                  </style>
                  <rect width="100%%" height="100%%" fill="white"/>
                  <text x="56" y="52" class="heading">Linkage disequilibrium decay</text>
                  <text x="57" y="82">Each point shows the mean r² for one distance bin. Bins without defined pairs leave gaps.</text>
                """.formatted(height, height, String.join(", ", series.keySet())));
        double ceiling = axes(svg, maxBp, peak);
        if (!any) svg.append("<text x=\"580\" y=\"325\" text-anchor=\"middle\">No defined pairs</text>\n");
        int index = 0;
        for (var entry : series.entrySet()) {
            String name = entry.getKey();
            String color = COLORS[index % COLORS.length];
            String dash = DASHES[(index + index / COLORS.length) % DASHES.length];
            String style = " class=\"curve\" stroke=\"" + color + "\""
                    + (dash.isEmpty() ? "" : " stroke-dasharray=\"" + dash + "\"");
            svg.append("<g class=\"series\" data-panel=\"").append(name).append("\" fill=\"").append(color).append("\">\n");
            boolean present = plot(svg, name, entry.getValue(), width, maxBp, ceiling, style);
            svg.append("</g>\n");
            int x = LEFT + index % columns * (RIGHT - LEFT) / columns;
            int y = 668 + index / columns * 32;
            if (present) svg.append("<line x1=\"").append(x).append("\" x2=\"").append(x+42)
                    .append("\" y1=\"").append(y).append("\" y2=\"").append(y).append("\"").append(style).append("/>\n");
            svg.append("<text class=\"legend\" x=\"").append(x+54).append("\" y=\"").append(y+5)
                    .append("\">").append(name).append(present ? "" : " (empty)").append("</text>\n");
            index++;
        }
        svg.append("</svg>\n");
        Files.writeString(dir.resolve("decay.svg"), svg);
    }

    private static boolean plot(StringBuilder svg, String name, double[] values, int width,
                                int maxBp, double ceiling, String style) {
        var dots = new StringBuilder();
        var line = new StringBuilder();
        int count = 0;
        double radius = Math.max(1.4, Math.min(4, 290.0 / values.length));
        for (int i = 0; i <= values.length; i++) {
            if (i == values.length || Double.isNaN(values[i])) {
                if (count > 1) svg.append("<polyline").append(style).append(" points=\"").append(line).append("\"/>\n");
                line.setLength(0);
                count = 0;
                continue;
            }
            long lo = (long) i * width, hi = Math.min(maxBp, lo + width);
            String x = coord(LEFT + (RIGHT - LEFT) * ((lo + hi) * 0.5 / maxBp));
            String y = coord(BOTTOM - (BOTTOM - TOP) * (values[i] / ceiling));
            if (count++ > 0) line.append(' ');
            line.append(x).append(',').append(y);
            dots.append("<circle cx=\"").append(x).append("\" cy=\"").append(y).append("\" r=\"")
                    .append(coord(radius)).append("\" stroke=\"white\" stroke-width=\"0.6\"><title>")
                    .append(name).append(" · ").append((lo + hi) * 0.5).append(" bp · mean r² ")
                    .append(values[i]).append("</title></circle>\n");
        }
        svg.append(dots);
        return !dots.isEmpty();
    }

    private static double axes(StringBuilder svg, int maxBp, double peak) {
        double limit = peak == 0 ? 1 : Math.min(1, 1.05 * peak);
        double step = niceStep(limit / 5);
        int ticks = (int) Math.ceil(limit / step - 1e-12);
        double ceiling = ticks * step;
        for (int i = 0; i <= ticks; i++) {
            String y = coord(BOTTOM - (BOTTOM - TOP) * ((double) i / ticks));
            svg.append("<line class=\"guide\" x1=\"108\" x2=\"1052\" y1=\"").append(y).append("\" y2=\"").append(y)
                    .append("\"/>\n<text x=\"94\" y=\"").append(y).append("\" dy=\"5\" text-anchor=\"end\">")
                    .append(label(i * step)).append("</text>\n");
        }
        int unit = maxBp >= 1000 ? 1000 : 1;
        long gap = Math.max(1L, Math.round(niceStep(maxBp / 9.0)));
        for (long bp = 0; bp <= maxBp; bp += gap) {
            if (maxBp - bp < maxBp / 10.0) break;
            tick(svg, bp, maxBp, unit);
        }
        tick(svg, maxBp, maxBp, unit);
        svg.append("""
                  <path d="M108 124 V526 H1052" fill="none" stroke="#6c8593" stroke-width="1.2"/>
                  <text class="axis" transform="translate(26 325) rotate(-90)" text-anchor="middle">Mean r²</text>
                  <text class="axis" x="580" y="588" text-anchor="middle">Genomic distance (%s)</text>
                  <path d="M108 613 H1052" class="guide"/>
                  <text class="axis" x="108" y="642">Founder panels</text>
                """.formatted(unit == 1 ? "bp" : "kb"));
        return ceiling;
    }

    private static void tick(StringBuilder svg, long bp, int maxBp, int unit) {
        String x = coord(LEFT + (RIGHT - LEFT) * ((double) bp / maxBp));
        svg.append("<path d=\"M").append(x).append(" 526 v6\" stroke=\"#6c8593\"/>\n<text x=\"")
                .append(x).append("\" y=\"553\" text-anchor=\"middle\">")
                .append(BigDecimal.valueOf(bp, unit == 1 ? 0 : 3).stripTrailingZeros().toPlainString())
                .append("</text>\n");
    }

    private static double niceStep(double target) {
        double power = Math.pow(10, Math.floor(Math.log10(target)));
        for (double factor : new double[]{1, 2, 2.5, 5, 10})
            if (factor * power >= target) return factor * power;
        return 10 * power;
    }

    private static String label(double x) {
        var v = BigDecimal.valueOf(x).round(LABEL).stripTrailingZeros();
        return x > 0 && x < 0.0001 ? v.toString() : v.toPlainString();
    }

    private static String coord(double x) {
        return Double.toString(Math.round(x * 1000) / 1000.0);
    }
}
