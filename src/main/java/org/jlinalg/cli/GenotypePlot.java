/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;

/** Aggregate-only alternative to the P042 Figure 2g/i proportional displays. */
final class GenotypePlot {
    private GenotypePlot() {}
    private static final String[] COLORS = {"#235677", "#24a598", "#edae47"};
    private static final String[] LABELS = {"Wild type", "Heterozygous", "Homozygous deletion"};

    static void write(Path dir, String file, String title, Map<String,GenotypeComparison.Counts> rows)
            throws IOException {
        int height = 154 + 40 * rows.size();
        try (var out = Files.newBufferedWriter(dir.resolve(file))) {
            out.write("<svg xmlns=\"http://www.w3.org/2000/svg\" role=\"img\" width=\"980\" height=\"" + height
                    + "\" viewBox=\"0 0 980 " + height + "\">\n<title>" + title + "</title>\n");
            out.write("""
                    <rect width="100%" height="100%" fill="#fff"/>
                    <g font-family="Arial, sans-serif" font-size="14" fill="#142e3b">
                    """);
            out.write("<text x=\"24\" y=\"34\" font-size=\"22\" font-weight=\"bold\">" + title + "</text>\n");
            for (int i = 0; i < 3; i++) {
                int x = 24 + i * 178;
                out.write("<rect x=\"" + x + "\" y=\"53\" width=\"13\" height=\"13\" fill=\"" + COLORS[i] + "\"/>\n");
                out.write("<text x=\"" + (x+21) + "\" y=\"65\">" + LABELS[i] + "</text>\n");
            }
            out.write("<text x=\"950\" y=\"99\" text-anchor=\"end\">Individuals</text>\n");
            for (int i = 0; i <= 4; i++) {
                int x = 220 + 155 * i;
                out.write("<text x=\"" + x + "\" y=\"99\" text-anchor=\"middle\">" + 25*i + "%</text>\n");
                out.write("<path d=\"M" + x + " 108 V" + (height-35) + "\" stroke=\"#dbe3e7\"/>\n");
            }
            int y = 116;
            for (var entry : rows.entrySet()) {
                var counts = entry.getValue();
                // Labels come from validated cohort names or generated ranks.
                String name = entry.getKey();
                String label = name.length() <= 21 ? name : name.substring(0,18) + "...";
                out.write("<g><title>" + name + "</title><text x=\"24\" y=\"" + (y+17) + "\">" + label + "</text>\n");
                double x = 220;
                long[] values = counts.array();
                for (int i = 0; i < 3; i++) {
                    double width = 620.0 * values[i] / counts.total();
                    out.write("<rect x=\"" + x + "\" y=\"" + y + "\" width=\"" + width
                            + "\" height=\"24\" fill=\"" + COLORS[i] + "\"><title>" + LABELS[i] + " "
                            + values[i] + "/" + counts.total() + "</title></rect>\n");
                    x += width;
                }
                out.write("<text x=\"950\" y=\"" + (y+17) + "\" text-anchor=\"end\">" + counts.total() + "</text></g>\n");
                y += 40;
            }
            out.write("</g></svg>\n");
        }
    }
}
