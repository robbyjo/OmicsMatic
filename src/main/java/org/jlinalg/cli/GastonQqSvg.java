/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.Writer;
import java.util.Locale;

/** Streaming vector rendering; data coordinates and order-statistic bounds are exported separately. */
final class GastonQqSvg {
    private record Axis(double low, double high) {
        static Axis forRange(double a, double b) {
            double padding = a == b ? (a == 0 ? 1 : .4 * a) : .04 * (b - a);
            return new Axis(a - padding, b + padding);
        }
        double value(double fraction) { return low + fraction * (high - low); }
        double fraction(double value) { return (value - low) / (high - low); }
    }

    private final Writer writer;
    private final Axis horizontal, vertical;

    GastonQqSvg(Writer writer, double xmin, double xmax, double ymin, double ymax) {
        this.writer = writer;
        horizontal = Axis.forRange(xmin, xmax);
        vertical = Axis.forRange(ymin, ymax);
    }

    private double x(double v) { return 77 + 530 * horizontal.fraction(v); }
    private double y(double v) { return 513 - 440 * vertical.fraction(v); }
    private static double px(double v) { return Math.rint(v * 1000) / 1000; }

    void begin(double[][] band, double diagonalEnd) throws IOException {
        writer.write("""
                <svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 650 585" role="img" aria-labelledby="title">
                <title id="title">QQ plot of p-values</title>
                <rect width="650" height="585" fill="white"/>
                <defs><clipPath id="panel"><rect x="77" y="73" width="530" height="440"/></clipPath></defs>
                <g font-family="sans-serif" fill="#17212b">
                <text x="342" y="41" text-anchor="middle" font-size="20">QQ plot of p-values</text>
                <text x="342" y="567" text-anchor="middle">Expected −log₁₀(p)</text>
                <text transform="translate(20 293) rotate(-90)" text-anchor="middle">Observed −log₁₀(p)</text>
                """);
        for (int i = 0; i <= 5; i++) {
            double t = i / 5.0, x = 77 + 530 * t, y = 513 - 440 * t;
            writer.write(String.format(Locale.ROOT,
                    "<path d=\"M%.1f 513v5 M77 %.1fh-5\" stroke=\"#17212b\"/>"
                    + "<text x=\"%.1f\" y=\"533\" text-anchor=\"middle\" font-size=\"12\">%.3g</text>"
                    + "<text x=\"68\" y=\"%.1f\" text-anchor=\"end\" font-size=\"12\">%.3g</text>\n",
                    x,y,x,horizontal.value(t),y+4,vertical.value(t)));
        }
        writer.write("</g><g clip-path=\"url(#panel)\"><polygon fill=\"#ccc\" points=\"");
        for (double[] row : band) coord(row[0], row[1]);
        for (int i = band.length - 1; i >= 0; i--) coord(band[i][0], band[i][2]);
        writer.write("\"/><path stroke=\"#bd3129\" d=\"M" + px(x(0)) + " " + px(y(0)) + "L"
                + px(x(diagonalEnd)) + " " + px(y(diagonalEnd)) + "\"/>\n");
    }

    private void coord(double a, double b) throws IOException {
        writer.write(px(x(a)) + "," + px(y(b)) + " ");
    }

    void point(double a, double b) throws IOException {
        writer.write("<circle cx=\"" + px(x(a)) + "\" cy=\"" + px(y(b)) + "\" r=\"1.3\"/>\n");
    }

    void end() throws IOException {
        writer.write("</g><rect x=\"77\" y=\"73\" width=\"530\" height=\"440\" fill=\"none\" stroke=\"#17212b\"/></svg>\n");
    }
}
