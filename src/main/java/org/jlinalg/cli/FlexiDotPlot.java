/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.Writer;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.List;
import java.util.Locale;
import org.jlinalg.cli.FlexiDotMatch.Segment;

/** Pairwise dot plot with the earlier FASTA record on the vertical axis. */
final class FlexiDotPlot {
    private static final int LEFT = 164, TOP = 126, SIDE = 708;
    private static final String REVERSE = "#009243", FORWARD = "#000000";

    private FlexiDotPlot() { }

    static void write(Path file, String xName, int xLength, String yName, int yLength,
                      int word, List<Segment> segments) throws IOException {
        write(file, xName, xLength, yName, yLength, word, segments, false);
    }

    /** The R029 study layout changes the display, leaving the base coordinates intact. */
    static void write(Path file, String xName, int xLength, String yName, int yLength,
                      int word, List<Segment> segments, boolean study) throws IOException {
        String forward = study ? "#808080" : FORWARD;
        String title = "Pairwise dot plot of " + xml(xName) + " (X) and " + xml(yName) + " (Y)";
        try (Writer out = Files.newBufferedWriter(file, StandardOpenOption.CREATE_NEW)) {
            out.write("""
                    <svg xmlns="http://www.w3.org/2000/svg" width="944" height="936" viewBox="0 0 944 936"
                         role="img" aria-labelledby="title" aria-describedby="description">
                    """);
            out.write("<title id=\"title\">" + title + "</title>\n");
            out.write("<desc id=\"description\">The X axis increases to the right and the Y axis "
                    + (study ? "upwards. " : "downwards. ")
                    + "Coordinates are one-based and inclusive. Word length " + word + " bp. "
                    + segments.size() + " matching segments.</desc>\n");
            out.write("""
                    <rect width="944" height="936" fill="white"/>
                    <g font-family="Arial, Helvetica, sans-serif" fill="#182a36" font-size="15">
                    """);
            axisLabel(out, study ? "translate(518 886)" : "translate(518 42)", "X", xName, xLength);
            axisLabel(out, "translate(32 480) rotate(-90)", "Y", yName, yLength);
            out.write("<g fill=\"#455764\" font-size=\"13\">\n");
            ticks(out, xLength, true, study);
            ticks(out, yLength, false, study);
            out.write("</g>\n<rect x=\"" + LEFT + "\" y=\"" + TOP + "\" width=\"" + SIDE
                    + "\" height=\"" + SIDE + "\" fill=\"none\" stroke=\"#81949f\"/>\n");
            if (segments.isEmpty()) {
                out.write("""
                        <rect x="416" y="461" width="204" height="38" fill="white"/>
                        <text x="518" y="486" font-size="17" text-anchor="middle" fill="#586977">No matching words</text>
                        """);
            } else {
                // Forward matches overlay reverse matches. Two passes keep the input order and avoid a sorted copy.
                out.write("<g stroke-width=\"1\" stroke-linecap=\"round\">\n");
                for (Segment s : segments) if (s.reverse()) draw(out, s, xLength, yLength, study, REVERSE);
                for (Segment s : segments) if (!s.reverse()) draw(out, s, xLength, yLength, study, forward);
                out.write("</g>\n");
            }
            out.write("""
                    <g transform="translate(164 %s)">
                      <path d="M0 0h34" stroke="%s" stroke-width="2.5"/>
                      <text x="45" y="5">Forward</text>
                      <path d="M154 0h34" stroke="%s" stroke-width="2.5"/>
                      <text x="199" y="5">Reverse complement</text>
                    """.formatted(study ? 63 : 886, forward, REVERSE));
            if (study) out.write("<text x=\"425\" y=\"5\" text-anchor=\"middle\">X → · Y ↑</text>\n");
            out.write("<text x=\"708\" y=\"5\" text-anchor=\"end\">Word length "
                    + grouped(word) + " bp</text>\n</g>\n</g>\n</svg>\n");
        }
    }

    private static void draw(Writer out, Segment s, int xLength, int yLength,
                             boolean study, String color) throws IOException {
        double x = pixel(LEFT, s.x1(), xLength), y = vertical(s.y1(), yLength, study);
        if (s.x1() == s.x2() && s.y1() == s.y2()) {
            // An explicit point stays visible even in renderers that omit zero-length lines.
            out.write("<circle cx=\"" + x + "\" cy=\"" + y + "\" r=\"1.15\" fill=\"" + color + "\"");
        } else {
            out.write("<line x1=\"" + x + "\" y1=\"" + y + "\" x2=\"" + pixel(LEFT, s.x2(), xLength)
                    + "\" y2=\"" + vertical(s.y2(), yLength, study) + "\" stroke=\"" + color + "\"");
        }
        out.write(" data-strand=\"" + (s.reverse() ? "-" : "+") + "\" data-x1=\"" + s.x1()
                + "\" data-y1=\"" + s.y1() + "\" data-x2=\"" + s.x2() + "\" data-y2=\"" + s.y2() + "\"/>\n");
    }

    // Independent linear axes from zero through sequence length + 1.
    private static double pixel(int origin, long position, int length) {
        double coordinate = origin + SIDE * position / (length + 1.0);
        return Math.rint(coordinate * 1e7) / 1e7;
    }

    private static double vertical(long position, int length, boolean study) {
        return pixel(TOP, study ? length + 1L - position : position, length);
    }

    private static void ticks(Writer out, int length, boolean horizontal, boolean study) throws IOException {
        // Choose a 1, 2 or 5 multiple of a power of ten with room for up to seven integer labels.
        long minimum = (length + 5L) / 6;
        long step = 1;
        while (10 * step < minimum) step *= 10;
        if (5 * step < minimum) step *= 10;
        else if (2 * step < minimum) step *= 5;
        else if (step < minimum) step *= 2;
        for (long bp = 0; bp <= length; bp += step) {
            double p = horizontal ? pixel(LEFT, bp, length) : vertical(bp, length, study);
            String start = horizontal ? p + " " + (study ? TOP + SIDE : TOP) : LEFT + " " + p;
            String grid = horizontal ? (study ? "v-" : "v") : "h";
            String tick = horizontal ? (study ? "v6" : "v-6") : "h-6";
            if (bp != 0) out.write("<path d=\"M" + start + grid + SIDE
                    + "\" stroke=\"#e8edef\"/>\n");
            out.write("<path d=\"M" + start + tick + "\" stroke=\"#647884\"/>\n");
            String label = horizontal ? "x=\"" + p + "\" y=\"" + (study ? 858 : 108) + "\" text-anchor=\"middle\""
                    : "x=\"150\" y=\"" + (p + 4.5) + "\" text-anchor=\"end\"";
            out.write("<text " + label + ">" + grouped(bp) + "</text>\n");
        }
    }

    private static String grouped(long bases) {
        return String.format(Locale.ROOT, "%,d", bases);
    }

    private static void axisLabel(Writer out, String transform, String axis, String name, int length) throws IOException {
        String label = name;
        if (name.codePointCount(0, name.length()) > 33) {
            label = name.substring(0, name.offsetByCodePoints(0, 16)) + "…"
                    + name.substring(name.offsetByCodePoints(name.length(), -16));
        }
        out.write("<g transform=\"" + transform + "\" text-anchor=\"middle\">\n"
                + "<text font-size=\"19\" font-weight=\"600\">" + xml(label) + "</text>\n"
                + "<text y=\"24\" fill=\"#455764\">" + axis + " · " + grouped(length) + " bp</text>\n</g>\n");
    }

    private static String xml(String name) throws IOException {
        if (name.codePoints().anyMatch(c -> (c < 32 && c != 9 && c != 10 && c != 13)
                || (c >= 0xD800 && c <= 0xDFFF) || c == 0xFFFE || c == 0xFFFF)) {
            throw new IOException("Check FASTA identifiers for characters that cannot be displayed in SVG");
        }
        return name.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace("\"", "&quot;");
    }
}
