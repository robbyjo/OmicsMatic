/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.BufferedWriter;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Base64;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import javax.imageio.ImageIO;

/** Render the original TSV values as a portable, labeled LD heatmap. */
final class LdlinkPlot {
    private LdlinkPlot() {}

    static final String HELP = """
            ldlink plot --r2 R2.tsv [--style r2|nci] [--dprime DPRIME.tsv] --out NEW_DIRECTORY
                [--order ORDER.tsv] [--palette PALETTE.tsv]
            Read LDmatrix tables with RS_number headers and matching row labels. The r2 style puts the
            first marker at bottom left. The nci style requires both tables and puts the first marker
            at top left, with D' above the diagonal and r² below. A no-header order file selects markers
            in display order (ID, optional label and optional #RRGGBB tab separated). For r2, an optional
            no-header palette supplies increasing 0..1 fractions and #RRGGBB colors, tab separated.
            Outputs heatmap.svg. Undefined cells remain visible. Inspect WARNINGS.md on a failure or skip.
            """;

    private record Marker(String id, String label, String color) {}
    private record Stop(double at, int color) {}
    private record Matrix(List<String> ids, double[][] cells) {}
    private record Paint(int color, double opacity) {}
    private static final int PLOT = 552, LEFT = 108, TOP = 36;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length < 2 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return args.length == 1 ? 2 : 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("r2", "dprime", "style", "order", "palette", "out"));
            return VariantScoreAnalysis.execute("LDlink", "plot", options, out, err, (work, manifest, warnings) -> {
                String style = options.getOrDefault("style", "r2");
                if (!Set.of("r2", "nci").contains(style)) throw new IOException("Choose --style r2 or nci");
                boolean nci = style.equals("nci");
                if (nci && options.containsKey("palette")) throw new IOException("--palette applies to the r2 style");
                if (!nci && options.containsKey("dprime")) throw new IOException("Use --style nci to plot both measures");
                Path input = Path.of(FollowupSupport.required(options, "r2"));
                Matrix r2 = matrix(input);
                Matrix d = null;
                if (nci) {
                    Path other = Path.of(FollowupSupport.required(options, "dprime"));
                    d = matrix(other);
                    if (!r2.ids.equals(d.ids)) throw new IOException("Supply paired r² and D′ tables with the same marker order");
                    manifest.put("dprime_sha256", FollowupSupport.hash(other));
                }
                List<Marker> markers = new ArrayList<>();
                if (options.containsKey("order")) {
                    Path order = Path.of(options.get("order"));
                    markers = markerOrder(order, r2.ids);
                    manifest.put("order_sha256", FollowupSupport.hash(order));
                } else for (String id : r2.ids) markers.add(new Marker(id, "", ""));
                List<Stop> stops = List.of(new Stop(0, 0xffffff), new Stop(1, 0xff0000));
                if (options.containsKey("palette")) {
                    Path palette = Path.of(options.get("palette"));
                    stops = readPalette(palette);
                    manifest.put("palette_sha256", FollowupSupport.hash(palette));
                }
                long undefined = render(work.resolve("heatmap.svg"), r2, d, markers, stops);
                manifest.put("r2_sha256", FollowupSupport.hash(input));
                manifest.put("style", style);
                manifest.put("displayed_markers", markers.size());
                manifest.put("undefined_cells", undefined);
                if (undefined > 0) warnings.add(undefined + " cells have undefined LD. Check variation and joint calls in the reference panel");
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ldlink plot --help.");
            return 2;
        }
    }

    private static Matrix matrix(Path path) throws IOException {
        try (var in = Files.newBufferedReader(path)) {
            String line = in.readLine();
            if (line == null) throw new IOException("Empty LDmatrix table");
            String[] header = line.split("\t", -1);
            if (header.length < 2 || !header[0].equals("RS_number")) throw new IOException("Expected an LDmatrix RS_number header");
            List<String> ids = List.copyOf(Arrays.asList(header).subList(1, header.length));
            if (new HashSet<>(ids).size() != ids.size() || ids.stream().anyMatch(String::isBlank))
                throw new IOException("LDmatrix column labels must be unique and nonempty");
            double[][] cells = new double[ids.size()][];
            for (int i = 0; i < cells.length; i++) {
                line = in.readLine();
                if (line == null) throw new IOException("LDmatrix has missing rows");
                String[] fields = line.split("\t", -1);
                if (fields.length != header.length || !fields[0].equals(ids.get(i))) throw new IOException("LDmatrix dimensions or row order disagree");
                cells[i] = new double[ids.size()];
                for (int j = 0; j < ids.size(); j++) {
                    cells[i][j] = fields[j+1].equals("NA") ? Double.NaN : fraction(fields[j+1]);
                    if (j < i && Double.compare(cells[i][j], cells[j][i]) != 0) throw new IOException("LDmatrix must be symmetric");
                }
            }
            while ((line = in.readLine()) != null) if (!line.isBlank()) throw new IOException("LDmatrix has extra rows");
            return new Matrix(ids, cells);
        }
    }

    private static double fraction(String value) throws IOException {
        try {
            double d = Double.parseDouble(value);
            if (Double.isFinite(d) && d >= 0 && d <= 1) return d;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected finite LD or palette position in [0,1]");
    }

    private static int color(String hex) throws IOException {
        if (!hex.matches("#[0-9a-fA-F]{6}")) throw new IOException("Use #RRGGBB for each color");
        return Integer.parseInt(hex.substring(1), 16);
    }

    private static List<Marker> markerOrder(Path path, List<String> ids) throws IOException {
        var allowed = new HashSet<>(ids);
        var markers = new ArrayList<Marker>();
        for (String line : Files.readAllLines(path)) {
            String[] f = line.split("\t", -1);
            if (f.length > 3 || !allowed.remove(f[0])) throw new IOException("Order contains an unknown or repeated marker, or more than three columns");
            if (f.length == 3) color(f[2]);
            markers.add(new Marker(f[0], f.length >= 2 ? f[1] : "", f.length == 3 ? f[2] : ""));
        }
        if (markers.isEmpty()) throw new IOException("Empty marker order");
        return markers;
    }

    private static List<Stop> readPalette(Path path) throws IOException {
        var stops = new ArrayList<Stop>();
        for (String line : Files.readAllLines(path)) {
            String[] f = line.split("\t", -1);
            if (f.length != 2) throw new IOException("A palette row requires a fraction and a color");
            double at = fraction(f[0]);
            if (!stops.isEmpty() && at <= stops.get(stops.size()-1).at) throw new IOException("Palette positions must increase");
            stops.add(new Stop(at, color(f[1])));
        }
        if (stops.size() < 2 || stops.get(0).at != 0 || stops.get(stops.size()-1).at != 1)
            throw new IOException("Palette endpoints must be 0 and 1");
        return stops;
    }

    private static int interpolate(List<Stop> stops, double value) {
        int low = 0, high = stops.size()-1;
        while (high-low > 1) {
            int mid = (low+high)/2;
            if (stops.get(mid).at <= value) low = mid; else high = mid;
        }
        Stop a = stops.get(low), b = stops.get(high);
        double t = (value-a.at)/(b.at-a.at);
        int rgb = 0;
        for (int shift = 16; shift >= 0; shift -= 8) {
            int first = (a.color >> shift) & 255, last = (b.color >> shift) & 255;
            rgb |= ((int) Math.round(first+t*(last-first))) << shift;
        }
        return rgb;
    }

    private static String hex(int rgb) { return "#" + Integer.toHexString(0x1000000 | rgb).substring(1); }
    private static String esc(String s) { return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace("\"", "&quot;"); }
    private static String fmt(double n) { return Double.toString(n); }
    private static String value(double n) { return Double.isNaN(n) ? "NA" : fmt(n); }

    private static Paint nciPaint(int row, int col, double r, double d) {
        if (Double.isNaN(r) || Double.isNaN(d)) return new Paint(0x808080, 0.1);
        if (row < col) return new Paint(0x0000ff, d);
        return new Paint(row == col ? 0x800080 : 0xff0000, r);
    }

    private static int composite(int rgb, double opacity) {
        int result = 0;
        for (int shift = 16; shift >= 0; shift -= 8)
            result |= ((int)Math.round(255 + opacity * (((rgb >> shift) & 255) - 255))) << shift;
        return result;
    }

    private static long render(Path file, Matrix r2, Matrix dprime, List<Marker> markers, List<Stop> stops) throws IOException {
        int n = markers.size();
        double cell = (double) PLOT/n;
        boolean nci = dprime != null;
        var indexes = new HashMap<String,Integer>();
        for (int i = 0; i < r2.ids.size(); i++) indexes.put(r2.ids.get(i), i);
        int[] order = markers.stream().mapToInt(m -> indexes.get(m.id)).toArray();
        // Keep large matrices compact while preserving one pixel per original cell.
        BufferedImage bitmap = n > 128 ? new BufferedImage(n, n, BufferedImage.TYPE_INT_RGB) : null;
        long undefined = 0;
        try (BufferedWriter w = Files.newBufferedWriter(file)) {
            w.write("<svg xmlns=\"http://www.w3.org/2000/svg\" xmlns:xlink=\"http://www.w3.org/1999/xlink\" width=\"960\" height=\"710\" viewBox=\"0 0 960 710\" role=\"img\"><title>Linkage disequilibrium heatmap</title>\n");
            w.write("<rect width=\"960\" height=\"710\" fill=\"white\"/><g font-family=\"Arial, sans-serif\" font-size=\"12\">\n");
            for (int y = 0; y < n; y++) {
                int row = nci ? y : n-1-y;
                for (int x = 0; x < n; x++) {
                    double r = r2.cells[order[row]][order[x]];
                    double d = nci ? dprime.cells[order[row]][order[x]] : Double.NaN;
                    boolean missing = Double.isNaN(r) || (nci && Double.isNaN(d));
                    if (missing) undefined++;
                    Paint fill = nci ? nciPaint(y, x, r, d) :
                            new Paint(missing ? 0xbdbdbd : interpolate(stops, r), 1);
                    if (bitmap != null) {
                        bitmap.setRGB(x, y, composite(fill.color, fill.opacity));
                    } else {
                        double scale = nci ? .95 : 1, offset = (1-scale)*cell/2;
                        String xId = esc(markers.get(x).id), yId = esc(markers.get(row).id);
                        w.write("<rect data-x=\"" + xId + "\" data-y=\"" + yId + "\" x=\"" + fmt(LEFT+x*cell+offset)
                                + "\" y=\"" + fmt(TOP+y*cell+offset) + "\" width=\"" + fmt(cell*scale)
                                + "\" height=\"" + fmt(cell*scale) + "\" fill=\"" + hex(fill.color) + "\" fill-opacity=\"" + fill.opacity
                                + "\"><title>" + xId + " × " + yId + ", r² " + value(r) + (nci ? ", D′ " + value(d) : "") + "</title></rect>\n");
                    }
                }
            }
            if (bitmap != null) {
                var bytes = new ByteArrayOutputStream();
                ImageIO.write(bitmap, "png", bytes);
                w.write("<image x=\"" + LEFT + "\" y=\"" + TOP + "\" width=\"" + PLOT + "\" height=\"" + PLOT
                        + "\" image-rendering=\"pixelated\" xlink:href=\"data:image/png;base64,"
                        + Base64.getEncoder().encodeToString(bytes.toByteArray()) + "\"/>\n");
            }
            int stride = Math.max(1, (n+33)/34);
            for (int i = 0; i < n; i++) {
                if (i % stride != 0 && i != n-1) continue;
                Marker m = markers.get(i);
                double x = LEFT+(i+.5)*cell, y = TOP+((nci ? i : n-1-i)+.5)*cell;
                w.write("<text transform=\"translate(" + fmt(x+4) + " " + (TOP+PLOT+7)
                        + ") rotate(90)\">" + esc(m.id) + "</text>");
                w.write("<text x=\"" + (LEFT-6) + "\" y=\"" + fmt(y+4) + "\" text-anchor=\"end\">" + esc(m.id) + "</text>\n");
                if (!m.label.isEmpty()) {
                    if (!m.color.isEmpty()) w.write("<rect x=\"669\" y=\"" + fmt(y-8) + "\" width=\"100\" height=\"16\" fill=\"" + m.color + "\"/>");
                    w.write("<text x=\"673\" y=\"" + fmt(y+4) + "\">" + esc(m.label) + "</text>\n");
                }
            }
            if (nci) {
                w.write("<text x=\"785\" y=\"65\">Upper triangle · D′</text><rect x=\"785\" y=\"73\" width=\"75\" height=\"8\" fill=\"blue\"/>");
                w.write("<text x=\"785\" y=\"103\">Lower triangle · r²</text><rect x=\"785\" y=\"111\" width=\"75\" height=\"8\" fill=\"red\"/>");
                w.write("<text x=\"785\" y=\"145\">Color opacity = LD</text>");
            } else {
                w.write("<defs><linearGradient id=\"scale\" x1=\"0\" y1=\"1\" x2=\"0\" y2=\"0\">");
                for (Stop stop : stops) w.write("<stop offset=\"" + stop.at + "\" stop-color=\"" + hex(stop.color) + "\"/>");
                w.write("</linearGradient></defs><text x=\"800\" y=\"60\">R²</text><rect x=\"800\" y=\"72\" width=\"16\" height=\"180\" fill=\"url(#scale)\"/>");
                for (int i = 0; i <= 4; i++) w.write("<text x=\"822\" y=\"" + (256-45*i) + "\">" + String.format(Locale.ROOT,"%.2f", i*.25) + "</text>");
            }
            if (undefined > 0) w.write("<text x=\"785\" y=\"290\">Gray · undefined LD</text>");
            w.write("</g></svg>\n");
        }
        return undefined;
    }
}
