/* SPDX-License-Identifier: GPL-3.0-or-later */
import java.awt.geom.Point2D;
import java.io.IOException;
import java.io.Writer;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.DoubleSummaryStatistics;
import java.util.HexFormat;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.TreeMap;

import org.apache.pdfbox.Loader;
import org.apache.pdfbox.contentstream.PDFGraphicsStreamEngine;
import org.apache.pdfbox.cos.COSName;
import org.apache.pdfbox.pdmodel.PDPage;
import org.apache.pdfbox.pdmodel.graphics.image.PDImage;
import org.apache.pdfbox.text.PDFTextStripper;
import org.apache.pdfbox.text.TextPosition;

/**
 * P013, page 2. Measure the spacing of vector vertices in the lower plot grid.
 * The PDF has six columns with shared horizontal limits and three rows.
 * Vertex spacing can support a three-unit plotting grid but cannot prove
 * which smoother was applied or whether windows overlapped.
 * No digitization of response values, interpolation or recovery of input data.
 *
 * java --class-path JAR Geometry.java PMC11798873.1.pdf
 */
public final class Geometry extends PDFGraphicsStreamEngine {
    private static final String SHA = "24a6f7936bfebcd13fe84c429e03aa1103e7949496f3a93eafa4ee081bf8f7b2";
    private static final Comparator<Point2D.Float> BY_X = Comparator.comparingDouble(p -> p.x);
    private final List<Point2D.Float> path = new ArrayList<>();
    private final List<List<Point2D.Float>> pieces = new ArrayList<>();
    private final List<Point2D.Float> ticks = new ArrayList<>();
    private final List<List<List<Point2D.Float>>> strokes = new ArrayList<>();
    private boolean curved;

    private Geometry(PDPage page) { super(page); }

    private static void check(boolean condition, String failure) {
        if (!condition) throw new IllegalStateException(failure);
    }

    private void finishPiece() {
        if (!path.isEmpty() && !curved) pieces.add(List.copyOf(path));
        path.clear();
        curved = false;
    }

    @Override public void moveTo(float x, float y) { finishPiece(); lineTo(x, y); }
    @Override public void lineTo(float x, float y) { path.add(new Point2D.Float(x, y)); }
    @Override public void curveTo(float a, float b, float c, float d, float x, float y) {
        curved = true;
        lineTo(x, y);
    }
    @Override public Point2D getCurrentPoint() { return path.isEmpty() ? null : path.get(path.size()-1); }
    @Override public void appendRectangle(Point2D a, Point2D b, Point2D c, Point2D d) { finishPiece(); }
    @Override public void closePath() { curved = true; }
    @Override public void endPath() { path.clear(); pieces.clear(); curved = false; }
    @Override public void fillPath(int rule) { endPath(); }
    @Override public void fillAndStrokePath(int rule) { endPath(); }
    @Override public void drawImage(PDImage image) {}
    @Override public void clip(int rule) {}
    @Override public void shadingFill(COSName name) {}

    @Override public void strokePath() {
        finishPiece();
        List<List<Point2D.Float>> lines = new ArrayList<>();
        for (var part : pieces) {
            var p = part.get(0);
            if (p.y < 329 || p.y > 452) continue;
            if (part.size() == 2) {
                var q = part.get(1);
                // Short downward ticks beneath each panel, in PDF points.
                if (p.x == q.x && p.y-q.y > 2.35 && p.y-q.y < 2.60) ticks.add(p);
            } else if (part.size() >= 40) {
                lines.add(part);
            }
        }
        if (!lines.isEmpty()) strokes.add(lines);
        endPath();
    }

    // Check only the numeric endpoint labels shared by each panel column.
    private static final class Labels extends PDFTextStripper {
        final List<Float> negative = new ArrayList<>(), positive = new ArrayList<>();
        @Override protected void writeString(String text, List<TextPosition> glyphs) {
            if (glyphs.isEmpty()) return;
            var p = glyphs.get(0);
            if (p.getY() < 467 || p.getY() > 468) return;
            if (text.strip().startsWith("\u2013200")) negative.add(p.getX());
            if (text.strip().startsWith("+200")) positive.add(p.getX());
        }
    }

    private record Panel(double left, double right, double baseline) {
        double scale() { return 400 / (right-left); }
        double position(double x) { return (x-left)*scale()-200; }
    }

    private List<Panel> panels(Labels labels) {
        check(labels.negative.size() == 6 && labels.positive.size() == 6, "Check endpoint labels");
        List<Panel> result = new ArrayList<>();
        Map<Float,List<Point2D.Float>> byHeight = new TreeMap<>();
        for (var p : ticks) byHeight.computeIfAbsent(p.y, unused -> new ArrayList<>()).add(p);
        for (var group : byHeight.values()) {
            group.sort(BY_X);
            check(group.size()%5 == 0, "Expected sets of five ticks");
            for (int i = 0; i < group.size(); i += 5) {
                var left = group.get(i);
                var right = group.get(i+4);
                for (int k = 1; k < 5; k++) {
                    double gap = group.get(i+k).x-group.get(i+k-1).x;
                    check(gap > 13.9 && gap < 14.2, "Irregular axis ticks");
                }
                check(labels.negative.stream().anyMatch(x -> Math.abs(left.x-x) < 6)
                        && labels.positive.stream().anyMatch(x -> Math.abs(right.x-x) < 10),
                        "Axis labels do not align");
                result.add(new Panel(left.x, right.x, left.y));
            }
        }
        check(result.size() == 18, "Expected 18 panels");
        return result;
    }

    private static String range(DoubleSummaryStatistics s) {
        return String.format(Locale.ROOT, "[%.6f,%.6f]", s.getMin(), s.getMax());
    }

    private void report(Labels labels) {
        var panels = panels(labels);
        var visits = new int[panels.size()];
        var starts = new DoubleSummaryStatistics();
        var ends = new DoubleSummaryStatistics();
        var regular = new DoubleSummaryStatistics();
        var shorter = new DoubleSummaryStatistics();
        var scale = new DoubleSummaryStatistics();
        var histogram = new TreeMap<Integer,Integer>();
        double splitGap = 0;
        int vertices = 0, split = 0;
        for (var parts : strokes) {
            // Subpaths within one PDF stroke can be in right-to-left drawing
            // order. Retain both boundaries and never bridge their gap.
            parts.sort(Comparator.comparingDouble(a -> a.get(0).x));
            var first = parts.get(0).get(0);
            var lastPart = parts.get(parts.size()-1);
            var last = lastPart.get(lastPart.size()-1);
            var candidates = panels.stream().filter(p -> Math.abs(first.x-p.left) < 1
                    && Math.abs(last.x-p.right) < 1 && first.y > p.baseline
                    && first.y < p.baseline+36).toList();
            check(candidates.size() == 1, "Cannot assign stroke to a panel");
            var panel = candidates.get(0);
            visits[panels.indexOf(panel)]++;
            starts.accept(panel.position(first.x));
            ends.accept(panel.position(last.x));
            scale.accept(panel.scale());
            if (parts.size() > 1) {
                check(parts.size() == 2, "Unexpected path fragmentation");
                var left = parts.get(0);
                splitGap = panel.scale()*(lastPart.get(0).x-left.get(left.size()-1).x);
                check(splitGap > 0 && splitGap < 1.1, "Unexpected gap");
                split++;
            }
            for (var part : parts) {
                int count = part.size();
                vertices += count;
                histogram.merge(count, 1, Integer::sum);
                for (int j = 0; j < count; j++) {
                    var p = part.get(j);
                    check(Float.isFinite(p.x) && Float.isFinite(p.y), "Nonfinite chart point");
                    if (j == 0) continue;
                    double step = panel.scale()*(p.x-part.get(j-1).x);
                    if (step < 2.8) {
                        check((j == 1 || j == count-1) && step > 2.4, "Unexpected short step");
                        shorter.accept(step);
                    } else {
                        check(step > 2.9 && step < 3.1, "Unexpected interior spacing");
                        regular.accept(step);
                    }
                }
            }
        }
        check(Arrays.stream(visits).allMatch(n -> n == 2), "Expected two strokes per panel");
        check(split == 1 && histogram.equals(Map.of(46,1,86,1,131,5,132,30)), "Unexpected vertex counts");
        String counts = histogram.entrySet().stream()
                .map(e -> "\"" + e.getKey() + "\":" + e.getValue())
                .collect(java.util.stream.Collectors.joining(",", "{", "}"));
        System.out.printf(Locale.ROOT, """
                {"pdf_sha256":"%s","page":2,"panels":%d,"strokes":%d,"split_strokes":%d,
                 "vertices":%d,"subpath_vertex_counts":%s,
                 "axis_limits":[-200,200],"units_per_pdf_point":%s,
                 "stroke_start_x_range":%s,"stroke_end_x_range":%s,
                 "regular_steps":%d,"regular_step_range":%s,"short_edge_steps":%d,
                 "short_edge_range":%s,"split_gap":%.6f}
                """, SHA, panels.size(), strokes.size(), split, vertices, counts, range(scale),
                range(starts), range(ends), regular.getCount(), range(regular), shorter.getCount(),
                range(shorter), splitGap);
    }

    public static void main(String[] args) throws IOException, java.security.NoSuchAlgorithmException {
        check(args.length == 1, "Supply the original PMC11798873.1.pdf");
        var bytes = Files.readAllBytes(Path.of(args[0]));
        var digest = HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(bytes));
        check(digest.equals(SHA), "Unexpected P013 PDF SHA-256");
        try (var doc = Loader.loadPDF(bytes)) {
            var labels = new Labels();
            labels.setStartPage(2);
            labels.setEndPage(2);
            labels.writeText(doc, Writer.nullWriter());
            var reader = new Geometry(doc.getPage(1));
            reader.processPage(doc.getPage(1));
            reader.report(labels);
        }
    }
}
