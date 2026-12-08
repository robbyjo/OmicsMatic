/* SPDX-License-Identifier: GPL-3.0-only */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

/** HapMap interpolation and map lengths used by IBIS 1.20.9. */
final class IbisMap {
    private IbisMap() {}
    private record Point(long bp, double position) {}
    private static final class Span {
        final double first;
        double last;
        Span(double start) { first = start; last = start; }
    }

    private static double coordinate(String field) throws IOException {
        double value = Double.parseDouble(field);
        if (!Double.isFinite(value)) throw new IOException("Nonfinite genetic position " + field);
        return value;
    }
    private static String[] marker(String line, Path file, long row) throws IOException {
        String[] fields = line.strip().split("\\s+");
        if (fields.length != 4 && fields.length != 6)
            throw new IOException(file + " row " + row + " requires 4 MAP or 6 BIM columns");
        return fields;
    }

    private static Map<String,List<Point>> readMaps(List<Path> files, boolean hasHeader, boolean morgans,
            Map<String,String> hashes) throws IOException {
        Map<String,List<Point>> map = new HashMap<>();
        for (Path file : files) {
            hashes.put(file.toString(), hash(file));
            try (var reader = IbdSegments.reader(file)) {
                if (hasHeader) reader.readLine();
                String previous = null;
                List<Point> points = null;
                for (String line; (line = reader.readLine()) != null;) {
                    String[] f = line.strip().split("\\s+");
                    if (f.length != 4) throw new IOException("Expected four HapMap columns in " + file);
                    if (!f[0].equals(previous)) {
                        String chrom = f[0].startsWith("chr") ? f[0].substring(3) : f[0];
                        points = new ArrayList<>();
                        if (map.putIfAbsent(chrom, points) != null)
                            throw new IOException("Interleaved or repeated map chromosome " + chrom);
                        previous = f[0];
                    }
                    long bp = Long.parseLong(f[1]);
                    if (bp < 0 || (!points.isEmpty() && bp < points.get(points.size()-1).bp))
                        throw new IOException("Unordered HapMap coordinates in " + file + " at " + bp);
                    double pos = coordinate(f[3]);
                    points.add(new Point(bp, morgans ? pos / 100 : pos));
                }
            }
        }
        if (map.isEmpty()) throw new IOException("No HapMap data rows");
        return map;
    }

    static void apply(Map<String,String> opts, Path out, Map<String,Object> manifest,
            List<String> warnings) throws IOException {
        String unit = opts.getOrDefault("unit", "morgan");
        if (!Set.of("morgan", "cm").contains(unit)) throw new IOException("--unit must be morgan or cm");
        var hashes = new LinkedHashMap<String,String>();
        var maps = readMaps(IbisCli.inputs(opts, "map", "map-list"), bool(opts, "map-header", true),
                unit.equals("morgan"), hashes);
        Path input = Path.of(required(opts,"markers"));
        hashes.put(input.toString(), hash(input));
        long rows = 0, outside = 0, interpolated = 0, previousBp = 0;
        String previousChrom = null;
        int right = 0;
        long width = 0;
        Path scratch = out.resolve("mapped-markers");
        try (var reader = IbdSegments.reader(input);
             var writer = Files.newBufferedWriter(scratch);
             var rejected = Files.newBufferedWriter(out.resolve("outside-map.tsv"))) {
            rejected.write("chromosome\tmarker\toriginal_bp\treason\n");
            for (String line; (line = reader.readLine()) != null;) {
                String[] f = marker(line, input, ++rows);
                if (width == 0) width = f.length;
                if (width != f.length) throw new IOException("Mixed MAP and BIM records in " + input);
                long bp = Long.parseLong(f[3]);
                // The Perl utility strips 'chr' from the genetic map only, then looks up the PLINK field literally.
                List<Point> points = maps.get(f[0]);
                if (points == null) throw new IOException("No genetic map for PLINK chromosome " + f[0] +
                        ". Use the chromosome code after removing the map's optional chr prefix");
                if (!f[0].equals(previousChrom)) {
                    previousChrom = f[0]; previousBp = 0; right = 0;
                }
                if (bp < previousBp) throw new IOException("Unordered marker coordinates at " + f[1]);
                previousBp = bp;
                double pos = 0;
                if (bp != 0) {
                    while (right < points.size() && points.get(right).bp < bp) right++;
                    if (right < points.size() && points.get(right).bp == bp) {
                        pos = points.get(right).position;
                    } else if (right == 0 || right == points.size()) {
                        rejected.write(f[0] + "\t" + f[1] + "\t" + bp + "\t" + (right == 0 ? "before_map" : "after_map") + "\n");
                        f[3] = "0";
                        outside++;
                    } else {
                        Point a = points.get(right-1), b = points.get(right);
                        double fraction = (bp - a.bp) / (double)(b.bp - a.bp);
                        pos = a.position + fraction * (b.position - a.position);
                        interpolated++;
                    }
                }
                f[2] = Double.toString(pos);
                writer.write(String.join("\t", f)); writer.newLine();
            }
        }
        if (rows == 0) throw new IOException("Marker file contains no rows");
        Files.move(scratch, out.resolve(width == 6 ? "mapped.bim" : "mapped.map"));
        manifest.put("input_sha256", hashes); manifest.put("output_unit", unit);
        manifest.put("markers", rows); manifest.put("interpolated", interpolated); manifest.put("outside", outside);
        if (outside > 0) warnings.add(outside + " marker(s) lie outside the supplied map. Their physical and genetic positions were set to zero as in add-map-plink.pl. See outside-map.tsv and check the genome build.");
    }

    static void measure(Map<String,String> opts, Path out, Map<String,Object> manifest,
            List<String> warnings) throws IOException {
        String unit = opts.getOrDefault("unit", "auto");
        if (!Set.of("auto", "cm", "morgan").contains(unit)) throw new IOException("--unit must be auto, cm or morgan");
        var chromosomes = new LinkedHashMap<String,Span>();
        var hashes = new LinkedHashMap<String,String>();
        for (Path file : IbisCli.inputs(opts, "markers", "marker-list")) {
            hashes.put(file.toString(), hash(file));
            try (var reader = IbdSegments.reader(file)) {
                long row = 0;
                for (String line; (line = reader.readLine()) != null;) {
                    String[] f = marker(line, file, ++row);
                    if (Long.parseLong(f[3]) <= 0) continue;
                    double cm = coordinate(f[2]);
                    chromosomes.computeIfAbsent(f[0], k -> new Span(cm)).last = cm;
                }
            }
        }
        if (chromosomes.isEmpty()) throw new IOException("No markers with positive physical positions");
        double total = 0, shortest = Double.POSITIVE_INFINITY;
        for (Span span : chromosomes.values()) {
            double length = span.last - span.first;
            if (length < 0) throw new IOException("Last map position precedes the first. Check marker order and map direction");
            total += length;
            shortest = Math.min(shortest, length);
        }
        double scale = unit.equals("morgan") || unit.equals("auto") && total < 100 ? 100 : 1;
        if (unit.equals("auto") && scale == 100)
            warnings.add("The original maplen.awk interprets a total below 100 as Morgans. For a partial panel already in cM, rerun with --unit cm.");
        if (total == 0) warnings.add("The genetic span is zero. Supply a mapped marker file before calculating kinship.");
        try (var w = Files.newBufferedWriter(out.resolve("map-length.tsv"))) {
            w.write("Total_length\tMin_chrom_length\tNum_chroms\n");
            w.write(String.format(Locale.ROOT, "%.4f\t%.4f\t%d%n", total*scale, shortest*scale, chromosomes.size()));
        }
        manifest.put("input_sha256", hashes); manifest.put("input_unit", unit); manifest.put("scale_to_cm", scale);
    }
}
