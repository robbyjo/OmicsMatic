/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

import org.jlinalg.plot.PheatmapPreparation;

final class PheatmapNative {
    static final Set<String> OPTIONS = Set.of("matrix","out","scale","cluster-rows","cluster-columns",
            "row-distance","column-distance","clustering-method","palette","colors","breaks","na-color",
            "title","show-rownames","show-colnames","display-numbers","legend","cellwidth","cellheight","angle-col");
    static final String HELP = """
            pheatmap draw --matrix MATRIX.tsv[.gz] --out NEW [--scale none|row|column]
              [--cluster-rows true|false] [--cluster-columns true|false] [--clustering-method complete]
              [--row-distance euclidean|correlation|...] [--column-distance euclidean|correlation|...]
              [--palette default|p040 | --colors FILE] [--breaks FILE] [--na-color #DDDDDD]
              [--title TEXT] [--show-rownames true|false] [--show-colnames true|false]
              [--display-numbers true|false] [--angle-col 0|45|90|270|315] [--legend true|false] [--cellwidth 18] [--cellheight 18]
              Input is a tab-separated labeled matrix with unique IDs. The first column contains row IDs.
              Colors and breaks files contain one #RRGGBB color or one numeric boundary per line.
              Writes heatmap.svg, matrix.tsv, colors.tsv, row-order.tsv, column-order.tsv and palette.tsv.
              Use render-original for an upstream PDF, annotations and other original graphic settings.
            """;

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path file = Path.of(FollowupSupport.required(opts,"matrix"));
        var frame = PheatmapMatrix.read(file);
        double[][] input = values(frame);
        String scale = opts.getOrDefault("scale","none");
        String method = opts.getOrDefault("clustering-method","complete");
        var drawings = PheatmapSvg.Style.from(opts);
        var result = PheatmapPreparation.prepare(input, scale,
                FollowupSupport.bool(opts,"cluster-rows",true), FollowupSupport.bool(opts,"cluster-columns",true),
                opts.getOrDefault("row-distance","euclidean"), opts.getOrDefault("column-distance","euclidean"),
                method, colors(opts), breaks(opts), ComplexHeatmapPalette.hex(opts.getOrDefault("na-color","#DDDDDD")));
        var rows = ordered(frame.ids(), result.rowOrder());
        var cols = ordered(frame.names(), result.columnOrder());
        writeOrder(dir,"row",rows);
        writeOrder(dir,"column",cols);
        double[][] numeric = result.values();
        String[][] fills = result.colors();
        int missing = 0;
        try (var m = VariantScoreAnalysis.output(dir,"matrix.tsv",header(cols));
             var c = VariantScoreAnalysis.output(dir,"colors.tsv",header(cols))) {
            for (int i = 0; i < rows.size(); i++) {
                Object[] v = new Object[cols.size()+1], rgb = new Object[cols.size()+1];
                v[0] = rgb[0] = rows.get(i);
                for (int j = 0; j < cols.size(); j++) {
                    if (Double.isNaN(numeric[i][j])) missing++;
                    v[j+1] = number(numeric[i][j]);
                    rgb[j+1] = fills[i][j];
                }
                m.printRecord(v);
                c.printRecord(rgb);
            }
        }
        String[] palette = result.palette();
        double[] limits = result.breaks();
        try (var p = VariantScoreAnalysis.output(dir,"palette.tsv","bin","lower","upper","color")) {
            for (int i = 0; i < palette.length; i++)
                p.printRecord(i+1, number(limits[i]), number(limits[i+1]), palette[i]);
        }
        PheatmapSvg.write(dir.resolve("heatmap.svg"), drawings, rows, cols, result);
        if (missing > 0) warnings.add(missing + " cells have missing values after scaling. Inspect matrix.tsv and the selected scale.");
        manifest.put("matrix_sha256",FollowupSupport.hash(file));
        manifest.put("rows",rows.size());
        manifest.put("columns",cols.size());
        manifest.put("missing_cells_after_scaling",missing);
        manifest.put("scale",scale);
        manifest.put("clustering_method",method);
        for (String key : List.of("colors","breaks")) if (opts.containsKey(key))
            manifest.put(key + "_sha256",FollowupSupport.hash(Path.of(opts.get(key))));
    }

    static double[][] values(ComplexHeatmapNative.Frame frame) throws IOException {
        double[][] values = new double[frame.ids().size()][frame.names().size()];
        for (int i = 0; i < values.length; i++) for (int j = 0; j < values[i].length; j++) {
            String raw = frame.rows().get(i)[j+1];
            try {
                double v = ComplexHeatmapAnnotations.missing(raw) ? Double.NaN : Double.parseDouble(raw);
                if (Double.isInfinite(v)) throw new NumberFormatException();
                values[i][j] = v;
            } catch (NumberFormatException ex) {
                throw new IOException("Expected a finite number or NA at " + frame.ids().get(i) + ", " + frame.names().get(j));
            }
        }
        return values;
    }

    static String number(double v) {
        if (Double.isNaN(v)) return "NA";
        if (Double.isInfinite(v)) return v > 0 ? "Inf" : "-Inf";
        return Double.toString(v);
    }
    static String[] header(List<String> cols) {
        var h = new ArrayList<String>(cols.size()+1);
        h.add("id");
        h.addAll(cols);
        return h.toArray(String[]::new);
    }
    private static List<String> ordered(List<String> ids, int[] order) {
        return java.util.Arrays.stream(order).mapToObj(ids::get).toList();
    }
    private static void writeOrder(Path dir, String axis, List<String> ids) throws IOException {
        try (var t = VariantScoreAnalysis.output(dir,axis+"-order.tsv","position","id")) {
            for (int i = 0; i < ids.size(); i++) t.printRecord(i+1,ids.get(i));
        }
    }
    private static List<String> lines(String file) throws IOException {
        try (var r = FollowupSupport.textReader(Path.of(file))) {
            return r.lines().map(String::strip).toList();
        }
    }
    private static String[] colors(Map<String,String> opts) throws IOException {
        if (opts.containsKey("colors")) {
            if (opts.containsKey("palette")) throw new IOException("Choose either --colors or --palette");
            var lines = lines(opts.get("colors"));
            if (lines.isEmpty()) throw new IOException("Empty --colors file");
            String[] colors = new String[lines.size()];
            for (int i = 0; i < colors.length; i++) colors[i] = ComplexHeatmapPalette.hex(lines.get(i));
            return colors;
        }
        return switch (opts.getOrDefault("palette","default").toLowerCase(Locale.ROOT)) {
            case "default" -> null;
            case "p040" -> PheatmapPreparation.colorRamp(new String[]{"#005F73","#FFFFFF","#AE2012"},100);
            default -> throw new IOException("Use --palette default or p040, or supply --colors");
        };
    }
    private static double[] breaks(Map<String,String> opts) throws IOException {
        if (!opts.containsKey("breaks")) return null;
        var lines = lines(opts.get("breaks"));
        double[] b = new double[lines.size()];
        for (int i = 0; i < b.length; i++) {
            b[i] = IntogenTables.numeric(lines.get(i));
            if (Double.isNaN(b[i])) throw new IOException("Missing breakpoint on line " + (i+1));
        }
        return b;
    }
    private PheatmapNative() {}
}
