/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.CharArrayReader;
import java.io.IOException;
import java.io.Reader;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;

/** Interpret an existing HECA forest table. No model fitting or multiple-testing adjustment. */
final class HecaForest {
    private HecaForest() {}

    private static final String NOTEBOOK = "6c6f5badbe2f3f64d3ec9954caaef7bfa8d2af081ac58f17503582e1ed4d5170";

    // Ordered expression columns from HECA notebook 1, including both pooled groups.
    static final List<String> PANEL = List.of(
            "Arterial", "B_Cell", "CD4_T", "CD8_T", "Ciliated", "Cycling", "Cycling_T_Cell",
            "Cycling_uNK1", "Fibroblast_basalis", "Glandular", "Glandular_secretory",
            "Glandular_secretory_FGF7", "HOXA13", "ILC3", "Immune_Lymphoid", "Immune_Myeloid",
            "KRT5", "Luminal", "Lymphatic", "MUC5B", "Mast_Cell", "Monocyte",
            "Peripheral_Lymphocyte", "Plasma_B_Cell", "Red_Blood_Cell", "SOX9_basalis",
            "SOX9_functionalis_I", "SOX9_functionalis_II", "SOX9_luminal", "T_Reg", "Venous",
            "cDC1", "cDC2", "dStromal_early", "dStromal_late", "dStromal_mid", "eM1",
            "eM2", "ePV_1a", "ePV_1b", "ePV_2", "eStromal", "eStromal_MMPs",
            "eStromal_cycling", "mPV", "pDC", "preCiliated", "preGlandular", "preLuminal",
            "uNK1", "uNK2", "uNK3", "uSMCs");
    private static final Set<String> POOLED = Set.of("Immune_Lymphoid", "Immune_Myeloid");
    private static final List<String> LEGACY =
            List.of("log OR", "CI (lower 95%)", "CI (upper 95%)", "P-value", "FDR");
    private static final List<String> HEADER =
            List.of("celltype", "logOR", "CI_lower95", "CI_upper95", "P.value", "FDR");
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false)
            .setIgnoreEmptyLines(false).setRecordSeparator("\n").get();
    private static final Pattern NUMBER =
            Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final String HIGHLIGHT = "#eb8d00", OTHER = "#bababa";

    // These are the study's plotting assignments, including its default for unmatched names.
    private enum Lineage {
        Endothelial("#e0b282"), Epithelial("#199de5"), Immune("#6fb07f"), Mesenchymal("#d59adb");

        final String color;
        Lineage(String color) { this.color = color; }

        static Lineage of(String id) {
            return switch (id) {
                case "Arterial", "Lymphatic", "Venous" -> Endothelial;
                case "Ciliated", "Cycling", "Glandular", "Glandular_secretory",
                        "Glandular_secretory_FGF7", "KRT5", "Luminal", "MUC5B", "SOX9_basalis",
                        "SOX9_functionalis_I", "SOX9_functionalis_II", "SOX9_luminal",
                        "preCiliated", "preGlandular", "preLuminal" -> Epithelial;
                case "Fibroblast_basalis", "dStromal_early", "dStromal_late", "dStromal_mid",
                        "ePV_1a", "ePV_1b", "ePV_2", "eStromal", "eStromal_MMPs",
                        "eStromal_cycling", "mPV", "uSMCs" -> Mesenchymal;
                default -> Immune;
            };
        }
    }

    private record Row(String id, double logOR, double lower, double upper, double p, double fdr) {
        boolean highlighted() { return logOR > 0 && fdr < 0.05; }
        String label() { return id.replace('_', ' '); }
        String labelColor() { return highlighted() ? Lineage.of(id).color : "#0a0a0a"; }
        String intervalColor() { return highlighted() ? HIGHLIGHT : OTHER; }
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        Path path = Path.of(FollowupSupport.required(options, "input")).toAbsolutePath().normalize();
        if (Files.isSymbolicLink(path) || Files.isSymbolicLink(dir) || !Files.isDirectory(dir))
            throw new IOException("Supply a regular forest file and private output directory without symbolic links");
        var input = Impute5Original.Pin.read(path);
        List<Row> rows = new ArrayList<>();
        Set<String> ids = new HashSet<>(), labels = new HashSet<>();
        try (var table = TSV.parse(boundedInput(path))) {
            var records = table.iterator();
            if (!records.hasNext()) throw new IOException("Supply a forest TSV with a header and data rows");
            var header = records.next().toList();
            // R write.table(row.names=TRUE) contributes a data column absent from the header.
            boolean legacy = header.equals(LEGACY);
            if (!legacy && !header.equals(HEADER))
                throw new IOException("Expected HECA forest header " + HEADER + " or " + LEGACY);
            manifest.put("forest_header", legacy ? "row-names" : "canonical");
            while (records.hasNext()) {
                Row row = parse(records.next());
                if (!ids.add(row.id)) throw new IOException("Duplicate celltype " + row.id);
                if (ids.size() > 1000) throw new IOException("Supply at most 1,000 forest rows");
                if (POOLED.contains(row.id)) continue;
                if (!labels.add(row.label())) throw new IOException("Duplicate plot label " + row.label());
                rows.add(row);
            }
        }
        input.check();
        if (rows.isEmpty()) throw new IOException("Supply at least one non-pooled forest row");
        rows.sort(Comparator.comparingDouble(Row::lower));
        int matched = (int) PANEL.stream().filter(ids::contains).count();
        int extras = ids.size() - matched;
        int highlighted = (int) rows.stream().filter(Row::highlighted).count();
        String coverage = (matched < PANEL.size() ? "Partial panel" : "Full panel")
                + "  •  " + matched + " of " + PANEL.size() + " HECA input groups supplied";
        if (matched < PANEL.size())
            warnings.add(coverage + ". Supply all 53 original rows before interpreting panel-wide coverage. "
                    + "The six printed notebook rows alone cannot recover the complete analysis.");
        if (extras > 0)
            warnings.add(extras + " IDs outside the HECA panel received the notebook's default Immune color category. "
                    + "Check the original cell type identifiers.");
        warnings.add("P values and FDRs are supplied results. No fGWAS model was fitted and no FDRs "
                + "were recalculated. Check the provenance of the complete input family.");
        manifest.put("input_sha256", input.sha256());
        manifest.put("input_bytes", input.initial().size());
        manifest.put("notebook_sha256", NOTEBOOK);
        manifest.put("input_rows", ids.size());
        manifest.put("panel_matched", matched);
        manifest.put("panel_size", PANEL.size());
        manifest.put("pooled_excluded", ids.size() - rows.size());
        manifest.put("plotted", rows.size());
        manifest.put("highlighted", highlighted);
        manifest.put("fdr_source", "supplied");
        try (var out = TSV.print(Files.newBufferedWriter(dir.resolve("forest.tsv")))) {
            out.printRecord("celltype", "logOR", "CI_lower95", "CI_upper95", "P.value", "FDR",
                    "significant", "lineage", "colors", "label", "interval_color");
            for (Row row : rows)
                out.printRecord(row.id, row.logOR, row.lower, row.upper, row.p, row.fdr,
                        row.highlighted() ? "< FDR 0.05" : "no", Lineage.of(row.id), row.labelColor(),
                        row.label(), row.intervalColor());
        }
        draw(dir.resolve("forest.svg"), rows, coverage, highlighted, ids.size() - rows.size());
        manifest.put("forest_sha256", FollowupSupport.hash(dir.resolve("forest.tsv")));
        manifest.put("svg_sha256", FollowupSupport.hash(dir.resolve("forest.svg")));
    }

    // The published panel has only 53 rows. Bound even an unterminated quoted field in a gzip input.
    private static Reader boundedInput(Path path) throws IOException {
        char[] buffer = new char[1 << 20];
        try (Reader reader = FollowupSupport.textReader(path)) {
            int size = 0;
            while (size < buffer.length) {
                int n = reader.read(buffer, size, buffer.length - size);
                if (n == -1) return new CharArrayReader(buffer, 0, size);
                size += n;
            }
            throw new IOException("Supply a forest table shorter than 1,048,576 characters");
        }
    }

    private static Row parse(CSVRecord fields) throws IOException {
        long line = fields.getRecordNumber();
        if (fields.size() != 6) throw new IOException("Expected six fields in forest record " + line);
        String id = fields.get(0);
        if (id.isBlank() || id.equals("-") || !id.equals(id.strip()) || id.length() > 128
                || id.replace('_', ' ').isBlank()
                || id.codePoints().anyMatch(c -> Character.isISOControl(c)
                    || c == 0xfffd || c == 0xfffe || c == 0xffff || Character.getType(c) == Character.FORMAT))
            throw new IOException("Invalid celltype in forest record " + line);
        double[] values = new double[5];
        for (int i = 0; i < values.length; i++) {
            String field = fields.get(i + 1);
            if (field.length() > 100 || !NUMBER.matcher(field).matches())
                throw new IOException("Invalid " + HEADER.get(i + 1) + " in forest record " + line);
            double value = PhmTables.number(field, HEADER.get(i + 1));
            if (i >= 3 && (value < 0 || value > 1))
                throw new IOException(HEADER.get(i + 1) + " outside [0,1] in forest record " + line);
            values[i] = value == 0 ? 0 : value;
        }
        if (values[1] > values[0] || values[0] > values[2])
            throw new IOException("Expected CI_lower95 <= logOR <= CI_upper95 in forest record " + line);
        return new Row(id, values[0], values[1], values[2], values[3], values[4]);
    }

    /** Scale in tick units first so that opposite, very large finite endpoints cannot overflow. */
    private record Axis(double unit, int first, int last, int left) {
        static Axis forRows(List<Row> rows, int left) {
            double low = Math.min(0, rows.get(0).lower);
            double high = Math.max(0, rows.stream().mapToDouble(Row::upper).max().orElseThrow());
            double extent = Math.max(-low, high);
            if (extent == 0) return new Axis(1, -1, 1, left);
            double unit = Math.pow(10, Math.floor(Math.log10(extent)) - 1);
            if (unit == 0) unit = extent;
            if (extent / unit > 20) unit *= 5;
            if (extent / unit > 5) unit *= 2;
            if (extent / unit > 5) unit *= 2;
            return new Axis(unit, (int)Math.floor(low / unit), (int)Math.ceil(high / unit), left);
        }

        double x(double value) { return left + 500 * (value / unit - first + .25) / (last - first + .5); }
    }

    private static void draw(Path path, List<Row> rows, String coverage, int highlighted, int excluded)
            throws IOException {
        int left = Math.max(290, 65 + 10 * rows.stream().mapToInt(r -> r.label().length()).max().orElseThrow());
        int width = left + 920, top = 151, spacing = 35, bottom = top + rows.size() * spacing;
        Axis axis = Axis.forRows(rows, left);
        var svg = new StringBuilder();
        svg.append("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"").append(width)
                .append("\" height=\"").append(bottom + 92).append("\" viewBox=\"0 0 ")
                .append(width).append(' ').append(bottom + 92)
                .append("\" role=\"img\" aria-labelledby=\"title desc\" font-family=\"Arial, sans-serif\">\n")
                .append("<title id=\"title\">HECA • Endometriosis fGWAS</title>\n")
                .append("<desc id=\"desc\">").append(coverage)
                .append(". Supplied log odds ratios with 95% intervals. No model refit or FDR adjustment.</desc>\n")
                .append("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n");
        String ink = "#17324a", muted = "#455d6d";
        text(svg, 28, 40, "start", 26, ink, "Endometriosis fGWAS");
        text(svg, 28, 70, "start", 16, coverage.startsWith("Partial") ? "#994308" : muted, coverage);
        text(svg, width - 28, 40, "end", 16, muted, rows.size() + " displayed   •   " + excluded + " pooled excluded");
        text(svg, width - 28, 70, "end", 15, muted, "Supplied estimates and FDRs   •   No refit or adjustment");
        svg.append("<rect x=\"16\" y=\"104\" width=\"").append(width - 32)
                .append("\" height=\"40\" rx=\"5\" fill=\"#edf3f6\"/>\n");
        text(svg, 28, 130, "start", 15, ink, "Cell type");
        text(svg, left + 250, 130, "middle", 15, ink, "Log odds ratio");
        text(svg, left + 660, 130, "middle", 15, ink, "Estimate  [95% CI]");
        text(svg, width - 28, 130, "end", 15, ink, "FDR");
        for (int tick = axis.first; tick <= axis.last; tick++) {
            double value = tick * axis.unit;
            if (!Double.isFinite(value)) continue;
            double x = axis.x(value);
            line(svg, x, top, x, bottom, tick == 0 ? "#526d80" : "#dfe8ed", tick == 0 ? 2 : 1);
            text(svg, x, bottom + 23, "middle", 13, muted, display(value));
        }
        // coord_flip() puts the first factor level at the bottom.
        for (int i = 0; i < rows.size(); i++) {
            Row r = rows.get(i);
            int y = bottom - i * spacing - spacing / 2;
            double lo = axis.x(r.lower), hi = axis.x(r.upper);
            String color = r.intervalColor();
            svg.append("<g><title>").append(escape(r.id)).append(" — log OR ").append(r.logOR)
                    .append(", CI [").append(r.lower).append(", ").append(r.upper)
                    .append("], P ").append(r.p).append(", FDR ").append(r.fdr).append("</title>\n");
            text(svg, 28, y + 5, "start", 16, r.labelColor(), r.label());
            line(svg, lo, y, hi, y, color, 3);
            line(svg, lo, y - 7, lo, y + 7, color, 2);
            line(svg, hi, y - 7, hi, y + 7, color, 2);
            svg.append("<circle cx=\"").append(axis.x(r.logOR)).append("\" cy=\"").append(y)
                    .append("\" r=\"5\" stroke=\"").append(color)
                    .append("\" stroke-width=\"3\" fill=\"white\"/>\n");
            text(svg, left + 660, y + 5, "middle", 14, ink,
                    display(r.logOR) + "  [" + display(r.lower) + ", " + display(r.upper) + "]");
            text(svg, width - 28, y + 5, "end", 14, ink, display(r.fdr));
            svg.append("</g>\n");
        }
        line(svg, 28, bottom + 59, 59, bottom + 59, HIGHLIGHT, 4);
        text(svg, 70, bottom + 64, "start", 15, ink, "Log OR > 0 and FDR < 0.05  (" + highlighted + ")");
        line(svg, 405, bottom + 59, 436, bottom + 59, OTHER, 4);
        text(svg, 447, bottom + 64, "start", 15, ink, "Other estimates");
        text(svg, width - 28, bottom + 64, "end", 14, muted, "Values rounded for display   •   See forest.tsv for precision");
        Files.writeString(path, svg.append("</svg>\n"));
    }

    private static String display(double value) {
        if (value == 0) return "0";
        double m = Math.abs(value);
        return String.format(Locale.ROOT, m >= 1000 || m < .001 ? "%.2e" : "%.3f", value);
    }

    private static String escape(String value) {
        return value.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;");
    }

    private static void text(StringBuilder svg, double x, int y, String anchor, int size, String fill, String label) {
        svg.append("<text x=\"").append(x).append("\" y=\"").append(y).append("\" text-anchor=\"")
                .append(anchor).append("\" font-size=\"").append(size).append("\" fill=\"").append(fill)
                .append("\">").append(escape(label)).append("</text>\n");
    }

    private static void line(StringBuilder svg, double x1, int y1, double x2, int y2, String color, int size) {
        svg.append("<line x1=\"").append(x1).append("\" y1=\"").append(y1)
                .append("\" x2=\"").append(x2).append("\" y2=\"").append(y2)
                .append("\" stroke=\"").append(color).append("\" stroke-width=\"").append(size).append("\"/>\n");
    }
}
