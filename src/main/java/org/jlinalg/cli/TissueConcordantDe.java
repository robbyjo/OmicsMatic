/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;

/** Applies P009's two-predictor gene test to one contrast in submitted row order. */
final class TissueConcordantDe {
    private TissueConcordantDe() {}

    static final String HELP = """
            concordant-de --input TESTS.tsv[.gz] --out NEW [--alpha 0.05]
              The first column contains the gene ID and may have an empty header as in pandas.
              Supply SpaGE p, Tangram p, SpaGE t and Tangram t from one contrast.
              Writes results.tsv for all rows and selected.tsv for strict dual-P and direction agreement.
            """;

    private static final List<String> COLUMNS = List.of("SpaGE p", "Tangram p", "SpaGE t", "Tangram t");

    static void run(Map<String,String> options, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path input = Path.of(FollowupSupport.required(options, "input"));
        double alpha = Double.parseDouble(options.getOrDefault("alpha", "0.05"));
        if (!(alpha > 0 && alpha < 1)) throw new IOException("Alpha must be strictly between zero and one.");
        manifest.put("input_sha256", FollowupSupport.hash(input));
        manifest.put("alpha", alpha);
        long tested = 0, up = 0, down = 0, missing = 0;
        String[] headings = {"gene", "reported_gene", "SpaGE p", "Tangram p", "SpaGE t", "Tangram t", "decision"};
        try (var reader = FollowupSupport.textReader(input); var csv = CSVFormat.TDF.parse(reader);
             var all = VariantScoreAnalysis.output(work, "results.tsv", headings);
             var selected = VariantScoreAnalysis.output(work, "selected.tsv", headings)) {
            var records = csv.iterator();
            if (!records.hasNext()) throw new IOException("Empty differential-expression table.");
            var header = records.next();
            var columns = new HashMap<String,Integer>();
            for (int i = 0; i < header.size(); i++) {
                if (columns.put(header.get(i), i) != null)
                    throw new IOException("Duplicate column " + header.get(i));
            }
            for (String label : COLUMNS) {
                if (columns.getOrDefault(label, 0) == 0)
                    throw new IOException("Supply gene IDs first and a column named " + label);
            }
            while (records.hasNext()) {
                CSVRecord row = records.next();
                if (row.size() != header.size() || row.get(0).isBlank())
                    throw new IOException("Check gene ID or field count at row " + row.getRecordNumber());
                double p1 = number(row, columns.get("SpaGE p"), true);
                double p2 = number(row, columns.get("Tangram p"), true);
                double t1 = number(row, columns.get("SpaGE t"), false);
                double t2 = number(row, columns.get("Tangram t"), false);
                String decision;
                if (Double.isNaN(p1) || Double.isNaN(p2) || Double.isNaN(t1) || Double.isNaN(t2)) {
                    decision = "MISSING";
                    missing++;
                } else if (p1 >= alpha || p2 >= alpha) {
                    decision = "P_THRESHOLD";
                } else if (t1 > 0 && t2 > 0) {
                    decision = "UP";
                    up++;
                } else if (t1 < 0 && t2 < 0) {
                    decision = "DOWN";
                    down++;
                } else {
                    decision = "DIRECTION";
                }
                String gene = row.get(0);
                int first = gene.offsetByCodePoints(0, 1);
                String display = gene.substring(0, first).toUpperCase(Locale.ROOT) + gene.substring(first).toLowerCase(Locale.ROOT);
                Object[] fields = {gene, display, row.get(columns.get("SpaGE p")), row.get(columns.get("Tangram p")),
                        row.get(columns.get("SpaGE t")), row.get(columns.get("Tangram t")), decision};
                all.printRecord(fields);
                if (decision.equals("UP") || decision.equals("DOWN")) selected.printRecord(fields);
                tested++;
            }
        }
        manifest.put("rows", tested);
        manifest.put("up", up);
        manifest.put("down", down);
        manifest.put("missing_rows", missing);
        if (missing > 0) warnings.add(missing + " rows lack complete dual-predictor statistics. See results.tsv.");
        if (tested == 0) warnings.add("No gene tests were supplied. Check the source contrast and input.");
    }

    private static double number(CSVRecord row, int column, boolean probability) throws IOException {
        String x = row.get(column).trim();
        if (x.isEmpty() || x.equals(".") || x.equalsIgnoreCase("NA") || x.equalsIgnoreCase("NaN")) return Double.NaN;
        double value;
        try {
            value = switch (x.toLowerCase(Locale.ROOT)) {
                case "inf", "+inf", "+infinity" -> Double.POSITIVE_INFINITY;
                case "-inf" -> Double.NEGATIVE_INFINITY;
                default -> Double.parseDouble(x);
            };
        } catch (NumberFormatException ex) {
            throw new IOException("Invalid statistic at row " + row.getRecordNumber() + ": " + x, ex);
        }
        if (probability && !(value >= 0 && value <= 1))
            throw new IOException("P value outside [0,1] at row " + row.getRecordNumber());
        return value;
    }
}
