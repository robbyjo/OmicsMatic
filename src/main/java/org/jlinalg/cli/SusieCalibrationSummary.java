/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.apache.commons.csv.CSVFormat;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Figure S3 counts phenotype/set identities, not the number of variant membership rows. */
final class SusieCalibrationSummary {
    private SusieCalibrationSummary() {}

    private static final List<String> TYPES = List.of("eqtl", "pcqtl");
    private static final List<String> HEADER = List.of("arm", "type", "phenotype_id", "cs_id");

    private record Group(String arm, String type) {}
    private record CredibleSet(String phenotype, String set) {}

    private static final class Counts {
        final Set<String> withSignal = new HashSet<>();
        final Set<CredibleSet> sets = new HashSet<>();
    }

    static void write(Path dir, Map<String,List<String>> roster, Path sets) throws IOException {
        write(dir, roster, sets, false);
    }

    static void write(Path dir, Map<String,List<String>> roster, Path sets, boolean originalOnly)
            throws IOException {
        if (!roster.keySet().equals(Set.copyOf(TYPES)))
            throw new IOException("Provide both eqtl and pcqtl phenotype rosters, including zero-set phenotypes");
        var known = new LinkedHashMap<String,Set<String>>();
        for (String type : TYPES) {
            var ids = new HashSet<String>();
            List<String> entries = roster.get(type);
            if (entries == null || entries.isEmpty()) throw new IOException("Empty " + type + " roster");
            for (String id : entries) {
                if (!identifier(id) || !ids.add(id))
                    throw new IOException("Check missing or repeated phenotype IDs in the " + type + " roster");
            }
            known.put(type, ids);
        }
        int total = known.get("eqtl").size();
        if (total != known.get("pcqtl").size())
            throw new IOException("Figure S3 requires equal numbers of eqtl and pcqtl phenotypes");

        var counts = new LinkedHashMap<Group,Counts>();
        for (String arm : originalOnly ? List.of("original") : List.of("original", "shuffled"))
            for (String type : TYPES) counts.put(new Group(arm, type), new Counts());

        var format = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
        try (var table = AnalysisFileSupport.open(sets, format, HEADER.toArray(String[]::new))) {
            if (!table.getHeaderNames().subList(0, HEADER.size()).equals(HEADER))
                throw new IOException("Start the set table with arm, type, phenotype_id and cs_id, in that order");
            for (var row : table) {
                if (!row.isConsistent()) throw new IOException("Incorrect set table width at row " + row.getRecordNumber());
                Group group = new Group(row.get(0), row.get(1));
                Counts groupCounts = counts.get(group);
                if (groupCounts == null)
                    throw new IOException("Unexpected arm or type at set row " + row.getRecordNumber()
                            + (originalOnly ? ". Original-only input cannot include shuffled rows" : ""));
                String id = row.get(2), cs = row.get(3);
                if (!known.get(group.type()).contains(id) || !identifier(cs))
                    throw new IOException("Unknown phenotype or missing cs_id at set row " + row.getRecordNumber());
                groupCounts.withSignal.add(id);
                groupCounts.sets.add(new CredibleSet(id, cs));
            }
        }

        try (var summary = output(dir, "summary.tsv", "arm", "type", "phenotypes",
                "with_signal", "num_cs", "frac_signal")) {
            for (var entry : counts.entrySet()) {
                Group group = entry.getKey();
                Counts c = entry.getValue();
                int hits = c.withSignal.size();
                summary.printRecord(group.arm(), group.type(), total, hits, c.sets.size(), (double) hits / total);
            }
        }
        if (originalOnly) return;

        int a = counts.get(new Group("original", "eqtl")).sets.size();
        int b = counts.get(new Group("original", "pcqtl")).sets.size();
        int c = counts.get(new Group("shuffled", "eqtl")).sets.size();
        int d = counts.get(new Group("shuffled", "pcqtl")).sets.size();
        writeFisher(dir, a, b, c, d);
    }

    static void writeFisher(Path dir, int a, int b, int c, int d) throws IOException {
        double odds = ((double) a * d) / ((double) b * c);
        try (var test = output(dir, "fisher.tsv", "original_eqtl", "original_pcqtl",
                "shuffled_eqtl", "shuffled_pcqtl", "odds_ratio", "p_two_sided")) {
            test.printRecord(a, b, c, d, Double.isInfinite(odds) ? "Inf" : Double.toString(odds), fisher(a, b, c, d));
        }
    }

    static boolean identifier(String s) {
        return s != null && !s.isBlank() && s.equals(s.strip()) && !s.equalsIgnoreCase("NA")
                && !s.equalsIgnoreCase("NaN") && !s.equals(".") && !s.contains("\uFFFD")
                && s.chars().noneMatch(Character::isISOControl);
    }

    /** SciPy's two-sided fixed-margin probability ordering, with its relative 1e-14 tolerance. */
    static double fisher(int a, int b, int c, int d) {
        if (a < 0 || b < 0 || c < 0 || d < 0)
            throw new IllegalArgumentException("Fisher counts must be nonnegative");
        // Scale the observed table to one. Traverse both directions by exchanging columns.
        // A zero margin has a single feasible table, so both loops are empty.
        BigDecimal tail = BigDecimal.ONE, total = BigDecimal.ONE;
        BigDecimal limit = new BigDecimal("1.00000000000001");
        for (int side = 0; side < 2; side++) {
            long x = side == 0 ? a : b, y = side == 0 ? b : a;
            long z = side == 0 ? c : d, w = side == 0 ? d : c;
            BigDecimal weight = BigDecimal.ONE;
            while (y > 0 && z > 0) {
                // p(x+1) / p(x) = yz / ((x+1)(w+1)).
                BigDecimal numerator = BigDecimal.valueOf(y--).multiply(BigDecimal.valueOf(z--));
                BigDecimal denominator = BigDecimal.valueOf(++x).multiply(BigDecimal.valueOf(++w));
                weight = weight.multiply(numerator).divide(denominator, MathContext.DECIMAL128);
                if (weight.compareTo(limit) <= 0) tail = tail.add(weight, MathContext.DECIMAL128);
                total = total.add(weight, MathContext.DECIMAL128);
                // Beyond the mode the ratio decreases. Even billions of smaller terms
                // at this scale cannot move the double-precision tail sum.
                if (weight.scale() - weight.precision() > 34) break;
            }
        }
        return tail.divide(total, MathContext.DECIMAL128).doubleValue();
    }
}
