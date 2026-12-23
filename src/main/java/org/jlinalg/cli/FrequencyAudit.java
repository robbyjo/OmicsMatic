/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.stats.FisherTables;
import org.jlinalg.stats.RoundedFrequency;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Independently check prevalence and two-sided Fisher labels without filling in missing counts. */
final class FrequencyAudit {
    private FrequencyAudit() {}

    private static final Map<String,String> FIGURE = Map.of(
            "PHIP", "<0.001", "ASXL2", "<0.001", "INFL3", "0.005", "MN1", "0.005",
            "MYC", "0.003", "SRSF2", "0.01", "TUBB8B", "0.005", "WNK2", "<0.001");

    private record Label(String text, BigDecimal value, boolean upper) {
        static Label parse(String text) throws IOException {
            if (text.equals("NA")) return null;
            if (!text.matches("<?[01](?:\\.[0-9]{1,16})?"))
                throw new IOException("Use a decimal P, a strict upper bound such as <0.001, or NA");
            boolean upper = text.startsWith("<");
            var p = new BigDecimal(upper ? text.substring(1) : text);
            if (p.compareTo(BigDecimal.ONE) > 0 || (upper && p.signum() == 0))
                throw new IOException("Check reported_p probability or bound");
            return new Label(text, p, upper);
        }

        boolean matches(FisherTables.Result test) {
            BigDecimal numerator = new BigDecimal(test.tail());
            BigDecimal denominator = new BigDecimal(test.denominator());
            return upper ? numerator.compareTo(value.multiply(denominator)) < 0
                    : numerator.divide(denominator, value.scale(), RoundingMode.HALF_UP).compareTo(value) == 0;
        }
    }

    private record Row(String gene, int n, int carriers, RoundedFrequency frequency,
                       Label label, String figureGene) {
        FisherTables.Result test(int m, int k) {
            return FisherTables.fisherTwoSidedR(carriers, n - carriers, k, m - k);
        }
    }

    private static int integer(String text, String field, int min, int max) throws IOException {
        if (text != null && text.matches("[0-9]{1,9}")) {
            int value = Integer.parseInt(text);
            if (value >= min && value <= max) return value;
        }
        throw new IOException("Use an integer from " + min + " to " + max + " for " + field);
    }

    private static List<Row> readTable(Path path) throws IOException {
        var rows = new ArrayList<Row>();
        var ids = new HashSet<String>();
        try (var reader = Files.newBufferedReader(path)) {
            String header = "gene\tdiscovery_n\tdiscovery_carriers\tcomparison_percent\treported_p";
            if (!header.equals(reader.readLine())) throw new IOException("Expected TSV header " + header);
            for (String line; (line = reader.readLine()) != null;) {
                String[] v = line.split("\t", -1);
                if (v.length != 5) throw new IOException("Expected five fields at line " + (rows.size() + 2));
                if (v[0].isEmpty() || v[0].equals("NA") || v[0].equals("-") || !ids.add(v[0])
                        || v[0].codePoints().anyMatch(c -> Character.isWhitespace(c) || Character.isSpaceChar(c)
                                || Character.isISOControl(c)))
                    throw new IOException("Use unique nonmissing gene IDs without whitespace at line " + (rows.size() + 2));
                int n = integer(v[1], "discovery_n", 1, 999_999_999);
                int a = integer(v[2], "discovery_carriers", 0, n);
                if (!v[3].matches("[0-9]{1,3}(?:\\.[0-9]{1,6})?"))
                    throw new IOException("Use plain comparison_percent values such as 25.00");
                rows.add(new Row(v[0], n, a, new RoundedFrequency(new BigDecimal(v[3])), Label.parse(v[4]), "NA"));
            }
        }
        if (rows.isEmpty()) throw new IOException("Supply at least one frequency");
        return rows;
    }

    private static List<Row> study(AnalysisFileSupport.Pin file, Path dir, Map<String,Object> meta,
                                   List<String> warnings) throws IOException {
        AmlRecurrence.published(file, dir, meta, warnings);
        var rows = new ArrayList<Row>();
        var linked = new HashSet<String>();
        for (var cells : CnaBurdenWorkbook.read(file.path(), 1)) {
            String gene = cells.get(0);
            String figureGene = gene.equals("IFNL3") ? "INFL3" : gene;
            var label = Label.parse(FIGURE.getOrDefault(figureGene, "NA"));
            if (label != null) linked.add(figureGene);
            int a = RoundedFrequency.fromFraction(AmlRecurrence.fraction(cells.get(1)), 2).counts(100).uniqueOrMissing();
            var frequency = RoundedFrequency.fromFraction(AmlRecurrence.fraction(cells.get(2)), 2);
            rows.add(new Row(gene, 100, a, frequency, label, figureGene));
        }
        if (!linked.equals(FIGURE.keySet())) throw new IOException("Check Figure 1c annotations against Table 1");
        warnings.add("DISCREPANCY. Figure 1c prints INFL3. Pairing it with Table 1 IFNL3 is an assumption."
                + " Confirm the gene and the original counts with the authors.");
        warnings.add("Table 1 uses 323 people. The 531 initial and 762 total samples are alternative denominators"
                + " for an arithmetic check only. Do not substitute samples for independent patients.");
        return rows;
    }

    private static BigDecimal probability(FisherTables.Result test) {
        return new BigDecimal(test.tail()).divide(new BigDecimal(test.denominator()), MathContext.DECIMAL128);
    }

    private static void scan(List<Row> rows, int max, Path dir, List<String> warnings) throws IOException {
        int best = 0;
        try (var out = output(dir, "denominators.tsv", "comparison_n", "genes", "compatible", "unique",
                "ambiguous", "incompatible")) {
            for (int m = 1; m <= max; m++) {
                int unique = 0, ambiguous = 0;
                for (Row row : rows) {
                    int size = row.frequency.counts(m).size();
                    if (size == 1) unique++;
                    if (size > 1) ambiguous++;
                }
                int compatible = unique + ambiguous;
                best = Math.max(best, compatible);
                out.printRecord(m, rows.size(), compatible, unique, ambiguous, rows.size() - compatible);
            }
        }
        if (best < rows.size()) warnings.add("No common denominator from 1 to " + max + " fits every percentage."
                + " Check the displayed precision, eligibility and coverage for each gene.");
    }

    private static void checkWork(List<Row> rows, Set<Integer> sizes, int max, int relax) throws IOException {
        if ((long) rows.size() * max > 50_000_000L || (long) rows.size() * sizes.size() > 2_000_000L)
            throw new IOException("Narrow the scan or split the input table into smaller batches");
        long work = 0;
        for (Row row : rows) {
            for (int m : sizes) {
                long tests = row.label == null ? 0 : m + 1L;
                if (relax >= 0 && m == sizes.iterator().next() && row.frequency.counts(m).size() == 0) {
                    var relaxed = relaxed(row.frequency, relax);
                    if (relaxed != null) tests += relaxed.counts(m).size();
                }
                if (tests == 0) continue;
                if (row.n + (long) m > FisherTables.MAX_TOTAL)
                    throw new IOException("Fisher tests require a combined sample size at most " + FisherTables.MAX_TOTAL);
                work += tests * (row.n + m);
                if (work > 50_000_000L)
                    throw new IOException("Too many exact calculations. Split the table or reduce --comparison-n");
            }
        }
    }

    // Only test a change of stated precision. Never change the value itself.
    private static RoundedFrequency relaxed(RoundedFrequency frequency, int decimals) {
        var value = frequency.percent();
        if (decimals < 0 || decimals >= value.scale() || value.stripTrailingZeros().scale() > decimals)
            return null;
        return new RoundedFrequency(value.setScale(decimals));
    }

    private static void evaluate(List<Row> rows, Set<Integer> sizes, int relax, Path dir,
                                 List<String> warnings) throws IOException {
        int unmatched = 0, incompatible = 0, ambiguous = 0, scenarios = 0;
        int primary = sizes.iterator().next();
        try (var counts = output(dir, "counts.tsv", "gene", "comparison_n", "percent", "decimals",
                     "count_min", "count_max", "candidates", "status");
             var labels = output(dir, "labels.tsv", "gene", "discovery_n", "discovery_carriers", "comparison_n",
                     "reported_p", "p_matches", "joint_matches", "figure_gene");
             var matches = output(dir, "matches.tsv", "gene", "comparison_n", "comparison_carriers",
                     "fisher_two_sided_p", "percent_matches");
             var sensitivity = output(dir, "sensitivity.tsv", "gene", "discovery_n", "discovery_carriers",
                     "comparison_n", "percent", "decimals", "comparison_carriers",
                     "discovery_minus_comparison_pp", "fisher_two_sided_p")) {
            for (int m : sizes) {
                for (Row row : rows) {
                    var range = row.frequency.counts(m);
                    var value = row.frequency.percent();
                    boolean missing = range.size() == 0;
                    if (missing) incompatible++;
                    if (range.size() > 1) ambiguous++;
                    counts.printRecord(row.gene, m, value.toPlainString(), value.scale(),
                            missing ? "NA" : range.lower(), missing ? "NA" : range.upper(), range.size(),
                            missing ? "INCOMPATIBLE" : range.size() == 1 ? "UNIQUE" : "AMBIGUOUS");
                    if (row.label != null) {
                        int hits = 0, joint = 0;
                        for (int k = 0; k <= m; k++) {
                            var test = row.test(m, k);
                            if (!row.label.matches(test)) continue;
                            hits++;
                            if (range.contains(k)) joint++;
                            matches.printRecord(row.gene, m, k, probability(test), range.contains(k) ? 1 : 0);
                        }
                        labels.printRecord(row.gene, row.n, row.carriers, m, row.label.text, hits, joint, row.figureGene);
                        if (joint == 0) unmatched++;
                    }
                    if (!missing || m != primary) continue;
                    var alternative = relaxed(row.frequency, relax);
                    if (alternative == null) continue;
                    var possible = alternative.counts(m);
                    for (int k = possible.lower(); k <= possible.upper(); k++) {
                        double delta = 100.0 * ((long) row.carriers * m - (long) k * row.n) / ((long) row.n * m);
                        sensitivity.printRecord(row.gene, row.n, row.carriers, m, alternative.percent().toPlainString(),
                                relax, k, delta, probability(row.test(m, k)));
                        scenarios++;
                    }
                }
            }
        }
        if (incompatible > 0 || ambiguous > 0)
            warnings.add(incompatible + " incompatible and " + ambiguous + " ambiguous gene and denominator pairs."
                    + " Inspect counts.tsv. Obtain original unrounded counts before testing an association.");
        if (unmatched > 0) warnings.add(unmatched + " P labels across the selected denominators have no joint match."
                + " Check sample selection, denominators, test definition and precision.");
        if (relax >= 0) warnings.add("SENSITIVITY ONLY. " + scenarios + " hypothetical counts at " + primary
                + " under relaxed precision. Keep the primary results unchanged. Confirm reporting precision with the authors.");
    }

    static void run(AnalysisFileSupport.Pin file, Path dir, Map<String,String> opts, Map<String,Object> meta,
                    List<String> warnings) throws IOException {
        List<Row> rows;
        var sizes = new LinkedHashSet<Integer>();
        int scan, relax;
        switch (opts.getOrDefault("source", "")) {
            case "r006" -> {
                if (!Collections.disjoint(opts.keySet(), List.of("scan-max", "comparison-n", "relax-decimals")))
                    throw new IOException("Remove table options for --source r006. The workbook audit has fixed settings");
                rows = study(file, dir, meta, warnings);
                sizes.addAll(List.of(323, 531, 762));
                scan = 762;
                relax = 0;
                meta.put("figure", "10.1038/s41588-024-01929-x Figure 1c");
            }
            case "table" -> {
                for (String s : opts.getOrDefault("comparison-n", "").split(",", -1)) {
                    if (!sizes.add(integer(s, "--comparison-n", 1, 1_000_000)))
                        throw new IOException("Use distinct denominators in --comparison-n");
                }
                int largest = Collections.max(sizes);
                scan = opts.containsKey("scan-max") ? integer(opts.get("scan-max"), "--scan-max", largest, 1_000_000)
                        : largest;
                relax = opts.containsKey("relax-decimals")
                        ? integer(opts.get("relax-decimals"), "--relax-decimals", 0, 5) : -1;
                rows = readTable(file.path());
                meta.put("source", "aggregate frequencies");
            }
            default -> throw new IOException("Choose --source table or --source r006");
        }
        AmlRecurrence.verify(file);
        checkWork(rows, sizes, scan, relax);
        scan(rows, scan, dir, warnings);
        evaluate(rows, sizes, relax, dir, warnings);
        meta.put("scan_max", scan);
        meta.put("comparison_sizes", List.copyOf(sizes));
        meta.put("genes", rows.size());
        if (relax >= 0) meta.put("relax_decimals", relax);
        warnings.add("Candidate counts depend on half-up rounding and the stated denominators."
                + " A match cannot establish a cohort or patient assignments. Check original counts and sample independence.");
    }
}
