/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.DoubleSummaryStatistics;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.sequence.Deseq2IndependentFiltering;

/** The expression bins and cumulative read fractions used by dupRadar. */
final class DupRadarExpressionBins {
    private DupRadarExpressionBins() {}

    static final String HELP = """
        dupradar expression-bins --rates FILE --out NEW [--upper P[,P...]] [--width W]
          Writes bins.tsv and members.tsv from uniquely mapped RPK and duplicate counts.
          Defaults to 20 five-percent intervals. Supply --upper when changing --width.
          Each bin includes its lower bound and excludes its upper bound, even at 100%.
          The cumulative fraction sums duplicate reads and all reads below the upper bound.
        """;

    private record Gene(long row, String id, double rpk, String rate, BigDecimal duplicates, BigDecimal all) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && Set.of("--help", "-h", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("rates", "out", "upper", "width"));
            return VariantScoreAnalysis.execute("dupRadar", "expression-bins", options, out, err,
                    (work, manifest, warnings) -> summarize(options, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See dupradar expression-bins --help.");
            return 2;
        }
    }

    private static List<Double> probabilities(Map<String,String> options, double width) {
        var probabilities = new ArrayList<Double>();
        if (options.containsKey("upper")) {
            for (String part : options.get("upper").split(",", -1)) {
                double p = Double.parseDouble(part.strip());
                if (!Double.isFinite(p) || p < width || p > 1)
                    throw new IllegalArgumentException("Each --upper probability must lie between --width and 1");
                if (probabilities.contains(p)) throw new IllegalArgumentException("Repeated --upper value " + p);
                probabilities.add(p);
            }
        } else {
            if (width != 0.05) throw new IllegalArgumentException("Supply --upper for the requested --width");
            for (int i = 1; i <= 20; i++) probabilities.add(i / 20.0);
        }
        return probabilities;
    }

    private static void summarize(Map<String,String> options, Path work, Map<String,Object> manifest,
                                  List<String> warnings) throws IOException {
        double width = Double.parseDouble(options.getOrDefault("width", "0.05"));
        if (!Double.isFinite(width) || width <= 0 || width > 1)
            throw new IllegalArgumentException("--width must be greater than zero and at most one");
        List<Double> upper = probabilities(options, width);
        Path rates = Path.of(FollowupSupport.required(options, "rates"));
        String digest = FollowupSupport.hash(rates);
        List<Gene> genes = read(rates);
        double[] rpk = genes.stream().mapToDouble(Gene::rpk).sorted().toArray();
        int empty = 0, undefined = 0;
        try (var bins = VariantScoreAnalysis.output(work, "bins.tsv", "lower_p", "upper_p", "lower_RPK",
                     "upper_RPK", "genes", "mean_RPK_1dp", "cumulative_dups", "cumulative_all",
                     "cumulative_dup_fraction");
             var members = VariantScoreAnalysis.output(work, "members.tsv", "upper_p", "input_row", "ID",
                     "RPK", "dupRate")) {
            for (double p : upper) {
                double lower = Deseq2IndependentFiltering.quantile7(rpk, p - width);
                double upperRpk = Deseq2IndependentFiltering.quantile7(rpk, p);
                BigDecimal duplicates = BigDecimal.ZERO, all = BigDecimal.ZERO;
                var expression = new DoubleSummaryStatistics();
                for (Gene gene : genes) {
                    if (gene.rpk() >= upperRpk) continue;
                    duplicates = duplicates.add(gene.duplicates());
                    all = all.add(gene.all());
                    if (gene.rpk() >= lower) {
                        expression.accept(gene.rpk());
                        members.printRecord(p, gene.row(), gene.id(), gene.rpk(), gene.rate());
                    }
                }
                long count = expression.getCount();
                if (count == 0) empty++;
                if (all.signum() == 0) undefined++;
                double mean = count == 0 ? Double.NaN : roundOneDecimal(expression.getAverage());
                bins.printRecord(p - width, p, lower, upperRpk, count, mean, duplicates.stripTrailingZeros().toPlainString(),
                        all.stripTrailingZeros().toPlainString(), all.signum() == 0 ? Double.NaN : duplicates.doubleValue() / all.doubleValue());
            }
        }
        if (!digest.equals(FollowupSupport.hash(rates))) throw new IOException("Input changed during analysis: " + rates);
        manifest.put("rates_sha256", digest);
        manifest.put("input_rows", genes.size());
        manifest.put("upper_probabilities", upper);
        manifest.put("probability_width", width);
        if (empty > 0 || undefined > 0) warnings.add("WARN. " + empty + " expression bins were empty and "
                + undefined + " cumulative fractions had zero total reads. See bins.tsv for NaN values. "
                + "Repeated RPK cutoffs and strict upper bounds can leave bins empty.");
    }

    private static List<Gene> read(Path path) throws IOException {
        var result = new ArrayList<Gene>();
        try (var reader = FollowupSupport.textReader(path);
             var rows = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).setAllowMissingColumnNames(true).get().parse(reader)) {
            var header = rows.getHeaderNames();
            if (new HashSet<>(header).size() != header.size() ||
                    !header.containsAll(List.of("ID", "RPK", "dupRate", "dupsPerId", "allCounts")))
                throw new IOException("Supply each required rates column once: ID, RPK, dupRate, dupsPerId and allCounts");
            for (CSVRecord row : rows) {
                if (!row.isConsistent() || row.get("ID").isBlank())
                    throw new IOException("Malformed rates table at data row " + row.getRecordNumber());
                try {
                    double rpk = Double.parseDouble(row.get("RPK"));
                    String rate = row.get("dupRate");
                    double fraction = rate.equals("NA") ? Double.NaN : Double.parseDouble(rate);
                    BigDecimal duplicates = new BigDecimal(row.get("dupsPerId"));
                    BigDecimal all = new BigDecimal(row.get("allCounts"));
                    if (!Double.isFinite(rpk) || rpk < 0 || fraction < 0 || fraction > 1 ||
                            duplicates.signum() < 0 || all.compareTo(duplicates) < 0 || !Double.isFinite(all.doubleValue())) throw new NumberFormatException();
                    result.add(new Gene(row.getRecordNumber(), row.get("ID"), rpk, rate, duplicates, all));
                } catch (IllegalArgumentException ex) {
                    throw new IOException("Invalid RPK, duplication fraction or counts at data row " + row.getRecordNumber(), ex);
                }
            }
        }
        if (result.isEmpty()) throw new IOException("The rates table contains no genes");
        return result;
    }

    // R compares distances to both decimal neighbors and rounds exact ties to even.
    private static double roundOneDecimal(double value) {
        if (value >= 0x1.0p52) return value;
        double scaled = value * 10, integer = Math.floor(scaled);
        double lower = integer / 10, upper = Math.ceil(scaled) / 10;
        double below = value - lower, above = upper - value;
        return above < below || (above == below && integer % 2 == 1) ? upper : lower;
    }
}
