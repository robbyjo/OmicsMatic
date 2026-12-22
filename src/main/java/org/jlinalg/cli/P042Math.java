/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.P042SomaticQcCli.decimal;
import static org.jlinalg.cli.P042SomaticQcCli.identifier;

/** Mroz and Rocco MATH on already selected tumour loci. No caller selection or reconciliation. */
final class P042Math {
    private P042Math() {}
    static final String HELP = """
            p042-somatic-qc math --input prepared.tsv --out NEW [--cutoff 40]
            p042-somatic-qc math --scores supplied.tsv --out NEW [--cutoff 40]
            Give one UTF-8 TSV. Use sample, series, locus, tumor_vaf or sample, series, math.
            Separate columns with tabs. Keep each caller or reviewed series separate.
            Supply unique prepared loci and fractions in [0,1]. No implicit VAF filter.
            A dash means unavailable. A missing value withholds the sample's score in that series.
            MATH = 100 * 1.4826 * median absolute deviation / median VAF.
            At or above the cutoff is HIGH. The P042 default 40 is specific to CUBRICS.
            Check scores.tsv, summary.tsv and WARNINGS.md. Keep results private.
            SKIP3. Supply the missing table. FAIL2. Check identifiers, values and duplicate loci.
            See docs/literature/math-score.md for conflicting published group sizes.
            """;
    private static final BigDecimal FACTOR = new BigDecimal("1.4826");
    private static final BigDecimal MAX = FACTOR.movePointRight(2);
    private record Key(String sample, String series) {}
    private static final class Sample {
        final Set<String> loci = new HashSet<>();
        final List<BigDecimal> values = new ArrayList<>();
        int missing;
    }
    private static final class Counts {
        int low, equal, high, unknown;
    }
    private record Score(BigDecimal median, BigDecimal mad, BigDecimal scaled, BigDecimal math,
                         int comparison, String status) {
        static Score unknown(String why) {
            return new Score(null, null, null, null, 0, why);
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            var opts = options(args, Set.of("input", "scores", "out", "cutoff"));
            return VariantScoreAnalysis.execute("p042-somatic-qc", "math", Map.of("out", required(opts, "out")),
                    out, err, (dir, meta, warnings) -> analyze(opts, dir, meta, warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check p042-somatic-qc math --help.");
            return 2;
        }
    }

    private static BigDecimal value(String text, String field, BigDecimal upper) {
        if (text.length() <= 128) {
            BigDecimal n = decimal(text, field);
            if (n == null || (n.scale() >= -128 && n.scale() <= 128 && n.compareTo(upper) <= 0)) return n;
        }
        throw new IllegalArgumentException("Check " + field + " range and precision");
    }

    private static Map<Key,Sample> read(Path path, boolean supplied) throws IOException {
        var groups = new LinkedHashMap<Key,Sample>();
        try (var in = Files.newBufferedReader(path)) {
            String header = "sample\tseries\t" + (supplied ? "math" : "locus\ttumor_vaf");
            if (!header.equals(in.readLine())) throw new IOException("Expected TSV header " + header);
            long line = 1;
            for (String s; (s = in.readLine()) != null;) {
                line++;
                String[] v = s.split("\t", -1);
                if (v.length != (supplied ? 3 : 4) || !identifier(v[0]) || !identifier(v[1])
                        || (!supplied && !identifier(v[2])))
                    throw new IOException("Check field count and IDs on line " + line);
                Sample sample = groups.computeIfAbsent(new Key(v[0], v[1]), k -> new Sample());
                if (!sample.loci.add(supplied ? "" : v[2]))
                    throw new IOException("Duplicate " + (supplied ? "sample in series" : "locus in sample and series")
                            + " on line " + line);
                try {
                    BigDecimal x = supplied ? value(v[2], "math", MAX) : value(v[3], "tumor_vaf", BigDecimal.ONE);
                    if (x == null) sample.missing++;
                    else sample.values.add(x);
                } catch (IllegalArgumentException bad) {
                    throw new IOException("Line " + line + ". " + bad.getMessage());
                }
            }
        }
        return groups;
    }

    private static BigDecimal median(List<BigDecimal> values) {
        values.sort(null);
        int n = values.size();
        return values.get((n - 1) / 2).add(values.get(n / 2)).divide(BigDecimal.valueOf(2));
    }

    private static Score score(Sample s, boolean supplied, BigDecimal cutoff) {
        if (s.missing > 0) return Score.unknown("MISSING_VALUE");
        if (supplied) {
            var x = s.values.get(0);
            return new Score(null, null, null, x, x.compareTo(cutoff), "SUPPLIED");
        }
        if (s.values.size() < 2) return Score.unknown("TOO_FEW_LOCI");
        BigDecimal center = median(s.values);
        s.values.replaceAll(x -> x.subtract(center).abs());
        BigDecimal mad = median(s.values);
        BigDecimal scaled = mad.multiply(FACTOR);
        if (center.signum() == 0) return new Score(center, mad, scaled, null, 0, "ZERO_MEDIAN");
        BigDecimal numerator = scaled.movePointRight(2);
        // Compare before division so display rounding cannot change the stratum.
        int cmp = numerator.compareTo(cutoff.multiply(center));
        return new Score(center, mad, scaled, numerator.divide(center, MathContext.DECIMAL128), cmp, "COMPUTED");
    }

    private static String show(BigDecimal x) {
        return x == null ? "-" : x.stripTrailingZeros().toPlainString();
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        boolean supplied = opts.containsKey("scores");
        if (!supplied && !opts.containsKey("input"))
            throw new VariantScoreAnalysis.Unavailable("Supply --input or --scores");
        if (supplied && opts.containsKey("input")) throw new IOException("Use only one of --input and --scores");
        BigDecimal cutoff = value(opts.getOrDefault("cutoff", "40"), "cutoff", MAX);
        if (cutoff == null || cutoff.signum() == 0) throw new IOException("Choose a positive numeric cutoff");
        var pin = AnalysisFileSupport.input(opts, supplied ? "scores" : "input");
        var groups = read(pin.path(), supplied);
        var totals = new LinkedHashMap<String,Counts>();
        int unknown = 0;
        try (var writer = Files.newBufferedWriter(dir.resolve("scores.tsv"))) {
            writer.write("sample\tseries\tloci\tmissing_values\tmedian_vaf\traw_mad\tscaled_mad\tmath\tcutoff\tgroup\tstatus\n");
            for (var e : groups.entrySet()) {
                var k = e.getKey();
                Sample s = e.getValue();
                Score result = score(s, supplied, cutoff);
                var count = totals.computeIfAbsent(k.series, z -> new Counts());
                String group;
                if (result.math == null) {
                    unknown++;
                    count.unknown++;
                    group = "UNRESOLVED";
                } else if (result.comparison < 0) {
                    group = "LOW";
                    count.low++;
                } else {
                    group = "HIGH";
                    count.high++;
                    if (result.comparison == 0) count.equal++;
                }
                writer.write(String.join("\t", k.sample, k.series, supplied ? "-" : Integer.toString(s.loci.size()),
                        Integer.toString(s.missing), show(result.median), show(result.mad), show(result.scaled),
                        show(result.math), show(cutoff), group, result.status) + "\n");
            }
        }
        try (var writer = Files.newBufferedWriter(dir.resolve("summary.tsv"))) {
            writer.write("series\tsamples\tcutoff\tlow\thigh\tequal_in_high\tunresolved\n");
            for (var e : totals.entrySet()) {
                Counts c = e.getValue();
                writer.write(e.getKey() + "\t" + (c.low + c.high + c.unknown) + "\t" + show(cutoff) + "\t"
                        + c.low + "\t" + c.high + "\t" + c.equal + "\t" + c.unknown + "\n");
            }
        }
        pin.check();
        if (!pin.sha256().equals(hash(pin.path()))) throw new IOException("Input changed during scoring");
        meta.put("input_sha256", Map.of(supplied ? "scores" : "input", pin.sha256()));
        meta.put("method", supplied ? "Supplied MATH scores" : "Mroz and Rocco 2013, MAD constant 1.4826");
        meta.put("cutoff_inclusive", show(cutoff));
        meta.put("sample_series", groups.size());
        meta.put("unresolved", unknown);
        if (unknown == groups.size()) warnings.add("NO_RESULT. Supply evaluable samples in a new directory.");
        if (unknown > 0) warnings.add("UNRESOLVED (" + unknown + "). Review scores.tsv. Supply complete values,"
                + " at least two selected loci per calculation and a positive median. No values were imputed.");
        if (supplied) warnings.add("Supplied scores were grouped as written. Check full precision and scaling before use.");
        else warnings.add("Confirm the original locus selection. No VAF filter or caller reconciliation was applied.");
        warnings.add("P042 CUBRICS uses 40. Figure 5a gives 18 high and 27 low. Tables 1 and 7 in the supplement"
                + " give 22 high and 23 low. Resolve the discrepancy before study interpretation. Check cohort applicability.");
        warnings.add("CancerVision execution is skipped. Keep results private. Research use only.");
    }
}
