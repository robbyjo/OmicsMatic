/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.*;
import java.nio.file.*;
import java.util.*;

import static java.math.BigDecimal.ONE;
import static org.jlinalg.cli.SevenBridgesQc.decimal;
import static org.jlinalg.cli.SevenBridgesQc.fraction;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** UKB R047. Reconstruct the deCODE report from Table S23, then apply Figure S14. */
final class DecodeQc {
    private DecodeQc() {}

    static final String INPUT = "sample\tauto_mean_coverage\tauto_pct_exc_dupe\tauto_pct_exc_overlap"
            + "\tauto_pct_exc_adapter\tauto_pct_exc_total\tauto_pct_15x\tgenome_mean_coverage"
            + "\tgenome_pct_exc_dupe\tgenome_pct_exc_overlap\tgenome_pct_exc_adapter\tgenome_pct_exc_total"
            + "\tgenome_territory\tnx\tdouble_error_fraction\tfreemix\treads_properly_paired"
            + "\treads_mapped\tnon_ref_genotype_concordance";
    static final String HELP = """

            Separate R047 deCODE review from existing summaries (local, Table S23 and Figure S14)
            seven-bridges-qc decode --input measurements.tsv --out NEW
            """ + INPUT + """

            seven-bridges-qc decode --reports reports.tsv --out NEW
            """ + DecodeReports.HEADER + """

            Supply one TSV in the exact column order shown. Use fractions for PCT, FREEMIX,
            double error and concordance. Only supply NX from .sexcheck. For unavailable NX,
            double error or absent chip genotypes use a dash. In reports mode provide the
            Picard concordance file, truth sample and SNP or INDEL, or three dashes.
            Check WARNINGS.md, decisions.tsv and qaqc_metric.tsv before interpreting PASS.
            SKIP3. Restore missing files. FAIL2. Fix malformed inputs and retry in a new folder.
            See docs/literature/cohort-qc.md for units and comparison with Sanger.
            """;

    private static final BigDecimal HUNDRED = BigDecimal.valueOf(100);
    private static final String[] FIELDS = INPUT.split("\t");

    // The correction can be recurring. Only divide when printing the report.
    private record Ratio(BigDecimal numerator, BigDecimal denominator) {
        boolean below(int limit) {
            return numerator.compareTo(denominator.multiply(BigDecimal.valueOf(limit))) < 0;
        }
        String display() {
            return show(numerator.divide(denominator, MathContext.DECIMAL128));
        }
    }

    private static Ratio adjusted(String[] row, int start, BigDecimal territory) throws IOException {
        BigDecimal mean = decimal(row[start], FIELDS[start]);
        BigDecimal retained = ONE;
        for (int i = start + 1; i <= start + 3; i++)
            retained = retained.subtract(fraction(row[i], FIELDS[i]));
        BigDecimal included = ONE.subtract(fraction(row[start + 4], FIELDS[start + 4]));
        if (included.signum() <= 0 || retained.compareTo(included) < 0)
            throw new IOException("Check " + FIELDS[start + 4] + ". Total exclusions must cover the three components and be below 1");
        return new Ratio(territory.multiply(mean).multiply(retained), included);
    }

    private static String show(BigDecimal value) {
        return value.stripTrailingZeros().toPlainString();
    }

    private static BigDecimal percent(String[] row, int i) throws IOException {
        return fraction(row[i], FIELDS[i]).multiply(HUNDRED);
    }

    private static BigDecimal count(String[] row, int i, boolean positive) throws IOException {
        if (row[i].matches("[0-9]{1,128}")) {
            var n = new BigDecimal(row[i]);
            if (!positive || n.signum() > 0) return n;
        }
        throw new IOException("Supply a " + (positive ? "positive" : "nonnegative") + " integer for " + FIELDS[i]);
    }

    private static String nxLabel(String value) throws IOException {
        if (value.equals("-")) return "-";
        BigDecimal nx = decimal(value, "NX");
        if (nx.compareTo(new BigDecimal("0.3")) <= 0) return "Female";
        if (nx.compareTo(new BigDecimal("0.7")) >= 0) return "Male";
        return "Undetermined";
    }

    private static final class Summary {
        long pass, review, fail, overridden, missingChip, missingNx, missingHaps, tie;
    }

    private static void evaluate(String[] row, VariantScoreAnalysis.TableWriter metrics,
                                 VariantScoreAnalysis.TableWriter decisions, Summary totals) throws IOException {
        Ratio coverage = adjusted(row, 1, ONE);
        BigDecimal at15 = percent(row, 6);
        Ratio yieldBases = adjusted(row, 7, count(row, 12, true));
        String label = nxLabel(row[13]);
        String haps = row[14].equals("-") ? "-" : show(percent(row, 14));
        BigDecimal mix = percent(row, 15);
        BigDecimal paired = count(row, 16, false), mapped = count(row, 17, true);
        if (paired.compareTo(mapped) > 0) throw new IOException("Check reads_properly_paired. It exceeds reads_mapped");
        Ratio proper = new Ratio(paired.multiply(HUNDRED), mapped);
        BigDecimal mismatch = row[18].equals("-") ? null : HUNDRED.subtract(percent(row, 18));

        // Preserve every triggered condition, even when FAIL takes precedence over REVIEW.
        var review = new ArrayList<String>();
        var fail = new ArrayList<String>();
        if (mix.compareTo(ONE) >= 0) review.add("FREEMIX");
        if (coverage.below(26)) review.add("COVERAGE");
        if (mix.compareTo(BigDecimal.valueOf(5)) >= 0) fail.add("FREEMIX");
        if (proper.below(95)) fail.add("PROPER_PAIRS");
        if (at15.compareTo(BigDecimal.valueOf(95)) < 0) fail.add("AUTO_15X");
        if (mismatch == null) totals.missingChip++;
        else {
            int cmp = mismatch.compareTo(BigDecimal.valueOf(2));
            if (cmp >= 0) fail.add("DISCORDANCE");
            if (cmp == 0) totals.tie++;
        }
        if (label.equals("-")) totals.missingNx++;
        if (haps.equals("-")) totals.missingHaps++;
        String verdict;
        if (!fail.isEmpty()) {
            verdict = "FAIL";
            totals.fail++;
            if (!review.isEmpty()) totals.overridden++;
        } else if (!review.isEmpty()) {
            verdict = "REVIEW";
            totals.review++;
        } else {
            verdict = "PASS";
            totals.pass++;
        }
        metrics.printRecord(row[0], show(at15), coverage.display(), label, yieldBases.display(), haps,
                show(mix), proper.display(), mismatch == null ? "-1" : show(mismatch));
        decisions.printRecord(row[0], verdict, review.isEmpty() ? "-" : String.join(",", review),
                fail.isEmpty() ? "-" : String.join(",", fail), mismatch == null ? "NO_CHIP" : "AVAILABLE");
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts = FollowupSupport.options(args, Set.of("input", "reports", "out"));
        return VariantScoreAnalysis.execute("seven-bridges-qc", "decode", opts, out, err, (dir, manifest, warnings) -> {
            manifest.put("study", "R047 deCODE Table S23 and Figure S14");
            boolean reports = opts.containsKey("reports");
            if (reports == opts.containsKey("input")) throw new IOException("Specify exactly one of --input or --reports");
            String name = reports ? "reports" : "input";
            Path input = Path.of(FollowupSupport.required(opts, name)).toAbsolutePath().normalize();
            if (!Files.isRegularFile(input) || !Files.isReadable(input))
                throw new VariantScoreAnalysis.Unavailable("Restore a readable TSV for --" + name);
            var pin = AnalysisFileSupport.Pin.read(input);
            var totals = new Summary();
            var ids = new HashSet<String>();
            String header = reports ? DecodeReports.HEADER : INPUT;
            int width = header.split("\t").length;
            try (var reader = Files.newBufferedReader(input);
                 var metrics = output(dir, "qaqc_metric.tsv", "sample", "prc_auto_ge_15x", "Coverage", "genetic_sex",
                         "Yield", "read_haps_error_percentage", "freemix_percentage", "prc_proper_pairs", "discordance_prc");
                 var decisions = output(dir, "decisions.tsv", "sample", "QC_VERDICT", "review_reasons", "fail_reasons", "chip");
                 var sources = output(dir, "sources.tsv", "line", "role", "sha256")) {
                if (!header.equals(reader.readLine())) throw new IOException("Use the exact --" + name + " header from --help");
                sources.printRecord(1, name, pin.sha256());
                String text;
                int line = 1;
                while ((text = reader.readLine()) != null) {
                    line++;
                    String[] row = text.split("\t", -1);
                    if (row.length != width || !row[0].matches("[A-Za-z0-9_][A-Za-z0-9_.:-]{0,255}") || !ids.add(row[0]))
                        throw new IOException("Line " + line + " needs " + width + " fields and a unique simple sample ID");
                    try {
                        if (reports) row = DecodeReports.read(input.getParent(), line, row, sources, warnings);
                        evaluate(row, metrics, decisions, totals);
                    } catch (VariantScoreAnalysis.Unavailable e) {
                        throw new VariantScoreAnalysis.Unavailable("Line " + line + ". " + e.getMessage());
                    } catch (IOException e) {
                        throw new IOException("Line " + line + ". " + e.getMessage(), e);
                    }
                }
            }
            pin.check();
            if (!pin.sha256().equals(FollowupSupport.hash(input))) throw new IOException("Input changed during analysis");
            if (!reports && manifest.get("input_sha256") instanceof Map<?,?> hashes && !pin.sha256().equals(hashes.get("input")))
                throw new IOException("Input changed before analysis");
            manifest.put("input_sha256", Map.of(name, pin.sha256()));
            manifest.put("samples", ids.size());
            try (var summary = output(dir, "summary.tsv", "samples", "pass", "review", "fail", "review_overridden",
                    "missing_chip", "missing_nx", "missing_haps", "discordance_at_2pct")) {
                summary.printRecord(ids.size(), totals.pass, totals.review, totals.fail, totals.overridden,
                        totals.missingChip, totals.missingNx, totals.missingHaps, totals.tie);
            }
            if (ids.isEmpty()) warnings.add("NO_RESULT. Supply one row per sample.");
            if (totals.fail + totals.review > 0)
                warnings.add("FAIL (" + totals.fail + "), REVIEW (" + totals.review + "). Check both reason columns in decisions.tsv before proceeding.");
            if (totals.missingChip > 0)
                warnings.add("NO_CHIP (" + totals.missingChip + "). Discordance -1 means identity was not checked. Obtain chip comparisons before accepting identity.");
            if (totals.missingNx + totals.missingHaps > 0)
                warnings.add("INCOMPLETE REPORT. Check missing NX (" + totals.missingNx + ") and double error (" + totals.missingHaps + ") in the source reports.");
            if (totals.tie > 0)
                warnings.add("DISCORDANCE TIE (" + totals.tie + "). Figure S14 fails exactly 2%. The prose says above 2%. Confirm the intended protocol.");
            if (reports) warnings.add("Verify the manifest links. Picard WGS and samtools stats rows can lack identifiers. Confirm the selected concordance variant type.");
            warnings.add("Table S23 labels require NX from .sexcheck. Never substitute the observed/expected heterozygosity ratio. Check the definition with the provider.");
            warnings.add("Local deCODE review only. Verify sample assignments and input precision. Ratios display up to 34 significant digits. Use decisions.tsv for cutoffs and keep files private.");
        });
    }
}
