/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.apache.commons.csv.CSVFormat;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.options;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Elliott smoking score on a supplied matrix of normalized methylation beta values. */
final class EpismokerCli {
    private EpismokerCli() {}
    private static final String REVISION = "54291eadbc6ee3c514f54bf82621bf82efa096f5";
    private static final String SHA256 = "69cf8bfc5e73cc531b0e18cb45c832eb2e2c564ab581ba5bf842abfbc1c84760";
    private static final String GUIDE = "See docs/literature/ewas.md.";
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false)
            .setIgnoreEmptyLines(false).get();
    private static final String HELP = """
            epismoker --beta BETA.tsv --reference Illig_data.tsv --out NEW
              Compute the EpiSmokEr SSc score locally. Both TSV inputs may be gzip-compressed.
              Supply normalized whole-blood beta values in [0,1]. Use NA for missing measurements.
              Header: CpG followed by unique sample names. One unique probe ID per row.
              Use the original 187-probe reference. Omitted probes are excluded without rescaling.
              A missing matched value gives NA for that sample. Review scores.tsv and coverage.tsv.
              SKIP3 missing input or no overlap. FAIL2 malformed data or reference checksum mismatch.
              See docs/literature/ewas.md for the pinned reference and interpretation.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, Set.of("beta", "reference", "out"));
            return VariantScoreAnalysis.execute("EpiSmokEr", "SSc", opts, out, err,
                    (dir, meta, warnings) -> analyze(opts, dir, meta, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". " + GUIDE);
            return 2;
        }
    }

    private static Pin requireInput(Map<String,String> opts, String key) throws IOException {
        if (!opts.containsKey(key) || opts.get(key).isBlank())
            throw new VariantScoreAnalysis.Unavailable("Supply --" + key + ". " + GUIDE);
        try {
            return input(opts, key);
        } catch (VariantScoreAnalysis.Unavailable | NoSuchFileException e) {
            throw new VariantScoreAnalysis.Unavailable("Supply --" + key + " with an existing file. " + GUIDE);
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        var beta = requireInput(opts, "beta");
        var reference = requireInput(opts, "reference");
        meta.put("input_sha256", Map.of("beta", beta.sha256(), "reference", reference.sha256()));
        meta.put("epismoker_revision", REVISION);
        meta.put("expected_reference_sha256", SHA256);
        score(beta.path(), readReference(reference.path()), dir, meta, warnings);
        reference.check();
        beta.check();
    }

    record Probe(double baseline, double effect, double weight) {}

    // Verify the exact original TSV bytes after decompression, including the blank index heading.
    private static Map<String,Probe> readReference(Path file) throws IOException {
        boolean gzip = file.toString().toLowerCase(Locale.ROOT).endsWith(".gz");
        byte[] bytes;
        try (var raw = Files.newInputStream(file);
             var in = gzip ? new GZIPInputStream(raw) : raw) {
            bytes = in.readNBytes(18158 + 1);
        }
        try {
            if (!HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(bytes)).equals(SHA256))
                throw new IOException("Reference checksum mismatch. Restore inst/extdata/Illig_data.tsv from "
                        + REVISION + " without reformatting. " + GUIDE);
        } catch (NoSuchAlgorithmException e) {
            throw new IOException("SHA-256 is unavailable", e);
        }
        var reference = parseReference(new StringReader(new String(bytes, StandardCharsets.UTF_8)));
        if (reference.size() != 187) throw new IOException("Expected 187 reference probes");
        return reference;
    }

    static Map<String,Probe> parseReference(Reader reader) throws IOException {
        var format = TSV.builder().setAllowMissingColumnNames(true).setHeader().setSkipHeaderRecord(true).get();
        Map<String,Probe> reference = new LinkedHashMap<>();
        try (var table = format.parse(reader)) {
            var names = table.getHeaderNames();
            if (names.isEmpty() || !names.get(0).isEmpty() || new HashSet<>(names).size() != names.size()
                    || !names.containsAll(List.of("cpgs", "reference_never_median_beta_all", "all_effect", "weights")))
                throw new IOException("Expected the original Illig_data.tsv header with its unnamed first column");
            for (var row : table) {
                String probe = field(row, "cpgs");
                double baseline = number(field(row, "reference_never_median_beta_all"), "reference beta");
                double effect = number(field(row, "all_effect"), "effect");
                double weight = number(field(row, "weights"), "weight");
                if (baseline < 0 || baseline > 1 || weight < 0 || reference.putIfAbsent(probe,
                        new Probe(baseline, effect, weight)) != null)
                    throw new IOException("Invalid or duplicate reference probe " + probe);
            }
        }
        return reference;
    }

    private static void checkLabel(String label) throws IOException {
        if (label.isBlank() || !label.equals(label.strip()) || label.equals("NA") || label.equals(".")
                || label.chars().anyMatch(c -> Character.isISOControl(c) || c == 0xfffd))
            throw new IOException("Supply nonmissing, unpadded CpG and sample IDs");
    }

    private static double betaValue(String token, long row, int column) throws IOException {
        if (token.equals("NA")) return Double.NaN;
        // Double.parseDouble alone also accepts hex floats and Java type suffixes.
        boolean decimal = !token.isEmpty();
        for (int i = 0; i < token.length(); i++) {
            char c = token.charAt(i);
            if ((c < '0' || c > '9') && c != '.' && c != 'e' && c != 'E' && c != '+' && c != '-') {
                decimal = false;
                break;
            }
        }
        if (decimal) {
            try {
                double value = Double.parseDouble(token);
                if (value >= 0 && value <= 1) return value;
            } catch (NumberFormatException ignored) {}
        }
        throw new IOException("Expected beta in [0,1] or NA at data row " + row + ", column " + column);
    }

    static void score(Path beta, Map<String,Probe> reference, Path dir, Map<String,Object> meta,
                      List<String> warnings) throws IOException {
        List<String> samples;
        Set<String> seen = new HashSet<>();
        Map<String,double[]> matched = new HashMap<>();
        try (var matrix = open(beta, TSV, "CpG")) {
            var header = matrix.getHeaderNames();
            if (header.size() < 2 || !header.get(0).equals("CpG"))
                throw new IOException("Start the header with CpG followed by sample IDs");
            samples = header.subList(1, header.size());
            for (String sample : samples) checkLabel(sample);
            for (var row : matrix) {
                String id = field(row, "CpG");
                checkLabel(id);
                if (!seen.add(id)) throw new IOException("Duplicate CpG row " + id);
                double[] values = reference.containsKey(id) ? new double[samples.size()] : null;
                for (int j = 0; j < samples.size(); j++) {
                    double value = betaValue(row.get(j + 1), row.getRecordNumber(), j + 2);
                    if (values != null) values[j] = value;
                }
                if (values != null) matched.put(id, values);
            }
        }
        meta.put("input_probes", seen.size());
        meta.put("reference_probes", reference.size());
        meta.put("matched_probes", matched.size());
        meta.put("samples", samples.size());
        if (seen.isEmpty()) throw new IOException("Supply at least one probe row");
        if (matched.isEmpty())
            throw new VariantScoreAnalysis.Unavailable("No overlapping probes. Check the array IDs and reference. " + GUIDE);
        if (matched.size() < reference.size())
            warnings.add("PARTIAL COVERAGE. Matched " + matched.size() + " of " + reference.size()
                    + " probes. Review absent IDs in coverage.tsv. Scores use available probes without rescaling.");
        boolean extension = matched.size() == 1 || samples.size() == 1;
        meta.put("single_dimension_extension", extension);
        if (extension) warnings.add("JAVA EXTENSION. The matrix retains a single sample or matched probe. "
                + "The original R function may drop this dimension. Interpret coverage carefully.");
        double[] totals = new double[samples.size()];
        int[] missing = new int[samples.size()];
        // Accumulate in reference order even for a shuffled array or a partial panel.
        try (var coverage = output(dir, "coverage.tsv", "CpG", "status")) {
            for (var entry : reference.entrySet()) {
                var values = matched.get(entry.getKey());
                coverage.printRecord(entry.getKey(), values == null ? "ABSENT" : "PRESENT");
                if (values == null) continue;
                var probe = entry.getValue();
                for (int j = 0; j < values.length; j++) {
                    if (Double.isNaN(values[j])) missing[j]++;
                    else {
                        double delta = values[j] - probe.baseline();
                        totals[j] += probe.weight() * (probe.effect() >= 0 ? delta : -delta);
                    }
                }
            }
        }
        int unavailable = 0;
        try (var scores = output(dir, "scores.tsv", "sample", "smokingScore", "matched_probes", "missing_values")) {
            for (int j = 0; j < samples.size(); j++) {
                if (missing[j] != 0) unavailable++;
                scores.printRecord(samples.get(j), missing[j] > 0 ? "NA" : Double.toString(totals[j]),
                        matched.size(), missing[j]);
            }
        }
        meta.put("samples_with_missing_scores", unavailable);
        if (unavailable != 0)
            warnings.add("MISSING SCORES. " + unavailable + " samples have NA at one or more matched probes. "
                    + "Check the beta matrix. Missing measurements propagate to the sample score.");
        warnings.add("SSc scores are continuous. Check normalization, probe coverage and missing values "
                + "before analysis. No smoking status classification was performed. " + GUIDE);
    }
}
