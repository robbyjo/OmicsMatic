/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.math.BigInteger;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Extracts the experiment-level measurements already reported by FragPipe. */
final class FragPipeProteinMatrix {
    private FragPipeProteinMatrix() {}

    // Match the most specific suffix first: "MaxLFQ Unique Intensity" also ends in "Unique Intensity".
    enum Measure {
        MAXLFQ_UNIQUE("maxlfq-unique", "MaxLFQ Unique Intensity"),
        MAXLFQ_TOTAL("maxlfq-total", "MaxLFQ Total Intensity"),
        MAXLFQ("maxlfq", "MaxLFQ Intensity"),
        UNIQUE_INTENSITY("unique-intensity", "Unique Intensity"),
        TOTAL_INTENSITY("total-intensity", "Total Intensity"),
        INTENSITY("intensity", "Intensity"),
        UNIQUE_COUNT("unique-spectral-count", "Unique Spectral Count"),
        TOTAL_COUNT("total-spectral-count", "Total Spectral Count"),
        COUNT("spectral-count", "Spectral Count");

        final String option;
        final String header;
        Measure(String option, String header) { this.option = option; this.header = header; }
        boolean isCount() { return header.endsWith("Count"); }
        static Measure selected(String name) {
            return Arrays.stream(values()).filter(m -> m.option.equals(name)).findFirst()
                    .orElseThrow(() -> new IllegalArgumentException("Unknown measure '" + name + "'. See protein-matrix --help"));
        }
    }

    private static final String HELP = """
            fragpipe protein-matrix --input combined_protein.tsv[.gz] --measure NAME --out NEW_DIRECTORY [--samples FILE]
            Measures: intensity, unique-intensity, total-intensity, maxlfq, maxlfq-unique, maxlfq-total,
                      spectral-count, unique-spectral-count, total-spectral-count.
            matrix.tsv retains each protein group, experiment label, and reported numeric or missing value
            in source order. protein-groups.tsv preserves group annotations. For spectral counts,
            count-discrepancies.tsv lists differences against the combined column when it is present.
            If experiment names end in words such as MaxLFQ or Total, supply the complete set of exact
            experiment names in --samples, one per line, to disambiguate measurement column names.
            """;

    static int run(List<String> args, PrintStream out, PrintStream err) {
        if (args.isEmpty() || (args.size() == 1 && Set.of("--help", "-h", "help").contains(args.get(0)))) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args.toArray(String[]::new), Set.of("input", "measure", "out", "samples"));
            var measure = Measure.selected(FollowupSupport.required(options, "measure"));
            var input = Path.of(FollowupSupport.required(options, "input"));
            return VariantScoreAnalysis.execute("FragPipe", "protein-matrix", options, out, err,
                    (dir, manifest, warnings) -> extract(input, measure, options.get("samples"), dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See fragpipe protein-matrix --help.");
            return 2;
        }
    }

    private static Set<String> experimentNames(String file) throws IOException {
        if (file == null) return Set.of();
        Path path = Path.of(file);
        if (!Files.isRegularFile(path))
            throw new VariantScoreAnalysis.Unavailable("Supply the experiment names file with --samples");
        Set<String> names = new LinkedHashSet<>();
        try (var reader = FollowupSupport.textReader(path)) {
            String name;
            while ((name = reader.readLine()) != null) {
                if (name.isBlank() || name.contains("\t") || !names.add(name))
                    throw new IllegalArgumentException("Expected one distinct experiment name per line in --samples");
            }
        }
        if (names.isEmpty()) throw new IllegalArgumentException("The --samples file is empty");
        return names;
    }

    static Map<String,Integer> columns(List<String> header, Measure selected, Set<String> declared) {
        Map<String,Integer> samples = new LinkedHashMap<>();
        for (int i = 0; i < header.size(); i++) {
            String label = header.get(i);
            if (label.equals("Combined Spectral Count") || label.equals("Combined Unique Spectral Count")
                    || label.equals("Combined Total Spectral Count")) continue;
            boolean quantitative = false;
            Measure match = null;
            String sample = null;
            for (Measure m : Measure.values()) {
                String suffix = " " + m.header;
                if (!label.endsWith(suffix)) continue;
                quantitative = true;
                String candidate = label.substring(0, label.length() - suffix.length());
                if (!declared.isEmpty() && !declared.contains(candidate)) continue;
                if (match != null)
                    throw new IllegalArgumentException("Column '" + label + "' fits two declared experiments. "
                            + "Give the overlapping experiments distinct names before exporting the report");
                match = m;
                sample = candidate;
                if (declared.isEmpty()) break;
            }
            if (quantitative && match == null)
                throw new IllegalArgumentException("Column '" + label + "' has no matching name in --samples");
            if (match == selected) {
                if (sample.isBlank() || sample.equals("Protein"))
                    throw new IllegalArgumentException("Ambiguous experiment name in column '" + label + "'");
                samples.put(sample, i);
            }
        }
        if (samples.isEmpty()) throw new IllegalArgumentException("No experiment columns for '" + selected.header
                + "'. Inspect the report header and choose an exported measure");
        if (!declared.isEmpty() && !samples.keySet().equals(declared))
            throw new IllegalArgumentException("The selected measure does not cover all experiment names in --samples");
        return samples;
    }

    private static void extract(Path input, Measure measure, String sampleFile, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        if (!Files.isRegularFile(input))
            throw new VariantScoreAnalysis.Unavailable("Supply the FragPipe combined_protein.tsv report with --input");
        try (var reader = FollowupSupport.textReader(input)) {
            String line = reader.readLine();
            if (line == null) throw new IllegalArgumentException("Empty protein report");
            if (line.startsWith("\uFEFF")) line = line.substring(1);
            var header = List.of(line.split("\t", -1));
            if (new HashSet<>(header).size() != header.size() || header.stream().anyMatch(String::isBlank))
                throw new IllegalArgumentException("Report header has a duplicate or empty column name");
            int protein = header.indexOf("Protein"), id = header.indexOf("Protein ID");
            int gene = header.indexOf("Gene"), indist = header.indexOf("Indistinguishable Proteins");
            if (protein < 0 || id < 0 || (indist < 0 && !header.contains("Combined Total Peptides")
                    && !header.contains("Protein Probability")))
                throw new IllegalArgumentException("Expected a combined protein-group report with Protein and Protein ID");
            var samples = columns(header, measure, experimentNames(sampleFile));
            int aggregate = measure.isCount() ? header.indexOf("Combined " + measure.header) : -1;
            long rows = 0, missingCount = 0, discrepancies = 0;
            Set<String> proteins = new HashSet<>();
            try (var matrix = Files.newBufferedWriter(dir.resolve("matrix.tsv"));
                 var groups = Files.newBufferedWriter(dir.resolve("protein-groups.tsv"));
                 var mismatches = aggregate < 0 ? null : Files.newBufferedWriter(dir.resolve("count-discrepancies.tsv"))) {
                matrix.write("Protein\t" + String.join("\t", samples.keySet()) + "\n");
                groups.write("input_row\tProtein\tProtein ID\tGene\tIndistinguishable Proteins\n");
                if (mismatches != null) mismatches.write("input_row\tProtein\tcombined_reported\tsample_sum\treason\n");
                while ((line = reader.readLine()) != null) {
                    rows++;
                    var fields = line.split("\t", -1);
                    if (fields.length != header.size() || fields[protein].isBlank())
                        throw new IllegalArgumentException("Malformed protein group at data row " + rows);
                    proteins.add(fields[protein]);
                    matrix.write(fields[protein]);
                    BigInteger sum = BigInteger.ZERO;
                    boolean complete = true;
                    for (var entry : samples.entrySet()) {
                        String value = fields[entry.getValue()];
                        if (missing(value)) {
                            missingCount++;
                            complete = false;
                        } else if (measure.isCount()) {
                            sum = sum.add(count(value, rows, entry.getKey()));
                        } else {
                            validateIntensity(value, rows, entry.getKey());
                        }
                        matrix.write('\t');
                        matrix.write(value);
                    }
                    matrix.write('\n');
                    groups.write(rows + "\t" + fields[protein] + "\t" + fields[id] + "\t"
                            + (gene < 0 ? "" : fields[gene]) + "\t" + (indist < 0 ? "" : fields[indist]) + "\n");
                    if (aggregate >= 0 && discrepancy(mismatches, rows, fields[protein], fields[aggregate], sum, complete))
                        discrepancies++;
                }
            }
            if (rows == 0) warnings.add("The report has a header and zero protein groups. The matrix is empty.");
            if (rows != proteins.size()) warnings.add("Repeated Protein identifiers occur on separate input rows. "
                    + "Use the row numbers in protein-groups.tsv to retain those groups separately.");
            if (missingCount > 0) warnings.add(missingCount + " missing measurements retain their original field text in matrix.tsv.");
            if (discrepancies > 0) warnings.add(discrepancies
                    + " combined spectral counts differ from the sample sum or have missing values. Inspect count-discrepancies.tsv.");
            manifest.put("measure", measure.header);
            manifest.put("experiments", new ArrayList<>(samples.keySet()));
            manifest.put("protein_groups", rows);
            manifest.put("distinct_protein_identifiers", proteins.size());
            manifest.put("missing_measurements", missingCount);
            manifest.put("combined_count_available", aggregate >= 0);
            manifest.put("combined_count_discrepancies", discrepancies);
            if (manifest.get("input_sha256") instanceof Map<?,?> hashes) {
                if (!FollowupSupport.hash(input).equals(hashes.get("input")) || (sampleFile != null
                        && !FollowupSupport.hash(Path.of(sampleFile)).equals(hashes.get("samples"))))
                    throw new IOException("An input changed during matrix extraction. Retry with stable input files");
            }
        }
    }

    static boolean missing(String value) {
        return value.isEmpty() || value.equals("NA") || value.equals("NaN");
    }

    static BigDecimal validateIntensity(String value, long row, String sample) {
        try {
            BigDecimal intensity = new BigDecimal(value);
            if (intensity.signum() < 0) throw new NumberFormatException();
            return intensity;
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException("Expected a nonnegative intensity at data row " + row
                    + ", experiment '" + sample + "': " + value);
        }
    }

    static BigInteger count(String value, long row, String column) {
        try {
            BigInteger n = new BigInteger(value);
            if (n.signum() < 0) throw new NumberFormatException();
            return n;
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException("Expected a nonnegative integer in '" + column + "' at data row " + row + ": " + value);
        }
    }

    private static boolean discrepancy(BufferedWriter out, long row, String protein, String reported,
                                       BigInteger sum, boolean complete) throws IOException {
        BigInteger observed = missing(reported) ? null : count(reported, row, "combined count");
        if (complete && sum.equals(observed)) return false;
        String reason = complete && observed != null ? "different" : "missing";
        out.write(row + "\t" + protein + "\t" + reported + "\t" + (complete ? sum : "") + "\t" + reason + "\n");
        return true;
    }
}
