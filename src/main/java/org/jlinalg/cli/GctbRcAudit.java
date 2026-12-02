/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Checks the original 2.5.5 RC scoring and annotation tables against their input axes. */
final class GctbRcAudit {
    private GctbRcAudit() { }

    private static final String SNP_HEADER =
            "Index Name Chrom Position A1 A2 A1Frq A1Effect SE VarExplained PEP Pi1 Pi2 Pi3 Pi4 Pi5 PIP";
    private static final List<String> SCALARS = List.of("NumSnp1", "NumSnp2", "NumSnp3", "NumSnp4",
            "NumSnp5", "Vg1", "Vg2", "Vg3", "Vg4", "Vg5", "SigmaSq", "hsq", "ResVar");

    static void require(boolean condition, String message) throws IOException {
        if (!condition) throw new IOException(message);
    }

    static String[] fields(String row) {
        return row.strip().split("\\s+");
    }

    static void header(BufferedReader reader, String expected) throws IOException {
        String line = reader.readLine();
        require(line != null && Arrays.equals(fields(line), fields(expected)), "Unexpected header, expected " + expected);
    }

    private static double finite(String token) throws IOException {
        double value = Double.parseDouble(token);
        require(Double.isFinite(value), "Nonfinite value in original data: " + token);
        return value;
    }

    private static void probability(double value) throws IOException {
        require(value >= 0 && value <= 1, "Invalid posterior probability " + value);
    }

    private record Alleles(String first, String second) { }

    private record Axes(Map<String, Alleles> summary, Set<String> annotated, List<String> annotations) { }

    private static Axes readInputs(Path input) throws IOException {
        var summary = new HashMap<String, Alleles>();
        try (var reader = Files.newBufferedReader(input.resolve("gwas.ma"))) {
            String line = reader.readLine();
            require(line != null, "Missing GWAS header");
            String[] labels = fields(line.toUpperCase(java.util.Locale.ROOT));
            require(labels.length == 8 && labels[0].equals("SNP") && labels[1].equals("A1") &&
                    labels[2].equals("A2") && labels[3].equals("FREQ") && Set.of("B", "BETA").contains(labels[4]) &&
                    labels[5].equals("SE") && labels[6].equals("P") && labels[7].equals("N"),
                    "Expected GWAS columns SNP A1 A2 freq b (or BETA) se p N in that order");
            for (String row; (row = reader.readLine()) != null;) {
                String[] data = fields(row);
                require(data.length == 8, "Expected eight GWAS columns");
                require(summary.putIfAbsent(data[0], new Alleles(data[1], data[2])) == null, "Duplicate GWAS SNP " + data[0]);
                double frequency = finite(data[3]), effect = finite(data[4]), se = finite(data[5]);
                double p = finite(data[6]), n = finite(data[7]);
                require(frequency > 0 && frequency < 1 && effect != -999 && se > 0 &&
                        p >= 0 && p <= 1 && n > 0, "Invalid summary statistics for " + data[0]);
            }
        }
        Set<String> annotated = new HashSet<>();
        List<String> annotations;
        try (var reader = Files.newBufferedReader(input.resolve("annotations.tsv"))) {
            String first = reader.readLine();
            require(first != null, "Missing annotation header");
            String[] labels = fields(first);
            require(labels.length >= 2 && labels[0].equalsIgnoreCase("SNP") && labels[1].equals("Intercept"),
                    "Expected SNP and Intercept columns");
            annotations = Arrays.asList(labels).subList(1, labels.length);
            require(new HashSet<>(annotations).size() == annotations.size(), "Duplicate annotation column");
            for (String row; (row = reader.readLine()) != null;) {
                String[] data = fields(row);
                require(data.length == labels.length && annotated.add(data[0]), "Invalid or duplicate annotation row");
                require(finite(data[1]) == 1, "Intercept must equal one");
                for (int i = 2; i < data.length; i++) finite(data[i]);
            }
        }
        return new Axes(summary, annotated, List.copyOf(annotations));
    }

    static void preflight(Path input) throws IOException {
        Axes axes = readInputs(input);
        var seen = new HashSet<String>();
        try (var ld = Files.newBufferedReader(input.resolve("ld/snp.info"))) {
            header(ld, "Chrom ID Index GenPos PhysPos A1 A2 A1Freq N Block");
            for (String line; (line = ld.readLine()) != null;) {
                String[] ref = fields(line);
                require(ref.length == 10 && seen.add(ref[1]), "Malformed/duplicate matched LD SNP");
                Alleles alleles = axes.summary.get(ref[1]);
                if (alleles == null || !axes.annotated.contains(ref[1])) {
                    throw new GctbWorkflowRuntime.Unavailable("Missing GWAS or annotation match for " + ref[1]
                            + ". Supply a 2.5.5 eigen reference prepared for the selected summary.");
                }
                require(!ref[5].equals(ref[6]) && ((ref[5].equals(alleles.first) && ref[6].equals(alleles.second)) ||
                        (ref[5].equals(alleles.second) && ref[6].equals(alleles.first))), "Alleles disagree for " + ref[1]);
            }
        }
    }

    static Map<String, Object> check(Path root, boolean weightsOnly) throws IOException {
        Path input = root.resolve("inputs"), worker = root.resolve("worker");
        Axes axes = readInputs(input);
        var summary = axes.summary;
        var annotated = axes.annotated;
        var annotations = axes.annotations;
        int snps = 0;
        double maxPipError = 0;
        var seen = new HashSet<String>();
        try (var ld = Files.newBufferedReader(input.resolve("ld/snp.info"));
             var fit = Files.newBufferedReader(worker.resolve("fit.snpRes"))) {
            header(ld, "Chrom ID Index GenPos PhysPos A1 A2 A1Freq N Block");
            header(fit, SNP_HEADER);
            for (String line; (line = ld.readLine()) != null;) {
                String[] ref = fields(line);
                String row = fit.readLine();
                require(ref.length == 10 && row != null, "Incomplete RC SNP output/LD partition");
                String[] values = fields(row);
                require(values.length == 17 && Integer.parseInt(values[0]) == ++snps && Integer.parseInt(ref[2]) == snps - 1,
                        "Invalid SNP index or result width");
                require(seen.add(ref[1]) && ref[1].equals(values[1]) && ref[0].equals(values[2]) && ref[4].equals(values[3]),
                        "Output SNP identity/order differs from matched LD");
                Alleles pair = summary.get(ref[1]);
                require(annotated.contains(ref[1]) && pair != null && pair.first.equals(values[4]) && pair.second.equals(values[5]),
                        "Missing SNP annotation or GWAS allele mismatch for " + ref[1]);
                require((ref[5].equals(values[4]) && ref[6].equals(values[5])) ||
                        (ref[5].equals(values[5]) && ref[6].equals(values[4])), "LD alleles differ for " + ref[1]);
                for (int i = 6; i < values.length; i++) finite(values[i]);
                probability(finite(values[6]));
                require(finite(values[8]) >= 0 && finite(values[9]) >= 0, "Negative SE or variance");
                for (int i = 10; i <= 16; i++) probability(finite(values[i]));
                double sum = 0;
                for (int i = 11; i <= 15; i++) sum += finite(values[i]);
                double error = Math.abs(1 - finite(values[11]) - finite(values[16]));
                // Six decimals for each Pi and six significant digits for PIP, plus float rounding.
                require(Math.abs(sum - 1) <= 5e-6 && error <= 1.1e-6, "Mixture probabilities disagree for " + ref[1]);
                maxPipError = Math.max(maxPipError, error);
            }
            require(snps > 0 && fit.readLine() == null, "Excess or empty SNP results");
        }
        var parameters = new HashSet<String>();
        parameters.add("AnnoTotalGenVar");
        for (int k = 1; k <= 5; k++) {
            parameters.add("AnnoJointProb_pi" + k);
            if (k > 1) {
                parameters.add("AnnoCondProb_p" + k);
                parameters.add("AnnoEffects_p" + k);
                parameters.add("AnnoGenVar_pi" + k);
            }
        }
        var undefined = new ArrayList<String>();
        checkTable(worker.resolve("fit.parRes"), "Parameter Mean SD", Set.copyOf(SCALARS), List.of(), false, undefined);
        checkTable(worker.resolve("fit.parSetRes"), "Parameter Annotation Mean SD PostProbAboveZero", parameters, annotations,
                weightsOnly, undefined);
        checkTable(worker.resolve("fit.enrich"), "Parameter Annotation Mean SD PostProbAboveOne",
                Set.of("Marginal_Heritability_Enrichment", "Joint_Heritability_Enrichment"), annotations, false, undefined);
        return Map.of("snps", snps, "gwas_rows", summary.size(), "annotation_rows", annotated.size(),
                "annotation_names", annotations, "numeric_fields_per_snp", 11, "maximum_printed_pip_error", maxPipError,
                "undefined_annotation_sd", undefined);
    }

    private static void checkTable(Path path, String expectedHeader, Set<String> names, List<String> annotations,
                                   boolean allowUndefinedSd, List<String> undefined)
            throws IOException {
        Set<List<String>> expected = new HashSet<>();
        for (String name : names) {
            if (annotations.isEmpty()) expected.add(List.of(name));
            for (String annotation : annotations) expected.add(List.of(name, annotation));
        }
        int keys = annotations.isEmpty() ? 1 : 2;
        try (var reader = Files.newBufferedReader(path)) {
            header(reader, expectedHeader);
            for (String line; (line = reader.readLine()) != null;) {
                String[] row = fields(line);
                require(row.length == (keys == 1 ? 3 : 5) && expected.remove(Arrays.asList(row).subList(0, keys)),
                        "Unexpected, duplicate or malformed row in " + path.getFileName());
                finite(row[keys]);
                String sd = row[keys + 1];
                if (Set.of("nan", "-nan", "+nan").contains(sd.toLowerCase(java.util.Locale.ROOT))) {
                    String cell = path.getFileName() + " " + String.join(" ", Arrays.asList(row).subList(0, keys)) + " SD=" + sd;
                    require(allowUndefinedSd, "Undefined posterior standard deviation in " + cell);
                    undefined.add(cell);
                } else {
                    require(finite(sd) >= 0, "Negative posterior SD");
                }
                if (keys == 2) probability(finite(row[4]));
            }
        }
        require(expected.isEmpty(), "Missing parameter/annotation rows in " + path.getFileName());
    }
}
