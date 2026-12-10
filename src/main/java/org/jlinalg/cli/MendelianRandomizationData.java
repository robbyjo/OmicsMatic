/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.jlinalg.mr.HarmonizedInstrument;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;

/** Named harmonized associations and signed LD in common effect-allele order. */
record MendelianRandomizationData(List<HarmonizedInstrument> instruments, double[][] ld) {
    private static final List<String> COLUMNS =
            List.of("variant_id", "beta_exposure", "se_exposure", "beta_outcome", "se_outcome");

    private static CSVParser open(Path p) throws IOException {
        var reader = FollowupSupport.textReader(p);
        try {
            var parser =
                    CSVFormat.TDF
                            .builder()
                            .setHeader()
                            .setSkipHeaderRecord(true)
                            .get()
                            .parse(reader);
            var names = parser.getHeaderNames();
            if (names.isEmpty()
                    || names.stream().anyMatch(String::isBlank)
                    || new HashSet<>(names).size() != names.size()) {
                throw new IOException(
                        "Missing or duplicate header in "
                                + p
                                + ". Supply a variant_id column followed by the summary-statistic"
                                + " fields or the labelled LD columns.");
            }
            return parser;
        } catch (IOException | RuntimeException invalid) {
            reader.close();
            throw invalid;
        }
    }

    private static double finite(String val, String field, String id) throws IOException {
        try {
            double result = Double.parseDouble(val);
            if (Double.isFinite(result)) return result;
        } catch (NumberFormatException ignored) {
        }
        throw new IOException("Supply a finite " + field + " for " + id + "; found " + val);
    }

    static MendelianRandomizationData read(Path input, Path ldFile) throws IOException {
        var data = new ArrayList<HarmonizedInstrument>();
        var ids = new HashSet<String>();
        try (var table = open(input)) {
            var names = table.getHeaderNames();
            if (!names.containsAll(COLUMNS))
                throw new IOException("Required columns: " + String.join(", ", COLUMNS));
            boolean alleles = names.contains("effect_allele");
            if (alleles != names.contains("other_allele"))
                throw new IOException("Supply both effect_allele and other_allele, or omit both");
            for (var row : table) {
                if (!row.isConsistent())
                    throw new IOException(
                            "Incorrect field count in instrument row " + row.getRecordNumber());
                String id = row.get("variant_id");
                if (id.isBlank() || id.equals("NA") || !ids.add(id))
                    throw new IOException(
                            "Supply a unique nonmissing variant_id at row "
                                    + row.getRecordNumber()
                                    + ": "
                                    + id);
                double bx = finite(row.get("beta_exposure"), "beta_exposure", id),
                        sx = finite(row.get("se_exposure"), "se_exposure", id);
                double by = finite(row.get("beta_outcome"), "beta_outcome", id),
                        sy = finite(row.get("se_outcome"), "se_outcome", id);
                if (sx <= 0 || sy <= 0)
                    throw new IOException("Both standard errors must be positive for " + id);
                String ea = alleles ? row.get("effect_allele") : "",
                        oa = alleles ? row.get("other_allele") : "";
                if (alleles
                        && (ea.isBlank()
                                || oa.isBlank()
                                || ea.equals("NA")
                                || oa.equals("NA")
                                || ea.equalsIgnoreCase(oa)))
                    throw new IOException("Supply distinct, nonmissing aligned alleles for " + id);
                data.add(
                        new HarmonizedInstrument(
                                id, ea, oa, bx, sx, by, sy, Double.NaN, Double.NaN, false, false));
            }
        }
        if (data.isEmpty()) throw new IOException("Supply at least one instrument");
        return new MendelianRandomizationData(
                List.copyOf(data), ldFile == null ? null : readLd(ldFile, data, ids));
    }

    private static double[][] readLd(
            Path file, List<HarmonizedInstrument> data, HashSet<String> ids) throws IOException {
        int n = data.size();
        double[][] matrix = new double[n][];
        var order = new java.util.HashMap<String, Integer>();
        for (int i = 0; i < n; i++) order.put(data.get(i).variantId(), i);
        try (var rows = open(file)) {
            var header = rows.getHeaderNames();
            if (header.isEmpty())
                throw new IOException(
                        "Missing LD header. Supply variant_id followed by the instrument IDs.");
            if (!header.get(0).equals("variant_id")
                    || header.size() != n + 1
                    || !ids.equals(new HashSet<>(header.subList(1, header.size()))))
                throw new IOException(
                        "LD header must be variant_id followed by exactly the instrument IDs");
            for (var row : rows) {
                String id = row.get(0);
                Integer i = order.get(id);
                if (!row.isConsistent() || i == null || matrix[i] != null)
                    throw new IOException("Unexpected, duplicate, or incomplete LD row " + id);
                matrix[i] = new double[n];
                for (int j = 0; j < n; j++) {
                    String column = data.get(j).variantId();
                    double v = finite(row.get(column), "signed LD with " + column, id);
                    if (Math.abs(v) > 1)
                        throw new IOException(
                                "Signed LD must lie within [-1,1] for " + id + " and " + column);
                    matrix[i][j] = v;
                }
            }
        }
        for (int i = 0; i < n; i++)
            if (matrix[i] == null)
                throw new IOException("Missing LD row " + data.get(i).variantId());
        for (int i = 0; i < n; i++) {
            if (Math.abs(matrix[i][i] - 1) > 1e-10)
                throw new IOException("LD diagonal must equal one for " + data.get(i).variantId());
            for (int j = 0; j < i; j++)
                if (Math.abs(matrix[i][j] - matrix[j][i]) > 1e-12)
                    throw new IOException(
                            "Asymmetric signed LD for "
                                    + data.get(i).variantId()
                                    + " and "
                                    + data.get(j).variantId());
        }
        return matrix;
    }

    void write(Path dir) throws IOException {
        boolean alleles = !instruments.get(0).effectAllele().isEmpty();
        var header = new ArrayList<>(COLUMNS);
        if (alleles) header.addAll(List.of("effect_allele", "other_allele"));
        try (var output =
                VariantScoreAnalysis.output(
                        dir, "instruments.tsv", header.toArray(String[]::new))) {
            for (var v : instruments) {
                var fields =
                        new ArrayList<Object>(
                                List.of(
                                        v.variantId(),
                                        v.exposureEffect(),
                                        v.exposureStandardError(),
                                        v.outcomeEffect(),
                                        v.outcomeStandardError()));
                if (alleles) fields.addAll(List.of(v.effectAllele(), v.otherAllele()));
                output.printRecord(fields.toArray());
            }
        }
        if (ld != null) {
            var labels = new ArrayList<String>();
            labels.add("variant_id");
            instruments.forEach(v -> labels.add(v.variantId()));
            try (var output =
                    VariantScoreAnalysis.output(dir, "ld.tsv", labels.toArray(String[]::new))) {
                for (int i = 0; i < ld.length; i++) {
                    var fields = new Object[ld.length + 1];
                    fields[0] = instruments.get(i).variantId();
                    for (int j = 0; j < ld.length; j++) fields[j + 1] = ld[i][j];
                    output.printRecord(fields);
                }
            }
        }
    }
}
