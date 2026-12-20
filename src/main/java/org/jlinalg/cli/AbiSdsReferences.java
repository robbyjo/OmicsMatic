/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashSet;
import java.util.List;
import java.util.regex.Pattern;

/**
 * P040, van Krimpen et al., Nature, doi:10.1038/s41586-026-10954-1.
 * Methods, Quantitative PCR, names ACTB and HPRT1 and attributes Cq calls to ABI SDS 1.5.1.
 * The authors' response on page 14 of the Peer Review File describes the geometric
 * mean of the two Ct values. This operation starts with those measured values.
 * https://pmc-oa-opendata.s3.amazonaws.com/PMC13645638.1/41586_2026_10954_MOESM5_ESM.pdf#page=14
 */
final class AbiSdsReferences {
    private AbiSdsReferences() {}

    private static final String HEADER = "sample_id\tACTB\tHPRT1";
    private static final Pattern DECIMAL = Pattern.compile(
            "[+]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    static boolean summarize(Path input, Path dir, List<String> warnings) throws IOException {
        var ids = new HashSet<String>();
        var cycles = new StringBuilder();
        var means = new StringBuilder("sample_id\tgeometric_mean_cq\n");
        try (var raw = new BufferedInputStream(Files.newInputStream(input))) {
            raw.mark(2);
            boolean gzip = raw.read() == 31 && raw.read() == 139;
            raw.reset();
            try (InputStream decoded = gzip ? new RepeatGzip(raw, () -> {}) : raw;
                 var in = new BufferedReader(new InputStreamReader(decoded, StandardCharsets.UTF_8.newDecoder()))) {
                String header = in.readLine();
                if (!HEADER.equals(header) && !(HEADER + "\tPLA2G2D").equals(header))
                    throw new IOException("Expected sample_id, ACTB, HPRT1 and optionally PLA2G2D as tab-separated columns in that order.");
                int width = HEADER.equals(header) ? 3 : 4;
                cycles.append(header).append('\n');
                String line;
                while ((line = in.readLine()) != null) {
                    int row = ids.size() + 2;
                    String[] fields = line.split("\t", -1);
                    if (fields.length != width)
                        throw new IOException("Incomplete or extra measurements at row " + row + ". Supply all named assays.");
                    String id = fields[0];
                    if (id.isBlank() || id.indexOf('"') >= 0 || id.chars().anyMatch(Character::isISOControl))
                        throw new IOException("Invalid sample_id at row " + row + ". Supply an unquoted nonblank identifier.");
                    if (!ids.add(id))
                        throw new IOException("Duplicate sample_id at row " + row + ". Resolve replicates explicitly before analysis.");
                    if (ids.size() > 100_000)
                        throw new IOException("Exceeds the geNorm matrix limit of 100000 samples.");
                    double actb = cycle(fields[1], "ACTB", row);
                    double hprt1 = cycle(fields[2], "HPRT1", row);
                    if (width == 4) cycle(fields[3], "PLA2G2D", row);
                    // Avoid intermediate product overflow or underflow on finite positive inputs.
                    double product = actb * hprt1;
                    double mean = product >= Double.MIN_NORMAL && Double.isFinite(product)
                            ? Math.sqrt(product) : Math.sqrt(actb) * Math.sqrt(hprt1);
                    if (!Double.isFinite(mean) || mean <= 0)
                        throw new IOException("Unrepresentable reference Cq mean at row " + row + ".");
                    cycles.append(line).append('\n');
                    means.append(id).append('\t').append(mean).append('\n');
                }
            }
        }

        warnings.add("RAW Cq. The reference mean uses measured ACTB and HPRT1 cycles as described in the P040 "
                + "peer-review response. No fluorescence was called and no target fold change was inferred.");
        warnings.add("SEPARATE ANALYSIS. For efficiency-based geNorm, supply cycles.tsv with --scale cq, "
                + "explicit efficiencies and calibrators. Do not use the raw Cq mean as a quantity.");
        if (ids.size() == 1)
            warnings.add("ONE SAMPLE. The raw reference mean is defined. Supply at least two measured samples for geNorm.");
        if (ids.isEmpty())
            warnings.add("NO_RESULT. Supply one row per sample with both measured reference cycles.");

        // Admit the whole table before writing. Preserve spelling, decimal precision and sample order.
        Path rawTable = dir.resolve("cycles.tsv");
        Path result = dir.resolve("references.tsv");
        Files.writeString(rawTable, cycles, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
        try {
            Files.writeString(result, means, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
        } catch (IOException e) {
            Files.deleteIfExists(rawTable);
            throw e;
        }
        return !ids.isEmpty();
    }

    private static double cycle(String token, String assay, int row) throws IOException {
        if (DECIMAL.matcher(token).matches()) {
            double value = Double.parseDouble(token);
            if (Double.isFinite(value) && value > 0) return value;
        }
        throw new IOException("Expected a positive finite decimal Cq for " + assay + " at row " + row
                + ". Resolve missing or undetermined values before analysis.");
    }
}
