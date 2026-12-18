/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPInputStream;

/** Apply the two P017 dN/dS criteria to a supplied family table at its original precision. */
final class HyPhyScreen {
    private HyPhyScreen() {}

    private static final BigDecimal LIMIT = new BigDecimal("0.5");
    // Exactly [0.49995, 0.5) switches sides under four-place HALF_UP rounding.
    private static final BigDecimal ROUNDS_TO_LIMIT = new BigDecimal("0.49995");

    static String flags(BigDecimal ratio) {
        if (ratio == null || ratio.signum() < 0) throw new IllegalArgumentException("Expected nonnegative dN/dS");
        int cmp = ratio.compareTo(LIMIT);
        return cmp < 0 ? "yes\tyes" : cmp == 0 ? "no\tyes" : "no\tno";
    }

    static Map<String,Long> run(Path stats, Path stage, List<String> warnings) throws IOException {
        Path pending = Files.createTempFile(stage, ".families-", ".tmp");
        long below = 0, equal = 0, above = 0, zero = 0, rounding = 0;
        try {
            try (var stream = new BufferedInputStream(Files.newInputStream(stats));
                 var reader = open(stream);
                 var writer = Files.newBufferedWriter(pending, StandardCharsets.UTF_8)) {
                String header = reader.readLine();
                if (header == null) throw new IOException("Supply a family TSV with code and dnds columns");
                if (header.startsWith("\uFEFF")) header = header.substring(1);
                List<String> columns = List.of(header.split("\t", -1));
                if (columns.stream().anyMatch(String::isBlank) || new HashSet<>(columns).size() != columns.size())
                    throw new IOException("Use unique, nonblank column names in the family TSV");
                int code = columns.indexOf("code"), dnds = columns.indexOf("dnds");
                if (code < 0 || dnds < 0) throw new IOException("Supply both code and dnds columns in the family TSV");

                writer.write("code\tdnds\tresults_lt_0_5\tmethods_le_0_5\n");
                var codes = new HashSet<String>();
                long line = 1;
                String row;
                while ((row = reader.readLine()) != null) {
                    line++;
                    String[] fields = row.split("\t", -1);
                    if (fields.length != columns.size())
                        throw new IOException("Expected " + columns.size() + " tab-separated fields at line " + line);
                    String id = fields[code];
                    if (id.isBlank() || !id.equals(id.strip()) || id.chars().anyMatch(Character::isISOControl))
                        throw new IOException("Supply a nonblank family code without surrounding whitespace at line " + line);
                    if (!codes.add(id)) throw new IOException("Duplicate family code at line " + line);

                    String text = fields[dnds];
                    BigDecimal ratio;
                    try {
                        ratio = new BigDecimal(text);
                    } catch (NumberFormatException e) {
                        throw new IOException("Expected a finite decimal dnds at line " + line, e);
                    }
                    if (ratio.signum() < 0) throw new IOException("Negative dnds at line " + line);
                    if (ratio.signum() == 0) zero++;
                    int cmp = ratio.compareTo(LIMIT);
                    if (cmp < 0) {
                        below++;
                        if (ratio.compareTo(ROUNDS_TO_LIMIT) >= 0) rounding++;
                    } else if (cmp == 0) {
                        equal++;
                    } else {
                        above++;
                    }
                    writer.write(id + "\t" + text + "\t" + flags(ratio) + "\n");
                }
                if (codes.isEmpty()) throw new IOException("Supply at least one family row after the TSV header");
            }
            Files.move(pending, stage.resolve("families.tsv"));
        } finally {
            Files.deleteIfExists(pending);
        }

        warnings.add("WARNING. The published P017 table contains retained families only. These dN/dS flags "
                + "do not reproduce the original fits, excluded families or other study filters.");
        if (equal > 0) warnings.add("WARNING. " + equal + " families have dN/dS exactly 0.5. "
                + "Results and README exclude equality. The Methods discard only values above 0.5.");
        if (rounding > 0) warnings.add("WARNING. Rounding to four decimals would change the strict decision for "
                + rounding + " family rows. Both flags use the supplied precision.");
        var totals = new LinkedHashMap<String,Long>();
        totals.put("output_rows", below + equal + above);
        totals.put("below", below);
        totals.put("equal", equal);
        totals.put("above", above);
        totals.put("zero", zero);
        totals.put("rounding_changes", rounding);
        return totals;
    }

    private static BufferedReader open(BufferedInputStream stream) throws IOException {
        stream.mark(2);
        boolean gzip = stream.read() == 0x1f && stream.read() == 0x8b;
        stream.reset();
        return new BufferedReader(new InputStreamReader(gzip ? new GZIPInputStream(stream) : stream,
                StandardCharsets.UTF_8.newDecoder()));
    }
}
