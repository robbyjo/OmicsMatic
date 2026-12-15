/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.Map;
import java.util.regex.Pattern;

/** Joins whole-file read counts to single-end kallisto fragment counts. */
final class ShortreadKallisto {
    private static final Pattern SINGLE = Pattern.compile("(?:^|\\s)--single(?:\\s|$)");

    private ShortreadKallisto() {}

    static void summarize(String value, Path counts, Path directory, Map<String,Object> manifest) throws IOException {
        Path json = Path.of(value);
        if (!Files.isRegularFile(json)) throw new NoSuchFileException("Supply the single-end kallisto run_info.json");
        String hash = FollowupSupport.hash(json);
        var info = RegenieRuntime.object(json);
        if (!(info.get("call") instanceof String call) || !SINGLE.matcher(call).find())
            throw new IOException("The kallisto call must document --single so its fragment count uses single-end reads");
        var lines = Files.readAllLines(counts);
        if (lines.size() != 2 || !lines.get(0).equals("lane\tread\tfilter\taligned"))
            throw new IOException("Expected one FASTQ read-count row");
        String[] row = lines.get(1).split("\t", -1);
        if (row.length != 4) throw new IOException("Invalid FASTQ read-count row");
        long reads = count(row[1], "FASTQ reads");
        long processed = count(info.get("n_processed"), "n_processed");
        long aligned = count(info.get("n_pseudoaligned"), "n_pseudoaligned");
        if (processed != reads || aligned > processed || reads == 0)
            throw new IOException("Incompatible counts. Supply run_info.json from this same complete single-end FASTQ");
        try (var table = VariantScoreAnalysis.output(directory, "sample-summary.tsv",
                "lane", "sequenced_reads", "kallisto_pseudoaligned_reads", "pseudoaligned_fraction")) {
            table.printRecord(row[0], reads, aligned, (double) aligned / reads);
        }
        if (!hash.equals(FollowupSupport.hash(json))) throw new IOException("The kallisto metadata changed during analysis");
        manifest.put("kallisto_run_info_sha256", hash);
        if (info.get("kallisto_version") instanceof String version) manifest.put("kallisto_version", version);
    }

    static long count(Object value, String name) throws IOException {
        try {
            long result = new BigDecimal(String.valueOf(value)).longValueExact();
            if (result >= 0) return result;
        } catch (NumberFormatException | ArithmeticException ignored) {
            // Report the invalid source field by name.
        }
        throw new IOException("Expected a nonnegative integer for " + name);
    }
}
