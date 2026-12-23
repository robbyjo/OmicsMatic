/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.SeuratVariableFeatures;

/** Optional, explicit R backend for only the count-variance trend. */
final class SeuratTrend {
    private SeuratTrend() {}

    private static final String SCRIPT = """
            options(warn = 1)
            args <- commandArgs(trailingOnly = TRUE)
            n <- as.integer(args[1L])
            span <- as.numeric(args[2L])
            writeLines(R.version.string, "version.txt")
            con <- file("moments.bin", "rb")
            m <- readBin(con, "double", n, 8L, endian = "little")
            v <- readBin(con, "double", n, 8L, endian = "little")
            close(con)
            stopifnot(length(m) == n, length(v) == n)
            fit <- stats::loess(log10(v) ~ log10(m), data = data.frame(m, v), span = span)
            writeBin(10^fit$fitted, "expected.bin", size = 8L, endian = "little")
            """;

    static SeuratVariableFeatures.Trend from(Map<String,String> options, Path dir,
                                            Map<String,Object> meta, List<String> warnings) throws IOException {
        var exe = AnalysisFileSupport.input(options, "rscript");
        if (!Files.isExecutable(exe.path()))
            throw new VariantScoreAnalysis.Unavailable("Supply the executable Rscript file with --rscript");
        int seconds = FollowupSupport.integer(options, "timeout", 600, 1, 86400);
        meta.put("rscript_sha256", exe.sha256());
        meta.put("timeout_seconds", seconds);
        return (means, variances, span) -> {
            Path scratch = Files.createDirectory(dir.resolve("trend"));
            try {
                Path script = Files.writeString(scratch.resolve("fit.R"), SCRIPT);
                meta.put("trend_script_sha256", FollowupSupport.hash(script));
                try (var out = new DataOutputStream(new BufferedOutputStream(
                        Files.newOutputStream(scratch.resolve("moments.bin"))))) {
                    for (double[] source : List.of(means, variances))
                        for (double value : source)
                            out.writeLong(Long.reverseBytes(Double.doubleToRawLongBits(value)));
                }
                var cmd = List.of(exe.path().toString(), "--vanilla", "fit.R",
                        Integer.toString(means.length), Double.toString(span));
                Path log = scratch.resolve("process.log");
                int exit;
                try {
                    exit = AnalysisFileSupport.process(cmd, log, scratch, seconds);
                } catch (IOException ex) {
                    throw ex;
                } catch (InterruptedException ex) {
                    Thread.currentThread().interrupt();
                    throw new IOException("R variance fit interrupted", ex);
                } catch (Exception ex) {
                    throw new IOException("Check the R installation and --rscript executable", ex);
                }
                exe.check();
                String message;
                try (var in = Files.newInputStream(log)) {
                    message = new String(in.readNBytes(4096), java.nio.charset.StandardCharsets.UTF_8).strip();
                }
                Path version = scratch.resolve("version.txt"), result = scratch.resolve("expected.bin");
                if (exit != 0 || !Files.isRegularFile(version) || !Files.isRegularFile(result)
                        || Files.size(result) != means.length * 8L)
                    throw new IOException("R LOESS failed (exit " + exit + "). Check Rscript, span and counts. " + message);
                if (!message.isEmpty())
                    warnings.add("R LOESS diagnostics. Review before using these ranks.\n\n" + message);
                meta.put("r_version", Files.readString(version).strip());
                double[] values = new double[means.length];
                try (var in = new DataInputStream(new BufferedInputStream(Files.newInputStream(result)))) {
                    for (int i = 0; i < values.length; i++)
                        values[i] = Double.longBitsToDouble(Long.reverseBytes(in.readLong()));
                }
                return values;
            } finally {
                FollowupSupport.removeTree(scratch);
            }
        };
    }
}
