/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GsvaScoreCliTest {
    @TempDir Path dir;

    private int run(String name, String... options) throws Exception {
        Path matrix = dir.resolve("samples.tsv");
        Path sets = dir.resolve("sets.gmt");
        Files.writeString(matrix, "sample_id\tG1\tG2\ns1\t1\t3\ns2\t2\t1\n");
        Files.writeString(sets, "path\tdesc\tG1\tG2\n");
        var args = new ArrayList<>(List.of("--matrix", matrix.toString(), "--gene-sets", sets.toString(),
                "--out", dir.resolve(name).toString(), "--rscript", dir.resolve("absent-Rscript").toString()));
        args.addAll(List.of(options));
        try (var sink = new PrintStream(new ByteArrayOutputStream())) {
            return GsvaScoreCli.run(args.toArray(String[]::new), sink, sink);
        }
    }

    @Test void advertisesBothOriginalApisAndStorageOptions() {
        var bytes = new ByteArrayOutputStream();
        try (var out = new PrintStream(bytes)) {
            assertEquals(0, GsvaScoreCli.run(new String[]{"--help"}, out, out));
        }
        String help = bytes.toString();
        assertTrue(help.contains("gsva(gsvaParam(expr, groups))"));
        assertTrue(help.contains("integer"));
        assertTrue(help.contains("summarized-experiment"));
    }

    @Test void skipsUnavailableRuntimeAndPreservesRepeatedDestination() throws Exception {
        assertEquals(3, run("run", "--kernel", "Poisson", "--input-class", "summarized-experiment"));
        Path warnings = dir.resolve("run/WARNINGS.md");
        String saved = Files.readString(warnings);
        assertTrue(saved.contains("SKIPPED."));
        assertTrue(saved.contains("GSVA 1.40.1"));
        assertFalse(Files.exists(dir.resolve("run/results")));
        assertEquals(2, run("run"));
        assertEquals(saved, Files.readString(warnings));
    }

    @Test void validatesEditionKernelAndSetLimitsBeforeStartingR() throws Exception {
        assertEquals(2, run("oldAuto", "--edition", "1.40.1", "--kernel", "auto"));
        assertTrue(Files.readString(dir.resolve("oldAuto/WARNINGS.md")).contains("Only edition 2.6.15"));
        assertEquals(2, run("interval", "--min-size", "10", "--max-size", "9"));
        assertEquals(2, run("unsupported", "--edition", "2.0.0"));
        assertFalse(Files.exists(dir.resolve("unsupported/results")));
    }

    @Test void preservesModernPackageWarningsAndItsActualKernelDecision() throws Exception {
        Path log = Files.writeString(dir.resolve("gsva.log"), String.join("\n",
                "! 1 rows with constant values throughout the columns",
                "! Rows with constant values are discarded",
                "ℹ Row-wise ECDF estimation with Gaussian kernels"));
        var manifest = new java.util.LinkedHashMap<String,Object>();
        var warnings = GsvaScoreCli.upstreamAlerts(log, manifest);
        assertEquals(List.of("1 rows with constant values throughout the columns",
                "Rows with constant values are discarded"), warnings);
        assertEquals("Row-wise ECDF estimation with Gaussian kernels", manifest.get("upstream_ecdf_message"));
        Files.writeString(log, "ℹ Direct row-wise ECDFs estimation");
        assertTrue(GsvaScoreCli.upstreamAlerts(log, manifest).isEmpty());
        assertEquals("Direct row-wise ECDFs estimation", manifest.get("upstream_ecdf_message"));
    }

    @Test void distinguishesMissingExplicitLibraryFromAnalysisErrors() throws Exception {
        assertEquals(3, run("new", "--edition", "2.6.15", "--kernel", "auto", "--r-library",
                dir.resolve("absent-library").toString()));
        assertTrue(Files.readString(dir.resolve("new/WARNINGS.md")).contains("R library directory is unavailable"));
        assertTrue(Files.readString(dir.resolve("new/manifest.yaml")).contains("skipped"));
    }
}
