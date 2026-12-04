/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class StereopyCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream output = new ByteArrayOutputStream();
    private final PrintStream log = new PrintStream(output, true, StandardCharsets.UTF_8);

    private int run(String operation, Path input, String out, String... extra) {
        var args = new ArrayList<>(List.of(operation, "--no-config", "--input", input.toString(), "--out", dir.resolve(out).toString()));
        args.addAll(List.of(extra));
        return JLinAlgCli.run(args.toArray(String[]::new), log, log);
    }

    private static String unzip(Path path) throws IOException {
        try (var input = new GZIPInputStream(Files.newInputStream(path))) {
            return new String(input.readAllBytes(), StandardCharsets.UTF_8);
        }
    }

    @Test void sparseTissueGemsRespectReferenceOrderIdentifiersMissingRowsAndInt32() throws Exception {
        Path gem = dir.resolve("sample.gem.gz");
        String content = """
                #FileFormat=GEMv0.2
                geneID\tgeneName\tx\ty\tMIDCount\tExonCount\tCellID
                G2\tMY_9\t45\t4\t2\t231\ta
                G1\tA_1\t81\t42\t4\t300\ta
                G1\tA_1\t5\t5\t2\t20\tb
                G1\tA_1\t0\t0\t2147483647\t1\tb
                G2\tMY_9\t81\t42\t0\t555\tc
                G2\tNA\t44\t8\t231\t8\tb
                G2\tMY_9\t44\t0\t131\t9\tNA
                """;
        try (var zip = new GZIPOutputStream(Files.newOutputStream(gem))) { zip.write(content.getBytes(StandardCharsets.UTF_8)); }
        assertEquals(0, run("stereopy-bin-gem", gem, "bins", "--bin-size", "40"), output.toString());
        Path results = dir.resolve("bins/results");
        assertEquals("spot\tx\ty\n0\t0\t0\n343597383720\t80\t40\n171798691840\t40\t0\n", Files.readString(results.resolve("spots.tsv")));
        assertEquals("gene_id\tgene_name_underline\treal_gene_name\nG1\tA_1\tA\nG2\tMY_9\tMY\n", Files.readString(results.resolve("genes.tsv")));
        assertEquals("%%MatrixMarket matrix coordinate integer general\n3 2 4\n1 1 -2147483647\n2 1 4\n3 2 2\n2 2 0\n", unzip(results.resolve("matrix.mtx.gz")));
        assertTrue(Files.readString(dir.resolve("bins/manifest.yaml")).contains("dropped_missing_rows: 2"));
    }

    @Test void sumsAcrossSpillBoundariesAndSortsNumericGenes() throws Exception {
        Path gem = dir.resolve("spill.gem.gz");
        try (var zip = new GZIPOutputStream(Files.newOutputStream(gem));
             var text = new BufferedWriter(new OutputStreamWriter(zip, StandardCharsets.UTF_8))) {
            text.write("geneID\tx\ty\tMIDCounts\n10\t9\t9\t8\n");
            for (int i = 0; i < 250_001; i++) text.write("2\t9\t9\t1\n");
        }
        assertEquals(0, run("stereopy-bin-gem", gem, "spill", "--bin-size", "5"), output.toString());
        assertEquals("gene_id\n2\n10\n", Files.readString(dir.resolve("spill/results/genes.tsv")));
        assertEquals("%%MatrixMarket matrix coordinate integer general\n1 2 2\n1 1 250001\n1 2 8\n", unzip(dir.resolve("spill/results/matrix.mtx.gz")));
    }

    @Test void invalidGeneTablePublishesFailureWithoutScientificResults() throws Exception {
        Path gem = Files.writeString(dir.resolve("invalid.gem"), "geneID\tgeneName\tx\ty\tUMICount\nA\tS\t1\t1\t2\nB\tS\t1\t1\t3\n");
        assertEquals(2, run("stereopy-bin-gem", gem, "bad"));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("geneName.unique() length 1"));
        assertFalse(Files.exists(dir.resolve("bad/results")));
    }

    @Test void missingVersionedRuntimeSkipsCellAndTissueConversionProminently() throws Exception {
        Path input = Files.writeString(dir.resolve("source.gef"), "runtime-independent probe");
        assertEquals(3, run("stereopy-convert", input, "cell", "--format", "gef", "--bin-type", "cell_bins",
                "--version", "1.1.0", "--cal-qc", "--raw-checkpoint", "--flavor", "seurat", "--python", dir.resolve("missing-python").toString()), output.toString());
        assertTrue(Files.readString(dir.resolve("cell/WARNINGS.md")).contains("stereopy==1.1.0"));
        assertTrue(Files.readString(dir.resolve("cell/manifest.yaml")).contains("analysis_status: skipped"));
        assertFalse(Files.exists(dir.resolve("cell/results")));
        assertEquals(3, run("stereopy-convert", input, "face", "--format", "gef", "--version", "0.12.1",
                "--bin-size", "30", "--raw-checkpoint", "--python", dir.resolve("missing-python").toString()));
        assertTrue(output.toString().contains("SKIPPED."));
    }

    @Test void runtimeWarningPreservesThePythonCauseAfterBufferedNativeStatus() throws Exception {
        Path log = dir.resolve("stereopy.log");
        Files.writeString(log, "Traceback (most recent call last):\n"
                + "Exception: convert to AnnData should have raw data\npath:/tmp/section.gef bin:30\n");
        String warning = StereopyCli.failureMessage(log, "0.12.1", 2, "Select the runtime.");
        assertTrue(warning.contains("Exception: convert to AnnData should have raw data"));
        assertTrue(warning.contains("--raw-checkpoint"));
        assertFalse(StereopyCli.failureMessage(log, "1.1.0", 2, "Select the runtime.").contains("--raw-checkpoint"));

        Files.writeString(log, "KeyError: first\nValueError: invalid gene index\npath:/tmp/section.gef bin:30\n");
        warning = StereopyCli.failureMessage(log, "0.12.1", 2, "Select the runtime.");
        assertTrue(warning.startsWith("ValueError: invalid gene index"));
        assertFalse(warning.contains("--raw-checkpoint"));

        Files.writeString(log, "The Stereopy runtime or its native libraries could not load: missing gefpy\nfinished bailout\n");
        warning = StereopyCli.failureMessage(log, "0.12.1", 3, "Select the runtime.");
        assertTrue(warning.contains("missing gefpy"));
        assertTrue(warning.contains("Select the runtime."));
        assertFalse(warning.contains("--raw-checkpoint"));
    }

    @Test void refusesIncompatibleFlagsAndRetainsPreviousOutputs() throws Exception {
        Path input = Files.writeString(dir.resolve("data.gef"), "probe");
        assertEquals(2, run("stereopy-convert", input, "bad", "--format", "gef", "--version", "1.1.0",
                "--bin-type", "clusters", "--bin-size", "40"));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("bins|cell_bins"));
        Path old = Files.writeString(dir.resolve("bad/preserved"), "previous");
        assertEquals(2, run("stereopy-convert", input, "bad", "--format", "gef", "--version", "1.1.0"));
        assertEquals("previous", Files.readString(old));
    }
}
