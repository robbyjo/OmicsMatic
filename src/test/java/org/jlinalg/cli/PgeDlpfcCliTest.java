/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.List;

import static org.junit.jupiter.api.Assertions.*;

class PgeDlpfcCliTest {
    @TempDir Path root;

    private String run(int expected, String... args) {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int actual = PgeDlpfcCli.run(args, stream, stream);
            String text = log.toString(StandardCharsets.UTF_8);
            assertEquals(expected, actual, text);
            return text;
        }
    }

    private void rejected(int code, Path input, String cause) throws IOException {
        Path dir = root.resolve("out");
        String text = run(code, "--input", input.toString(), "--out", dir.toString(),
                "--python", root.resolve("no-python.exe").toString());
        assertTrue(text.contains(cause), text);
        String action = Files.readString(dir.resolve("WARNINGS.md"));
        assertTrue(action.contains(code == 3 ? "SKIP3" : "FAIL2"));
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        for (String name : List.of("subset.h5ad", "data.h5ad", "AGING_hvg6k.txt", "genes.tsv", "work"))
            assertFalse(Files.exists(dir.resolve(name)));
    }

    @Test void helpDeclaresScopeAndActions() {
        String text = run(0, "--help");
        for (var key : List.of("P021", "Source", "X", "raw.X", "1.9.3", "SKIP3", "FAIL2", "6000"))
            assertTrue(text.contains(key));
    }

    @Test void noSilentOverridesOfStudySelection() {
        assertTrue(run(2, "--batch-key", "other", "--out", root.resolve("out").toString()).contains("FAIL2"));
        assertFalse(Files.exists(root.resolve("out")));
    }

    @Test void absentMatrixIsSkipped() throws IOException {
        rejected(3, root.resolve("absent.h5ad"), "absent.h5ad");
    }

    @Test void invalidMatrixIsRejected() throws IOException {
        rejected(2, Files.createFile(root.resolve("empty.h5ad")), "Empty file");
    }

    @Test void missingRuntimeNamesTheRemedy() throws IOException {
        rejected(3, Files.writeString(root.resolve("input.h5ad"), "placeholder"), "--python");
    }

    @Test void rejectOversizedChunkBeforeCallingWorker() throws IOException {
        var dir = root.resolve("invalid");
        assertTrue(run(2, "--chunk-size", "500001", "--out", dir.toString()).contains("chunk-size"));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("FAIL2"));
        assertFalse(Files.exists(dir.resolve("subset.h5ad")));
    }

    @Test void unknownDataDoesNotProduceASelection() throws IOException {
        var options = org.jlinalg.singlecell.ScanpyHighlyVariableGenes.Options.defaults(
                org.jlinalg.singlecell.ScanpyHighlyVariableGenes.Flavor.CELL_RANGER);
        Path file = Files.writeString(root.resolve("invalid.h5ad"), "not an H5AD");
        assertThrows(Exception.class, () -> PgeH5ad.select(file,
                org.jlinalg.singlecell.ScanpyHighlyVariableGenes.Profile.SCANPY_1_9_3, options));
    }
}
