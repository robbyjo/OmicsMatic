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

class DavidOriginalTest {
    @TempDir Path temp;

    private int run(String... options) {
        var args = new ArrayList<>(List.of(options));
        args.addAll(List.of("--out", temp.resolve("result").toString()));
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return DavidCli.run(args.toArray(String[]::new), stream, stream);
        }
    }

    @Test void bothReadersHaveHelpAndPackageResource() throws Exception {
        for (String op : List.of("read-chart-original", "read-clusters-original")) {
            var bytes = new ByteArrayOutputStream();
            try (var stream = new PrintStream(bytes)) {
                assertEquals(0, DavidCli.run(new String[]{op, "--help"}, stream, stream));
            }
            assertTrue(bytes.toString().contains("--r-library"));
        }
        try (var resource = DavidOriginal.class.getResourceAsStream(DavidOriginal.RESOURCE)) {
            assertNotNull(resource);
            assertTrue(resource.readAllBytes().length > 0);
        }
    }

    @Test void missingSavedExportSkipsWithoutInventingResults() throws Exception {
        assertEquals(3, run("read-chart-original", "--input", temp.resolve("absent").toString()));
        assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("Restore the saved DAVID text report"));
        assertFalse(Files.exists(temp.resolve("result/chart.tsv")));
    }

    @Test void unavailableRHasActionableRemediation() throws Exception {
        Path input = Files.writeString(temp.resolve("original.txt"), "");
        assertEquals(3, run("read-clusters-original", "--input", input.toString(),
                "--rscript", temp.resolve("absent-Rscript").toString()));
        assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("--rscript"));
        assertFalse(Files.exists(temp.resolve("result/clusters.tsv")));
    }

    @Test void rejectsUnsupportedOption() {
        assertEquals(2, run("read-chart-original", "--genes", "user-list.txt"));
        assertFalse(Files.exists(temp.resolve("result/chart.tsv")));
    }
}
