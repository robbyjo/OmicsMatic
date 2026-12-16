/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Demultiplex2CliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream text = new ByteArrayOutputStream();

    private int run(String... argv) {
        try (var output = new PrintStream(text)) { return Demultiplex2Cli.run(argv, output, output); }
    }
    private String matrix() throws Exception {
        return Files.writeString(dir.resolve("input.tsv"),"cell\tA\tB\na\t1\t0\nb\t0\t1\n").toString();
    }

    @Test void familyHelpListsBothProviders() {
        assertEquals(0,run("--help"));
        assertTrue(text.toString().contains("demultiplex2 classify-original"));
        assertTrue(text.toString().contains("demultiplex2 classify "));
    }

    @Test void invalidOperationAndOptionFail() {
        assertEquals(2,run("unrecognized"));
        assertEquals(2,run("classify-original","--unknown","x"));
    }

    @Test void missingMatrixPreservesDiagnostic() {
        Path out=dir.resolve("missing");
        assertEquals(3,run("classify-original","--input",dir.resolve("absent.tsv").toString(),"--out",out.toString()));
        assertTrue(Files.exists(out.resolve("WARNINGS.md")));
        assertFalse(Files.exists(out.resolve("assignments.tsv")));
    }

    @Test void missingRuntimeAndLibraryIdentifyRecoveryOption() throws Exception {
        for(String option:new String[]{"--r-library","--rscript"}) {
            Path out=dir.resolve(option.substring(2));
            assertEquals(3,run("classify-original","--input",matrix(),option,dir.resolve("absent").toString(),"--out",out.toString()));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(option));
            assertFalse(Files.exists(out.resolve("original.rds")));
        }
    }

    @Test void invalidStatisticalOptionsAndEditionFailBeforeLaunch() throws Exception {
        String[][] cases={{"--min-quantile-fit","0.95"},{"--prob-cut","2"},{"--edition","latest"},{"--max-iter","0"},{"--residual-type","identity"}};
        for (String[] option:cases) {
            Path out=dir.resolve(option[0].substring(2));
            assertEquals(2,run("classify-original","--input",matrix(),option[0],option[1],"--out",out.toString()));
        }
    }
}
