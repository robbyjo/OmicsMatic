/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SnptestOriginalTest {
    @TempDir Path root;
    private final ByteArrayOutputStream output = new ByteArrayOutputStream();

    private int run(String op, String... args) {
        try (var stream = new PrintStream(output)) { return SnptestOriginal.run(op, args, stream, stream); }
    }

    @Test void helpIdentifiesInputFormatsAndMethod() {
        assertEquals(0, run("newml-original","--help"));
        for (String value : new String[]{"--vcf","--bgen","--sample","--interaction","--exclude-samples","--snptest"})
            assertTrue(output.toString().contains(value));
    }

    @Test void missingOriginalCreatesSkipAndNoResults() throws Exception {
        Path out = root.resolve("no-runtime");
        assertEquals(3, run("newml-original","--snptest",root.resolve("absent").toString(),"--out",out.toString()));
        String warning = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warning.contains("SKIP3")); assertTrue(warning.contains("2.5.6")); assertTrue(warning.contains("SNPTEST_BIN"));
        assertFalse(Files.exists(out.resolve("associations.out")));
    }

    @Test void wrongBinaryCannotMasqueradeAsOxfordRelease() throws Exception {
        Path wrong = Files.writeString(root.resolve("snptest.bin"),"unknown binary");
        Path out = root.resolve("wrong-runtime");
        assertEquals(3, run("ml-original","--snptest",wrong.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("unrecognized binary"));
    }

    @Test void oldAlgorithmsRejectNewmlOnlySettings() {
        assertEquals(2, run("score-original","--interaction","carrier"));
        assertEquals(2, run("expected-original","--min-samples","100"));
        assertEquals(2, run("newml-original","--exclude-samples"));
        assertEquals(2, run("unknown-original","--help"));
    }
}
