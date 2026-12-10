/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MvmapitOriginalCliTest {
    @TempDir Path temp;

    private int run(String tag, String... extra) throws Exception {
        Path x = temp.resolve("x.tsv"), y = temp.resolve("y.tsv");
        Files.writeString(x, "variant\ts1\ts2\ts3\ts4\nmono\t0\t0\t0\t0\nA\t0\t1\t2\t1\nB\t1\t2\t0\t1\n");
        Files.writeString(y, "sample\ttrait\ns2\t2\ns1\t3\ns4\t2.5\ns3\t1\n");
        var options = new ArrayList<>(List.of("--genotypes", x.toString(), "--phenotypes", y.toString(),
                "--trait", "trait", "--out", temp.resolve(tag).toString()));
        options.addAll(List.of(extra));
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return MvmapitOriginalCli.run(options.toArray(String[]::new), stream, stream);
        }
    }

    @Test void missingPrivateLibrarySkipsWithRecovery() throws Exception {
        assertEquals(3, run("missing", "--r-library", temp.resolve("no-package").toString()));
        assertTrue(Files.readString(temp.resolve("missing/WARNINGS.md")).contains("runtime_install.R"));
        assertFalse(Files.exists(temp.resolve("missing/results.tsv")));
    }

    @Test void constantPhenotypeFailsBeforeAnyRuntimeRequest() throws Exception {
        Path x = temp.resolve("xs"), y = temp.resolve("ys"), target = temp.resolve("constant");
        Files.writeString(x, "variant\ts1\ts2\ts3\nA\t0\t1\t2\nB\t1\t2\t0\n");
        Files.writeString(y, "sample\ttrait\ns2\t1\ns1\t1\ns3\t1\n");
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(2, MvmapitOriginalCli.run(new String[]{"--genotypes", x.toString(), "--phenotypes", y.toString(),
                    "--trait", "trait", "--rscript", "unavailable", "--out", target.toString()}, stream, stream));
        }
        assertTrue(Files.readString(target.resolve("WARNINGS.md")).contains("constant phenotype"));
    }

    @Test void invalidMethodAndToleranceFailBeforeLaunchingR() throws Exception {
        assertEquals(2, run("bad-test", "--test", "fame"));
        assertEquals(2, run("bad-accuracy", "--accuracy", "NaN"));
        assertEquals(2, run("bad-release", "--version", "1.0"));
        assertFalse(Files.exists(temp.resolve("bad-accuracy/results.tsv")));
    }

    @Test void missingRscriptSkipsAndPrivateMatricesAreRemoved() throws Exception {
        assertEquals(3, run("offline", "--rscript", temp.resolve("no-rscript").toString()));
        assertTrue(Files.readString(temp.resolve("offline/WARNINGS.md")).contains("Rscript could not start"));
        assertFalse(Files.exists(temp.resolve("offline/work")));
    }

    @Test void failedVariantLookupIsAnInputError() throws Exception {
        Path ids = temp.resolve("selected.txt");
        Files.writeString(ids, "not-present\n");
        assertEquals(2, run("absent", "--variants", ids.toString()));
        assertTrue(Files.readString(temp.resolve("absent/WARNINGS.md")).contains("Requested variant absent"));
    }
}
