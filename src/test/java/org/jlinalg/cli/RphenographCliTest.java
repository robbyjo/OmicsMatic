/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RphenographCliTest {
    @TempDir Path root;
    private int run(String... args) {
        var output = new PrintStream(new ByteArrayOutputStream());
        return RphenographCli.run(args, output, output);
    }

    @Test void retainsIsolatesAsMissingAndParallelLinksAsSeparateEvents() throws Exception {
        Path file = root.resolve("matrix.tsv"), out = root.resolve("out");
        Files.writeString(file, "cell\tx\ty\ns1\t-10\t-10\ns2\t-10\t10\ns3\t10\t-10\ns4\t10\t10\n"
                + "a\t100\t100\nb\t101\t100\nc\t102\t100\n");
        assertEquals(0, run("cluster", "--input", file.toString(), "--k", "2", "--out", out.toString()));
        assertEquals(List.of("cell\tcluster","s1\tNA","s2\tNA","s3\tNA","s4\tNA","a\t1","b\t1","c\t1"),
                Files.readAllLines(out.resolve("membership.tsv")));
        assertEquals(7, Files.readAllLines(out.resolve("edges.tsv")).size());
        assertEquals(15, Files.readAllLines(out.resolve("neighbors.tsv")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("4 cells"));
    }

    @Test void missingMatrixSkipsAndInvalidInputProducesActionWithoutProducts() throws Exception {
        Path missing = root.resolve("missing"), bad = root.resolve("bad"), input = root.resolve("cells.tsv");
        assertEquals(3, run("cluster","--input",input.toString(),"--out",missing.toString()));
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("SKIP3"));
        Files.writeString(input,"cell\tx\na\t1\nb\tNaN\n");
        assertEquals(2, run("cluster","--input",input.toString(),"--out",bad.toString()));
        assertTrue(Files.readString(bad.resolve("WARNINGS.md")).contains("Nonfinite x on line 3"));
        assertFalse(Files.exists(bad.resolve("membership.tsv")));
    }
}
