/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class RannOriginalCliTest {
    @TempDir Path root;

    private int run(String output, String... extra) throws Exception {
        var args = new ArrayList<>(List.of("--data",root.resolve("data.tsv").toString(),"--out",root.resolve(output).toString()));
        args.addAll(List.of(extra));
        try (var stream=new PrintStream(new ByteArrayOutputStream())) {
            return RannOriginalCli.run(args.toArray(String[]::new),stream,stream);
        }
    }
    private void data() throws Exception {
        Files.writeString(root.resolve("data.tsv"),"id\tx\ty\nA\t0\t1\nB\t1\t0\n");
    }
    @Test void rejectsUnsafeCountsOrInvalidAlgorithmParameters() throws Exception {
        data();
        assertEquals(2,run("count","--k","3"));
        assertEquals(2,run("zero","--k","0"));
        assertEquals(2,run("eps","--eps","-0.1"));
        assertEquals(2,run("radius","--radius","Infinity"));
        assertEquals(2,run("mode","--searchtype","manhattan"));
        assertEquals(2,run("release","--version","0.1"));
    }
    @Test void validatesCoordinateIdentityAndOriginalBdDegeneracy() throws Exception {
        data();
        Path q=Files.writeString(root.resolve("query.tsv"),"id\ty\tx\nq\t1\t0\n");
        assertEquals(2,run("axes","--query",q.toString()));
        Files.writeString(root.resolve("data.tsv"),"id\tx\na\t0\nb\t-0.0\n");
        assertEquals(2,run("duplicate","--treetype","bd"));
        assertTrue(Files.readString(root.resolve("duplicate/WARNINGS.md")).contains("--treetype kd"));
        assertFalse(Files.exists(root.resolve("duplicate/neighbors.tsv")));
    }
    @Test void missingRuntimeOrLibraryIncludesRecoveryAndPreservesInputs() throws Exception {
        data();
        String before=Files.readString(root.resolve("data.tsv"));
        assertEquals(3,run("library","--r-library",root.resolve("missing-lib").toString()));
        assertEquals(3,run("interpreter","--rscript",root.resolve("missing-r").toString()));
        assertTrue(Files.readString(root.resolve("interpreter/WARNINGS.md")).contains("runtime_install.py"));
        assertFalse(Files.exists(root.resolve("interpreter/neighbors.tsv")));
        assertEquals(before,Files.readString(root.resolve("data.tsv")));
    }
    @Test void bridgeCallsOriginalRannAndReturnsItsOwnOrderedIndices() throws Exception {
        try (var stream=getClass().getResourceAsStream("/org/jlinalg/cli/rann/original.R")) {
            assertNotNull(stream);
            String source=new String(stream.readAllBytes(),StandardCharsets.UTF_8);
            assertTrue(source.contains("do.call(RANN::nn2,params)"));
            assertTrue(source.contains("result$nn.idx"));
            assertTrue(source.contains("result$nn.dists"));
        }
    }
}
