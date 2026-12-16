/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.phylogeny.NewickTree;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Set;
import java.util.zip.GZIPOutputStream;

import static org.junit.jupiter.api.Assertions.*;
import static org.junit.jupiter.api.Assumptions.assumeTrue;

class PhylipOriginalCliTest {
    @TempDir Path dir;

    @Test void preservesOrderRootWeightsAndPolytomiesAcrossCompressedTrees() throws Exception {
        String trees = "999\n[&R] (('long,tip':0.1,'O''Brien':2.5)99[&index=3],C,D)[0.375];\n"
                + "(('O''Brien',C),'long,tip',D)[&index=23];";
        Path input = dir.resolve("panel.gz");
        try (var gz = new GZIPOutputStream(Files.newOutputStream(input))) { gz.write(trees.getBytes(StandardCharsets.UTF_8)); }
        Path output = dir.resolve("intree");
        var panel = PhylipOriginalCli.prepare(input, output);
        assertEquals(List.of("long,tip", "O'Brien", "C", "D"), List.copyOf(panel.aliases().keySet()));
        assertEquals(2, panel.trees());
        assertEquals(1, panel.weighted());
        assertEquals(1.375, panel.weight());
        assertEquals("((T000000001,T000000002),T000000003,T000000004)[0.375];\n"
                + "((T000000002,T000000003),T000000001,T000000004);\n", Files.readString(output));
        assertEquals("C\nC\nC\nO\n2\nY\n0.75\n", PhylipOriginalCli.menu("threshold", "0.75", false, "O'Brien", panel.aliases()));
        assertEquals("C\nR\nY\n", PhylipOriginalCli.menu("strict", null, true, null, panel.aliases()));
    }

    @Test void validatesMenusAndOutgroupsBeforeInvokingAnyProgram() {
        var tips = java.util.Map.of("A","t1", "B","t2");
        assertThrows(IllegalArgumentException.class, () -> PhylipOriginalCli.menu("majority", ".5", false, null, tips));
        assertThrows(IllegalArgumentException.class, () -> PhylipOriginalCli.menu("threshold", null, false, null, tips));
        for (String p : List.of("0.4999", "1.01", "Infinity", "NaN"))
            assertThrows(IllegalArgumentException.class, () -> PhylipOriginalCli.menu("threshold", p, false, null, tips));
        assertThrows(IllegalArgumentException.class, () -> PhylipOriginalCli.menu("extended", null, true, "A", tips));
        assertThrows(IllegalArgumentException.class, () -> PhylipOriginalCli.menu("extended", null, false, "missing", tips));
    }

    @Test void rejectsMismatchedTaxaAndMalformedOrNegativeWeights() throws Exception {
        for (String text : List.of("(A,B,C);\n(A,B,D);", "(A,B,C)[-0.2];", "(A,B,C)[0.2garbage];")) {
            Path input = dir.resolve("input");
            Files.writeString(input, text);
            assertThrows(IOException.class, () -> PhylipOriginalCli.prepare(input, dir.resolve("intree")));
        }
        Files.writeString(dir.resolve("input"), "(A,A,B);");
        assertThrows(IllegalArgumentException.class, () -> PhylipOriginalCli.prepare(dir.resolve("input"), dir.resolve("intree")));
    }

    @Test void distinguishesUnavailablePrerequisitesFromBadInputsAndPreservesExistingOutput() throws Exception {
        Path input = dir.resolve("input"), exe = dir.resolve("missing-binary");
        Files.writeString(input, "(A,B,C);\n");
        assertEquals(3, run(input, exe, "missing"));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("--executable"));
        assertFalse(Files.exists(dir.resolve("missing/consensus.nwk")));
        Files.writeString(input, "(A,B,C)[0];\n");
        assertEquals(3, run(input, exe, "zero"));
        Files.writeString(input, "(A,B,C);\n(A,B,D);\n");
        assertEquals(2, run(input, exe, "invalid"));
        assertFalse(Files.exists(dir.resolve("invalid/outtree")));
        Files.createDirectory(dir.resolve("exists"));
        Files.writeString(dir.resolve("exists/preserved"), "keep");
        assertEquals(2, run(input, exe, "exists"));
        assertEquals("keep", Files.readString(dir.resolve("exists/preserved")));
    }

    @Test void verifiesOriginalVersionAndGenuineReturnedTreeWhenInstalled() throws Exception {
        Path exe = Path.of(System.getenv().getOrDefault("OMICSMATIC_PHYLIP_CONSENSE",
                Path.of(System.getProperty("user.home"), ".local","share","omicsmatic","phylip","3.697","consense").toString()));
        assumeTrue(Files.isRegularFile(exe) && Files.isExecutable(exe));
        Path input = dir.resolve("input");
        Files.writeString(input, "(('quoted tip',B),C,D)[2];\n(('quoted tip',C),B,D);\n");
        assertEquals(0, run(input, exe, "genuine", "--method","threshold","--threshold",".5","--outgroup","B"));
        assertTrue(Files.readString(dir.resolve("genuine/outfile")).contains("Consensus tree program, version 3.697"));
        assertEquals(Set.of("quoted tip","B","C","D"), NewickTree.parse(Files.readString(dir.resolve("genuine/consensus.nwk"))).taxa());
        assertTrue(Files.readString(dir.resolve("genuine/outtree")).contains("T000000002"));
    }

    private int run(Path input, Path exe, String destination, String... extra) {
        var args = new java.util.ArrayList<>(List.of("--trees",input.toString(),"--executable",exe.toString(),"--out",dir.resolve(destination).toString()));
        args.addAll(List.of(extra));
        try (var stream = new PrintStream(new ByteArrayOutputStream(), true, StandardCharsets.UTF_8)) {
            return PhylipOriginalCli.run(args.toArray(String[]::new), stream, stream);
        }
    }
}
