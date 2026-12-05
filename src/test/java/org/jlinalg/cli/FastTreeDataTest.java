/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.HexFormat;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class FastTreeDataTest {
    @TempDir Path temp;

    private Path file(String name, String text) throws IOException {
        return Files.writeString(temp.resolve(name), text, StandardCharsets.UTF_8);
    }

    @Test void inspectsDefaultUpstreamNamesAndActualBytes() throws Exception {
        String source = ">seq_α:discarded label\r\nac g\tU.N-\r\n>seq_2,description\r\nA-C\r\nGY?N\r\n";
        Path alignment = file("aligned.fa", source);
        var audit = FastTreeData.alignment(alignment, true);
        assertEquals(Set.of("seq_α", "seq_2"), audit.taxa());
        assertEquals(2, audit.rows());
        assertEquals(7, audit.sites());
        var digest = MessageDigest.getInstance("SHA-256");
        assertEquals(HexFormat.of().formatHex(digest.digest(source.getBytes(StandardCharsets.UTF_8))), audit.sha256());
        assertEquals(source, Files.readString(alignment));
    }

    @Test void rejectsAmbiguousNamesAndMalformedSequencesWithoutRepairing() {
        for (String input : new String[]{">x:long\nAA\n>x(other)\nAA", "> description\nAA",
            ">x;z\nAA", ">x[y]\nAA", ">x'y\nAA", ">z\nA\n>y\nAA",
            "\n>z\nAA", ">z\nAA\n>y\n", ">z\nA2", ">z\nAZ", ">z\u0000\nAC"}) {
            assertThrows(IOException.class, () -> FastTreeData.alignment(file("invalid.fa", input), true), input);
        }
        assertThrows(IOException.class, () -> FastTreeData.alignment(
            file("invalid.fa", ">taxon " + "x".repeat(4999) + "\nAA\n"), true));
    }

    @Test void acceptsWrappedProteinLettersIncludingLiteralAmbiguities() throws IOException {
        var audit = FastTreeData.alignment(file("protein.fa", ">a comment\nACXz\n?-.\n>b\nUOjb*AC\n"), false);
        assertEquals(7, audit.sites());
        assertEquals(Set.of("a", "b"), audit.taxa());
    }

    @Test void preservesGenuineSinglePairAndIdenticalSequenceOutputShapes() throws IOException {
        var single = FastTreeData.alignment(file("one.fa", ">a\nACD\n"), false);
        var oneTree = FastTreeData.tree(file("one.nwk", "(a:0.00000);\n"), single);
        assertEquals(1, oneTree.tips());
        assertEquals(1, oneTree.branchLengths());
        var pair = FastTreeData.alignment(file("pair.fa", ">a\nACT\n>b\nAGT\n"), true);
        assertEquals(2, FastTreeData.tree(file("pair.nwk", "(b:0.16667,a:0.16667);"), pair).branchLengths());
        var same = FastTreeData.alignment(file("same.fa", ">a\nACT\n>b\nACT\n>c\nACT\n"), true);
        var star = FastTreeData.tree(file("star.nwk", "(a:0.0,c:0.0,b:0.0);"), same);
        assertEquals(3, star.tips());
        assertEquals(4, star.nodes());
        assertEquals(0, star.supports());
    }

    @Test void checksCompleteTipSetSupportsAndFiniteBranchLengths() throws Exception {
        var alignment = FastTreeData.alignment(file("a.fa", ">a\nV\n>b\nK\n>c\nC\n>d\nD\n"), false);
        String expected = "(a:0,((b:0,c:0):0.0,d:0.2)0.985:-0.003);\n";
        var actual = FastTreeData.tree(file("t.nwk", expected), alignment);
        assertEquals(6, actual.branchLengths());
        assertEquals(1, actual.supports());
        assertEquals(HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256")
                    .digest(expected.getBytes(StandardCharsets.UTF_8))), actual.sha256());
        for (String s : new String[]{"(a:1,b:1,c:1);", "(a:1,b:1,c:1,e:1);", "(a:1,b:1,c:1,c:1);",
            "(a,b:1,c:1,d:1);", "(a:NaN,b:1,c:1,d:1);", "((a:1,b:1)1.01:1,c:1,d:1);",
            "((a:1,b:1)0x1p-1:1,c:1,d:1);", "((a:1):1,b:1,c:1,d:1);", "(a:1,b:1,c:1,d:1); a;"}) {
            assertThrows(IOException.class, () -> FastTreeData.tree(file("invalid.nwk", s), alignment), s);
        }
        assertTrue(actual.tips() == alignment.rows());
    }
}
