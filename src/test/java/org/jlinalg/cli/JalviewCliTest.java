/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class JalviewCliTest {
    @TempDir Path root;

    @Test void identityGapBoundaryAndCenteredMeans() throws Exception {
        Path input = Files.writeString(root.resolve("test.fa"), ">a\na-IX\n>b\nAALX\n>c\nAALX\n>d\nAALX\n");
        String[] args = {"--method","conservation","--fasta",input.toString(),"--window","3","--out",root.resolve("out").toString()};
        assertEquals(0, JalviewCli.run(args,System.out,System.err));
        List<String> rows = Files.readAllLines(root.resolve("out/results/conservation.tsv"));
        assertEquals("1\t*\t11\tNA",rows.get(1));
        assertEquals("2\t-\t0\t7.0",rows.get(2));
        assertEquals("3\t+\t10\t7.0",rows.get(3));
        assertEquals("4\t*\t11\tNA",rows.get(4));
        assertEquals(2, JalviewCli.run(args,System.out,System.err));
    }

    @Test void badAlignmentAndEvenWindowRetainWarnings() throws Exception {
        Path input = Files.writeString(root.resolve("test.fa"), ">a\nAA\n>b\nA\n");
        for (String name : List.of("ragged","even")) {
            if (name.equals("even")) Files.writeString(input,">a\nAA\n>b\nAA\n");
            Path out = root.resolve(name);
            assertEquals(2, JalviewCli.run(new String[]{"--method","conservation","--fasta",input.toString(),"--window","2","--out",out.toString()},System.out,System.err));
            assertFalse(Files.exists(out.resolve("results")));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(name.equals("even") ? "odd" : "Unequal"));
        }
    }

    @Test void unqualifiedRuntimeSkipsWithInstallAction() throws Exception {
        Path jar = Files.writeString(root.resolve("other.jar"),"other");
        Path out = root.resolve("skip");
        assertEquals(3, JalviewCli.run(new String[]{"--method","render","--jar",jar.toString(),"--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Download"));
        assertFalse(Files.exists(out.resolve("results")));
    }
}
