/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import jdistlib.Normal;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GenabelRankNormalTest {
    @TempDir Path directory;

    @Test void maximumTiesUseTheAverageRankAsDenominator() throws IOException {
        double[] observed = GenabelRankNormal.transform(new double[]{4, 1, Double.NaN, 2, 4}, "x");
        double high = Normal.quantile(3.0/3.5, 0, 1, true, false);
        assertArrayEquals(new double[]{high, Normal.quantile(0.5/3.5, 0, 1, true, false), Double.NaN,
                Normal.quantile(1.5/3.5, 0, 1, true, false), high}, observed, 1e-14);
    }

    @Test void constantBinaryAndNonfiniteCasesFollowVectorSource() throws IOException {
        assertThrows(IOException.class, () -> GenabelRankNormal.transform(new double[]{0, -0.0, Double.NaN}, "constant"));
        assertThrows(IOException.class, () -> GenabelRankNormal.transform(new double[]{2, 5, 2, Double.NaN}, "binary"));
        for (double x : GenabelRankNormal.transform(new double[]{1, 2, Double.POSITIVE_INFINITY}, "infinite"))
            assertTrue(Double.isNaN(x));
        assertTrue(Double.isNaN(GenabelRankNormal.transform(new double[]{Double.NaN}, "missing")[0]));
    }

    @Test void cliPreservesOrderAcrossColumnsAndRejectsReusedIds() throws IOException {
        Path input = directory.resolve("phenotypes.tsv");
        Files.writeString(input, "id\ta\tb\n03\t3\tNA\n01\t1\t-1\n04\t4\t0\n02\t2\t2\n");
        Path out = directory.resolve("complete");
        assertEquals(0, GenabelRankNormal.run(new String[]{"rntransform","--phenotypes",input.toString(),
                "--trait","a,b","--out",out.toString()},System.out,System.err));
        var rows=Files.readAllLines(out.resolve("rank-normal.tsv"));
        assertEquals("id\ta\tb",rows.get(0));
        assertEquals("03",rows.get(1).split("\\t")[0]);
        assertTrue(rows.get(1).endsWith("\tNA"));
        Files.writeString(input,"id\ta\n01\t0\n01\t1\n02\t2\n");
        out=directory.resolve("bad");
        assertEquals(2,GenabelRankNormal.run(new String[]{"rntransform","--phenotypes",input.toString(),
                "--trait","a","--out",out.toString()},System.out,System.err));
        assertFalse(Files.exists(out.resolve("rank-normal.tsv")));
    }
}
