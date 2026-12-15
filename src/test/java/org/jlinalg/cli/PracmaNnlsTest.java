/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.List;
import org.apache.commons.math3.linear.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PracmaNnlsTest {
    @TempDir Path dir;

    @Test void passiveVariableCanLeaveTheFit() throws Exception {
        var a = MatrixUtils.createRealMatrix(new double[][]{{2,1},{2,0}});
        var fit = PracmaNnls.fit(a,new ArrayRealVector(new double[]{1,-0.1}),1e-13);
        assertArrayEquals(new double[]{0,1},fit.coefficients(),1e-13);
        assertArrayEquals(new double[]{0,-0.1},fit.residuals(),1e-13);
        assertEquals(0.01,fit.rss(),1e-13);
        assertEquals(2,fit.iterations());
    }

    private int fit(String dest, String s) throws Exception {
        Path basis = Files.writeString(dir.resolve("b.tsv"),"feature\tleft\tright\na\t1\t0\nb\t0\t1\nc\t1\t1\n");
        Path samples = Files.writeString(dir.resolve("s.tsv"),s);
        return PracmaCli.run(new String[]{"lsqnonneg","--basis",basis.toString(),"--observations",
                samples.toString(),"--out",dir.resolve(dest).toString()},System.out,System.err);
    }

    @Test void independentColumnsNoImplicitRefitOrFeatureReordering() throws Exception {
        assertEquals(0,fit("ok","feature\tx\ty\tzero\na\t3\t0\t0\nb\t2\t0\t0\nc\t5\t8\t0\n"));
        var rows = Files.readAllLines(dir.resolve("ok/fit.tsv"));
        assertEquals(4,rows.size());
        assertTrue(rows.get(1).contains("\tfalse\t"));
        assertTrue(rows.get(2).contains("\ttrue\t"));
        assertEquals("zero\t0.0\tNA\ttrue\t0",rows.get(3));
        var coeff = Files.readAllLines(dir.resolve("ok/coefficients.tsv"));
        assertEquals(3,Double.parseDouble(coeff.get(1).split("\t")[2]),1e-10);
        assertEquals(0.4,Double.parseDouble(coeff.get(2).split("\t")[3]),1e-10);
        assertTrue(Files.readString(dir.resolve("ok/WARNINGS.md")).contains("2 fits"));
        int i = 0;
        for (String body : List.of("b\t2\na\t3\nc\t5\n","a\t1\nb\t1\nb\t2\n","a\t1\nb\tNaN\nc\t3\n")) {
            String dest = "bad"+i++;
            assertEquals(2,fit(dest,"feature\tx\n"+body));
            assertFalse(Files.exists(dir.resolve(dest+"/coefficients.tsv")));
        }
    }
}
