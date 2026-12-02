/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import org.jlinalg.stats.ColumnNormality;
import org.jlinalg.stats.StatisticalTests;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ColumnNormalityTest {
    @Test void orderAndUnitsDoNotChangeShapiroWilk() {
        double[] sorted = {-3,-2,-1,0,1,2,4,5};
        double[] shuffled = {2,-3,5,4,0,-2,1,-1};
        double expected = StatisticalTests.shapiroWilk(sorted).statistic();
        assertEquals(expected,StatisticalTests.shapiroWilk(shuffled).statistic(),1e-14);
        assertEquals(2,shuffled[0]);
        for (int i = 0; i < shuffled.length; i++) shuffled[i] = Math.scalb(shuffled[i],-800);
        assertEquals(expected,StatisticalTests.shapiroWilk(shuffled).statistic(),1e-14);
    }

    @Test void tiesBoundsAndDegenerateSamples() {
        var result = ColumnNormality.evaluate(ColumnNormality.Test.LILLIEFORS,new double[]{-3,-2,-1,0,0,1,2,3});
        assertEquals(">",result.relation());
        assertEquals(0.1,result.probability());
        assertThrows(IllegalArgumentException.class,() -> ColumnNormality.evaluate(ColumnNormality.Test.ANDERSON,new double[7]));
        assertThrows(IllegalArgumentException.class,() -> ColumnNormality.evaluate(ColumnNormality.Test.DAGOSTINO,new double[8]));
        assertThrows(IllegalArgumentException.class,() -> ColumnNormality.evaluate(ColumnNormality.Test.SHAPIRO,new double[]{0,Double.NaN,2}));
    }

    @Test void partialGroupsAreVisibleAndNeverOverwrite(@TempDir Path root) throws Exception {
        Path data=root.resolve("input.tsv"),out=root.resolve("analysis");
        Files.writeString(data,"group\ty\nsmall\t2\nsmall\t1\nsmall\t4\n");
        String[] args={"--input",data.toString(),"--value","y","--group","group","--tests","dagostino,shapiro","--out",out.toString()};
        assertEquals(2,ColumnNormalityCli.run(args,System.out,System.err));
        String results=Files.readString(out.resolve("results.tsv"));
        assertTrue(results.contains("\tUNAVAILABLE\t"));
        assertTrue(results.contains("\tOK\t"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("small / dagostino"));
        assertEquals(2,ColumnNormalityCli.run(args,System.out,System.err));
        assertEquals(results,Files.readString(out.resolve("results.tsv")));
    }
}
