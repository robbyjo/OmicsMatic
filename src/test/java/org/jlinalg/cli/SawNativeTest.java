/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class SawNativeTest {
    @TempDir Path temp;

    private Map<String,Object> gem(String data,int bin) throws Exception {
        Path in=temp.resolve("input.gem");
        Files.writeString(in,data);
        return SawNative.run("bin-expression",Map.of("gem",in.toString(),"bin-size",String.valueOf(bin)),temp);
    }

    @Test void binsGeneAndExonValuesAcrossSeparatedRunsOnOriginalGrid() throws Exception {
        var info=gem("#OffsetX=8\n#OffsetY=3\ngeneID\tx\ty\tMIDCount\tExonCount\nA\t5\t5\t1\t1\nB\t7\t9\t2\t1\nA\t8\t5\t7\t3\nA\t10\t6\t1\t0\n",5);
        assertEquals(3L,info.get("expression_rows"));
        assertEquals(5L,info.get("whole_min_x")); assertEquals(0L,info.get("whole_min_y"));
        assertEquals(List.of("geneID\tgeneName\tx\ty\tMIDCount\tExonCount","A\t\t5\t5\t8\t4",
            "A\t\t10\t5\t1\t0","B\t\t5\t5\t2\t1"),Files.readAllLines(temp.resolve("gene-expression.tsv")));
        assertEquals(List.of("x\ty\tMIDCount\tgeneCount\tExonCount","5\t5\t10\t2\t5","10\t5\t1\t1\t0"),
            Files.readAllLines(temp.resolve("whole-expression.tsv")));
    }

    @Test void binOneRetainsRepeatedCoordinatesAndCountsOccurrences() throws Exception {
        var info=gem("geneID\tx\ty\tMIDCount\nA\t1\t2\t12\nA\t1\t2\t12\nZ\t1\t2\t1\n",1);
        assertEquals(3L,info.get("expression_rows"));
        assertEquals("1\t2\t25\t3\t",Files.readAllLines(temp.resolve("whole-expression.tsv")).get(1));
        assertFalse((boolean)info.get("exon_counts_available"));
    }

    @Test void storesQuantileClippedWholeExpressionAndUnclippedSparseGeneCounts() throws Exception {
        var text=new StringBuilder("geneID\tx\ty\tMIDCount\n");
        for (int i=0;i<=1000;i++) text.append("G\t").append(i*2).append("\t0\t").append(i==1000?1000:1).append('\n');
        var info=gem(text.toString(),2);
        assertEquals(1L,info.get("whole_max_mid"));
        assertEquals("2000\t0\t255\t1\t",Files.readAllLines(temp.resolve("whole-expression.tsv")).get(1001));
        assertEquals("G\t\t2000\t0\t1000\t",Files.readAllLines(temp.resolve("gene-expression.tsv")).get(1001));
    }

    @Test void originalBin100UsesFloorOfOccupiedTenthForE10() throws Exception {
        var text=new StringBuilder("geneID\tx\ty\tMIDCount\n");
        for (int i=0;i<11;i++) text.append("G\t").append(i*100).append("\t0\t").append(i+1).append('\n');
        text.append("Z\t54\t0\t0\n");
        gem(text.toString(),100);
        var rows=Files.readAllLines(temp.resolve("gene-stats.tsv"));
        assertEquals((float)(11.0/66*100),Float.parseFloat(rows.get(1).split("\t")[2]));
        assertEquals("Z\t0\tNaN",rows.get(2));
    }

    @Test void usesPercentileAtBin100AndOriginalPrebinTotalWhenTheStoredBinWraps() throws Exception {
        StringBuilder values=new StringBuilder("geneID\tx\ty\tMIDCount\n");
        for (int i=0;i<1001;i++)
            values.append("A\t").append(i*100).append("\t0\t").append(i==1000?7000:1).append('\n');
        for (int i=0;i<3;i++) values.append("B\t0\t0\t2000000000\n");
        for (int i=1;i<=9;i++) values.append("B\t").append(i*100).append("\t0\t1\n");
        var info=gem(values.toString(),100);
        assertEquals(7000L,info.get("whole_max_mid"));
        var stats=Files.readAllLines(temp.resolve("gene-stats.tsv"));
        String[] b=stats.get(1).split("\t");
        assertEquals("B",b[0]);
        assertEquals(1705032713L,Long.parseLong(b[1]));
        assertEquals((float)(1705032704.0/6000000009L*100),Float.parseFloat(b[2]));
    }

    @Test void readsGenuineCompoundStorageTypesAndCompressedExons() throws Exception {
        Path source=Path.of(SawNativeTest.class.getResource("/saw/bin1-tiny.gef").toURI());
        var info=SawNative.run("bin-expression",Map.of("gef",source.toString(),"bin-size","5"),temp);
        assertEquals(2L,info.get("expression_rows"));
        assertEquals(List.of("geneID\tgeneName\tx\ty\tMIDCount\tExonCount","AB\t\t0\t5\t307\t134","Z\t\t0\t5\t11\t3"),
            Files.readAllLines(temp.resolve("gene-expression.tsv")));
        assertEquals("0\t5\t318\t2\t137",Files.readAllLines(temp.resolve("whole-expression.tsv")).get(1));
    }
}
