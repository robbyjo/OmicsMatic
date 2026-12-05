/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.List;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class CellectAnnotationTest {
    @TempDir Path dir;

    private Path input(String name, String body) throws IOException {
        return Files.writeString(dir.resolve(name), body);
    }

    private List<String> table(String filename) throws IOException {
        try (var r = new BufferedReader(new InputStreamReader(
                new GZIPInputStream(Files.newInputStream(dir.resolve("out").resolve(filename))),
                StandardCharsets.UTF_8))) {
            return r.lines().toList();
        }
    }

    private CellectAnnotation.Summary run(String spec, String genes, String bim, int window) throws IOException {
        return CellectAnnotation.run(input("spec.csv", spec), input("coords", genes),
                input("sizes", "22 100000\n"), input("chr.bim", bim), 22, window, dir.resolve("out"));
    }

    private String bim(int... positions) {
        StringBuilder s = new StringBuilder();
        for (int i = 0; i < positions.length; i++)
            s.append("22 rs").append(i).append(" 0.1 ").append(positions[i]).append(" A G\n");
        return s.toString();
    }

    @Test void duplicateGenesSortColumnsAndKeepIndividualBimRows() throws IOException {
        var report = run("gene,B,A\ng1,9,9\ng1,1,3\ng2,4,-2\ngUnknown,4,9\n",
                "g1 22 10 30 + ONE\ng2 22 20 40 + TWO\ng3 22 35 45 + THREE\n",
                bim(21, 9, 20, 31, 36, 41, 45, 46, 21), 0);
        assertEquals(9, report.variants());
        assertEquals(3, report.specificityGenes());
        assertEquals(2, report.matchedGenes());
        assertEquals(7, report.overlaps());
        assertTrue(report.warnings().stream().anyMatch(s -> s.contains("last specificity")));
        assertEquals(List.of("A\tB","3.0\t4.0","0.0\t0.0","3.0\t1.0","-2.0\t4.0",
                "0.0\t4.0","0.0\t0.0","0.0\t0.0","0.0\t0.0","3.0\t4.0"), table("annotation.tsv.gz"));
        assertEquals(List.of("all_genes_in_dataset","1.0","0.0","1.0","1.0","1.0","0.0","0.0","0.0","1.0"), table("control.tsv.gz"));
        assertEquals("22\trs0\t0.1\t21\tg1;g2", table("variants.tsv.gz").get(1));
        assertEquals("22\trs1\t0.1\t9\t", table("variants.tsv.gz").get(2));
    }

    @Test void bedtoolsPointHitsChooseFinestBinBeforeGenomicOrder() throws IOException {
        run("gene,X\na,1\nb,2\nc,3\n","a 22 10 16390 + A\nb 22 16390 16395 + B\nc 22 16395 18000 + C\n",
                bim(9,10,16389,16390,16395,18000,18001),0);
        assertEquals(List.of("X","0.0","1.0","1.0","2.0","2.0","3.0","0.0"), table("annotation.tsv.gz"));
        assertEquals("22\trs3\t0.1\t16390\tb",table("variants.tsv.gz").get(4));
    }

    @Test void clipsAtChromosomeEndsAndRetainsZeroSpecificityGenesInControl() throws IOException {
        run("gene,X\nENSG1,0\nENSG2.1,1\n","ENSG1 22 100 200 + A\nENSG2 22 99300 99400 - B\n",
                bim(1,1200,1201,100000),1);
        assertEquals(List.of("X","0.0","0.0","0.0","0.0"), table("annotation.tsv.gz"));
        assertEquals(List.of("all_genes_in_dataset","1.0","1.0","0.0","0.0"),table("control.tsv.gz"));
    }

    @Test void duplicateCoordinateRowsHaveOneGeneNameUntilBothEnd() throws IOException {
        run("gene,X\nA,0.6\n","A 22 100 115 + ONE\nA 22 105 120 + TWO\n",bim(107,118),0);
        assertEquals(List.of("CHR\tSNP\tCM\tBP\tGENES","22\trs0\t0.1\t107\tA","22\trs1\t0.1\t118\tA"),table("variants.tsv.gz"));
    }

    @Test void rejectsNonfiniteScoreAndBimChromosomeMismatch() {
        assertThrows(IOException.class,()->run("gene,X\na,NaN\n","a 22 20 30 + A\n",bim(21),0));
        assertThrows(IOException.class,()->run("gene,X\na,2\n","a 22 20 30 + A\n","21 rs0 0 21 A G\n",0));
    }
}
