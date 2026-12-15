/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class QvalueGeneInteractionsTest {
    @TempDir Path dir;

    @Test void selectsFirstSaturatedBonferroniTieAndPreservesLocalFdrCalls() throws Exception {
        Path input = dir.resolve("interaction.tsv"), output = dir.resolve("out");
        Files.writeString(input, "cell\tgene\tmarker\tp\n"
                + "T\tG1\tfirst\t0.9\nT\tG1\tsecond\t0.7\nT\tG2\tmissing\tNA\n"
                + "T\tG2\tbest\t0.01\nT\tG3\tthird\t0.12\nT\tG4\tfourth\t0.5\n"
                + "Platelet\tG5\tomit\t0.66\n");
        int rc = QvalueCli.run(new String[]{"gene-interactions","--input",input.toString(),
                "--group-column","cell","--gene-column","gene","--id-column","marker","--p-column","p",
                "--exclude-groups","Platelet","--pi0","0.75","--out",output.toString()},System.out,System.err);
        assertEquals(0,rc);
        var reference = QvalueNative.analyze(new double[]{1,.01,.12,.5},Map.of("pi0","0.75"),true,true);
        try (var table = PhmTables.open(output.resolve("genes.tsv"),"id","bonferroni_p","qvalue","lfdr")) {
            var rows = table.getRecords();
            assertEquals(4,rows.size());
            assertEquals("first",rows.get(0).get("id"));
            assertEquals("2",rows.get(0).get("n_tests"));
            assertEquals("1",rows.get(1).get("n_tests"));
            assertEquals("best",rows.get(1).get("id"));
            for (int i=0; i<rows.size(); i++) {
                assertEquals(reference.qvalues()[i],Double.parseDouble(rows.get(i).get("qvalue")));
                assertEquals(reference.lfdr()[i],Double.parseDouble(rows.get(i).get("lfdr")));
                assertEquals(reference.lfdr()[i]<.25,Boolean.parseBoolean(rows.get(i).get("selected")));
            }
        }
    }

    @Test void keepsFirstAdjustedMinimumWhenUnequalRawValuesRoundToTheSameProduct() throws Exception {
        Path input = dir.resolve("rounded.tsv"), output = dir.resolve("rounded-out");
        Files.writeString(input, "cell\tgene\tmarker\tp\n"
                + "T\tG1\tbigger\t0.4\nT\tG1\tfirst_minimum\t0.04166666666666667\n"
                + "T\tG1\tmissing\tNA\nT\tG1\traw_minimum\t0.041666666666666664\n"
                + "T\tG2\tother\t0.6\nT\tG3\tother\t0.8\nT\tG4\tother\t0.95\n"
                + "T\tG5\tentirely_missing\tNA\n");
        int rc = QvalueCli.run(new String[]{"gene-interactions","--input",input.toString(),
                "--group-column","cell","--gene-column","gene","--id-column","marker","--p-column","p",
                "--pi0","0.75","--out",output.toString()},System.out,System.err);
        assertEquals(0,rc);
        try (var table = PhmTables.open(output.resolve("genes.tsv"),"gene","id","p","n_tests","bonferroni_p")) {
            var rows = table.getRecords();
            assertEquals(4,rows.size());
            var chosen = rows.get(0);
            assertEquals("G1",chosen.get("gene"));
            assertEquals("first_minimum",chosen.get("id"));
            assertEquals(0.04166666666666667,Double.parseDouble(chosen.get("p")));
            assertEquals("3",chosen.get("n_tests"));
            assertEquals(0.125,Double.parseDouble(chosen.get("bonferroni_p")));
        }
    }
}
