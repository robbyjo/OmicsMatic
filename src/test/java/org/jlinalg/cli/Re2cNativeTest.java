/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Re2cNativeTest {
    @TempDir Path root;

    Path file(String name, String contents) throws IOException {
        return Files.writeString(root.resolve(name), contents);
    }
    int run(String... args) { return Re2cCli.run(args, System.out, System.err); }
    int pool(Path in, Path cor, String out) {
        return run("lin-sullivan","--input",in.toString(),"--correlation",cor.toString(),"--out",root.resolve(out).toString());
    }

    @Test void preservesNegativeGlsWeightsAndDistinguishesVarianceFromSe() throws IOException {
        Path data = file("input", "rsID b1 s1 b2 s2\nid 1 1 4 2\n");
        assertEquals(0, pool(data, file("matrix","1 .8\n.8 1\n"), "fit"));
        String[] row = Files.readAllLines(root.resolve("fit/results.tsv")).get(1).split("\t");
        assertEquals("id",row[0]);
        assertEquals(0, Double.parseDouble(row[2]), 2e-15);
        assertEquals(.8, Double.parseDouble(row[3]), 1e-15);
        assertEquals(Math.sqrt(.8), Double.parseDouble(row[4]), 1e-15);
        assertEquals(5, Double.parseDouble(row[7]), 1e-14);
        assertEquals(.0253473186774683, Double.parseDouble(row[9]), 1e-14);
    }
    @Test void usesPrincipalSubmatrixAndPreservesSingleStudyExclusions() throws IOException {
        Path data = file("data", "var 1 1 NA NA 4 2\nx NA NA 4 2 NA NA\nagain 1 1 NA NA 4 2\n");
        assertEquals(0, pool(data, file("r","1 .3 0\n.3 1 -.2\n0 -.2 1\n"), "fit"));
        var rows = Files.readAllLines(root.resolve("fit/results.tsv"));
        assertEquals(3,rows.size());
        assertEquals(1.6, Double.parseDouble(rows.get(1).split("\t")[2]), 1e-15);
        assertEquals(rows.get(1).substring(3),rows.get(2).substring(5));
        assertTrue(Files.readString(root.resolve("fit/excluded.tsv")).contains("2\tx\t1\tfewer_than_two_studies"));
        assertTrue(Files.readString(root.resolve("fit/WARNINGS.md")).contains("1 variant rows"));
    }
    @Test void exposesDefaultIndependenceAndPreservesExistingResults() throws IOException {
        var args = new String[]{"lin-sullivan","--input",file("data","id 1 1 2 1\n").toString(),"--out",root.resolve("fit").toString()};
        assertEquals(0,run(args));
        assertTrue(Files.readString(root.resolve("fit/WARNINGS.md")).contains("Independent studies assumed"));
        byte[] before = Files.readAllBytes(root.resolve("fit/results.tsv"));
        assertEquals(2,run(args));
        assertArrayEquals(before,Files.readAllBytes(root.resolve("fit/results.tsv")));
    }
    @Test void malformedOrHalfMissingRowDoesNotPublishEarlierEstimates() throws IOException {
        Path data = file("data","good 1 1 2 1\nbroken 1 1 NA 0.2\n");
        assertEquals(2, pool(data,file("r","1 0\n0 1\n"),"fail"));
        assertFalse(Files.exists(root.resolve("fail/results.tsv")));
        assertTrue(Files.readString(root.resolve("fail/WARNINGS.md")).contains("Line 2, study 2"));
    }
    @Test void rejectsIndefiniteEvenWhenBadMatrixIsNotUsedInFull() throws IOException {
        Path data = file("data","v NA NA 1 1 2 1\n");
        assertEquals(2, pool(data, file("bad","1 .9 .9\n.9 1 -.9\n.9 -.9 1\n"), "fail"));
        assertFalse(Files.exists(root.resolve("fail/results.tsv")));
    }
    @Test void missingMatrixSkipsWithActionableWarning() throws IOException {
        assertEquals(3, pool(file("data","v 1 1 1 1\n"),root.resolve("no-matrix"),"skip"));
        assertTrue(Files.readString(root.resolve("skip/WARNINGS.md")).contains("Restore"));
    }
    int overlap(String totals, String pairs, String out) throws IOException {
        return run("overlap-correlation","--studies",file(out+"n","study cases controls\n"+totals).toString(),
                "--overlap",file(out+"o","study1 study2 shared_cases shared_controls\n"+pairs).toString(),"--out",root.resolve(out).toString());
    }
    @Test void publishedSharedControlExampleMatchesOriginalMatrix() throws IOException {
        assertEquals(0,overlap("AD 3177 7277\nPD 5333 12298\n","PD AD 0 5571\n","fit"));
        var rows = Files.readAllLines(root.resolve("fit/correlation.tsv"));
        assertEquals(.178547759691942,Double.parseDouble(rows.get(0).split("\t")[1]),5e-16);
        assertEquals(rows.get(0).split("\t")[1],rows.get(1).split("\t")[0]);
        assertEquals("1\tAD\t3177\t7277",Files.readAllLines(root.resolve("fit/study-order.tsv")).get(1));
    }
    @Test void overlapRequiresExplicitValidCountsForEveryDistinctPair() throws IOException {
        String totals = "a 20 40\nb 40 80\nc 100 100\n";
        assertEquals(2,overlap(totals,"a b 0 10\n","missing"));
        assertEquals(2,overlap(totals,"a b 0 10\nb a 0 10\n","duplicate"));
        assertEquals(2,overlap(totals,"a b 21 0\n","excess"));
        assertEquals(0,overlap(totals,"a b 2 10\na c 0 0\nb c 0 0\n","complete"));
        assertEquals(9/Math.sqrt(7200),Double.parseDouble(Files.readAllLines(root.resolve("complete/correlation.tsv")).get(0).split("\t")[1]),1e-15);
    }
}
