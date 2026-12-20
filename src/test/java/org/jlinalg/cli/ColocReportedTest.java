/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class ColocReportedTest {
    @TempDir Path dir;
    private static final String HEADER="ID\tGROUP\tPP3\tPP4\n";

    private Path run(int expected,String format,String filename,String... extra) {
        Path dest=dir.resolve("result");
        var args=new ArrayList<>(List.of("reported","--format",format,"--summary",dir.resolve(filename).toString(),
                "--out",dest.toString(),"--no-config","--no-log"));
        args.addAll(List.of(extra));
        var bytes=new ByteArrayOutputStream();
        try (var log=new PrintStream(bytes)) {
            assertEquals(expected,ColocSignalsCli.run(args.toArray(String[]::new),log,log),bytes::toString);
        }
        if (expected==3) assertTrue(bytes.toString().contains("SKIP3"));
        if (expected==2) assertTrue(bytes.toString().contains("FAIL2"));
        return dest;
    }

    @Test void noAssumedDecisionAndNoInventedProbabilities() throws Exception {
        Files.writeString(dir.resolve("input"),HEADER+"x\tL\t.1\t.8\ny\tZ\t0\t0\nz\tL\t0.20\t0.05\n");
        var dest=run(0,"tsv","input");
        var data=Files.readAllLines(dest.resolve("reported.tsv"));
        assertEquals(4,data.size());
        assertEquals("x\tL\t.1\t.8\t0.9\t0\t0.8888888888888888888888888888888889\t8\tH4\tUNSCORED",data.get(1));
        assertEquals("y\tZ\t0\t0\t0\t0\tNA\tNA\tTIE\tUNSCORED",data.get(2));
        assertTrue(data.get(3).endsWith("\t0.2\t0.25\tH3\tUNSCORED"));
        assertEquals(List.of("L\t2\t1\t1\t0\t0\t0\t2","Z\t1\t0\t0\t1\t0\t0\t1"),
                Files.readAllLines(dest.resolve("groups.tsv")).subList(1,3));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("H0"));
        assertFalse(Files.exists(dest.resolve("tissues.tsv")));
        run(2,"tsv","input","--h4","0.3");
        assertEquals(data,Files.readAllLines(dest.resolve("reported.tsv")));
    }

    @Test void decisionsUseExactProductsEvenWhenRatiosDisplayAsTies() throws Exception {
        String rows="x\tA\t0.16\t0.8\ny\tB\t0.1601\t0.8005\n"+
                "z\tB\t0.1601\t0.80050000000000000000000000000000000001\n"+
                "w\tA\t0\t.9\nv\tA\t0\t0\n";
        try (var gz=new GZIPOutputStream(Files.newOutputStream(dir.resolve("input.gz")))) {
            gz.write((HEADER+rows).getBytes(StandardCharsets.UTF_8));
        }
        var dest=run(0,"tsv","input.gz","--h4",".8","--odds","5");
        var data=Files.readAllLines(dest.resolve("reported.tsv"));
        assertTrue(data.get(1).endsWith("\t5\tH4\tFAIL"));
        assertTrue(data.get(2).endsWith("\t5\tH4\tFAIL"));
        assertTrue(data.get(3).endsWith("\t5\tH4\tPASS"));
        assertTrue(data.get(4).endsWith("\t1\tInf\tH4\tPASS"));
        assertTrue(data.get(5).endsWith("\tNA\tNA\tTIE\tFAIL"));
        assertEquals("A\t3\t2\t0\t1\t1\t2\t0",Files.readAllLines(dest.resolve("groups.tsv")).get(1));
    }

    @Test void exactThresholdUsesUnconditionalH4() throws Exception {
        Files.writeString(dir.resolve("small"),HEADER+"a\tQ\t0.01\t.80\nb\tQ\t0.01\t.8001\n");
        var table=Files.readAllLines(run(0,"tsv","small","--h4","0.8").resolve("reported.tsv"));
        assertTrue(table.get(1).endsWith("\tFAIL"));
        assertTrue(table.get(2).endsWith("\tPASS"));
    }

    @ParameterizedTest
    @ValueSource(strings={"", "x\tA\t.1\tNA", "x\tA\t0.4\t0.6000000000000000001", "x\tQ\t1\t.00002",
            "x\tL\t0\t-1", "x\tL\t1.1\t0", "x\tL\tNaN\t.3", "x\tL\t1e999999\t0",
            "\tQ\t0\t0", "x\tQ\t.3", " x\tQ\t0\t0", "x\tA\t0\t0\textra",
            "x\tL\t.1\t.5\nx\tM\t.2\t.5","x\tNA\t0\t0","x\tB\t0\tInfinity"})
    void failOnUnusableOrAmbiguousPairs(String row) throws Exception {
        Files.writeString(dir.resolve("bad"),HEADER+row);
        var failed=run(2,"tsv","bad");
        assertTrue(Files.readString(failed.resolve("WARNINGS.md")).contains("FAIL2"));
        for (String name:List.of("reported.tsv","source.tsv","groups.tsv","work"))
            assertFalse(Files.exists(failed.resolve(name)));
    }

    @ParameterizedTest
    @ValueSource(strings={"--odds 1","--h4 0.8 --odds 0","--h4 1.1","--h4 NaN","--h4 -0.2","--h4 0.8 --odds -2"})
    void invalidOptions(String flags) throws Exception {
        Files.writeString(dir.resolve("in"),HEADER+"y\tZ\t.01\t.2\n");
        run(2,"tsv","in",flags.split(" "));
    }

    @Test void rejectChangedWorkbookBeforeParsing() throws Exception {
        Files.writeString(dir.resolve("file.xlsx"),"not a workbook");
        var failed=run(2,"r035","file.xlsx");
        assertTrue(Files.readString(failed.resolve("WARNINGS.md")).contains("41586_2025_8771"));
        assertFalse(Files.exists(failed.resolve("source.tsv")));
    }

    @Test void missingFileSkipped() throws Exception {
        var skipped=run(3,"r035","gone.xlsx");
        assertTrue(Files.readString(skipped.resolve("analysis-status.json")).contains("skipped"));
        assertFalse(Files.exists(skipped.resolve("reported.tsv")));
    }

    @Test void rejectIncorrectHeader() throws Exception {
        Files.writeString(dir.resolve("in"),"ID\tGROUP\tPP4\tPP3\nx\tA\t.5\t.3\n");
        run(2,"tsv","in");
    }
}
