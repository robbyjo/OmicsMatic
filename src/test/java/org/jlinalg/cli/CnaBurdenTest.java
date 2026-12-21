/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import static java.nio.charset.StandardCharsets.UTF_8;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class CnaBurdenTest {
    @TempDir Path root;
    private static final String COUNTS = "sample\tgroup\tcount\n";
    private static final String DETAILS = "sample\tevents\tcount\n";
    private static final String MANIFEST = "sample\tgroup\tpath\n";
    private String file(String content) throws Exception {
        return Files.writeString(Files.createTempFile(root,"input ",".tsv"),content).toString();
    }

    private Path run(int code, String... options) throws Exception {
        var dest = root.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("--method","cna-burden","--out",dest.toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes,true,UTF_8)) {
            assertEquals(code,GatkToolsCli.run(args.toArray(String[]::new),stream,stream),bytes.toString(UTF_8));
        }
        if (code!=0) {
            assertTrue(bytes.toString(UTF_8).contains(code==2 ? "FAIL2" : "SKIP3"),bytes.toString(UTF_8));
            assertFalse(Files.exists(dest.resolve("burden.tsv")));
            assertFalse(Files.exists(dest.resolve("comparisons.tsv")));
        } else assertTrue(Files.isRegularFile(dest.resolve("WARNINGS.md")));
        return dest;
    }

    @Test void countsEachSampleOnceAndKeepsRepeatedAndOverlappingEvents() throws Exception {
        String counts = file(COUNTS+"hidden1\tA\t4\nhidden2\tA\t0\nhidden3\tB\t5\n");
        String details = file(DETAILS+"hidden2\tcytogenetically normal\t0\n"
                +"hidden1\tchr 22: loss, -1 copy, chr 22: loss, -1 copy, chr X: CN-LOH, chr 2: gain, +1 copy\t4\n");
        var p = run(0,"--counts",counts,"--details",details,"--compare","true");
        assertTrue(Files.readString(p.resolve("burden.tsv")).contains(
                "cohort\tALL\t3\t9\t2\t1\t0.6666666666666666\t0\t4.0\t5\t2\t4\t1\t5"));
        assertTrue(Files.readString(p.resolve("classes.tsv")).contains("detail\tALL\tloss\t2\t1\t2"));
        assertTrue(Files.readString(p.resolve("chromosomes.tsv")).contains("detail\tALL\t22\tloss\t2\t1\t2"));
        for (String f : List.of("classes","chromosomes","comparisons","burden","distribution"))
            assertFalse(Files.readString(p.resolve(f+".tsv")).contains("hidden"));
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("Exploratory"));
    }

    @Test void countsAloneRetainUnannotatedEventsAndWideTotals() throws Exception {
        var p = run(0,"--counts",file(COUNTS+"a\tA\t2147483647\nb\tA\t2147483647\n"));
        var s = Files.readString(p.resolve("burden.tsv"));
        assertTrue(s.contains("cohort\tALL\t2\t4294967294\t2\t0"));
        assertFalse(s.contains("\ndetail\t"));
        assertFalse(Files.exists(p.resolve("comparisons.tsv")));
        assertEquals(1,Files.readAllLines(p.resolve("classes.tsv")).size());
    }

    @Test void refusesInvalidCountTables() throws Exception {
        for (String text : List.of("", "a\tA\t0\na\tB\t1\n","a\tB\t-1\n","a\tA\t2.5\n","a\tALL\t4\n",
                "a\t\t1\n","a\tA\tNA\n","a\tB\t2147483648\n"))
            run(2,"--counts",file(COUNTS+text));
    }

    @Test void incompleteOrContradictoryDetailsDoNotBecomeZeroes() throws Exception {
        String counts = file(COUNTS+"a\tA\t1\n");
        String valid = "a\tchr 1: CN-LOH\t1\n";
        for (String text : List.of("", valid+valid, "a\tcytogenetically normal\t1\n","a\tchr 23: CN-LOH\t1\n",
                "a\tchr 1: loss, -2 copy\t1\n","b\tchr 1: CN-LOH\t1\n","a\tchr 1: CN-LOH\t0\n",
                "a\tcytogenetically normal\t0\n","a\tchr 1: CN-LOH, chr 3: CN-LOH\t1\n"))
            run(2,"--counts",counts,"--details",file(DETAILS+text));
    }

    @Test void skipsMissingButRejectsMalformedOrAmbiguousInputs() throws Exception {
        String absent = root.resolve("absent").toString();
        for (String flag : List.of("--workbook","--segments","--counts")) run(3,flag,absent);
        run(2,"--workbook",file("bad workbook"));
        run(2,"--counts",absent,"--workbook",absent);
        run(2,"--details",absent);
        run(2,"--counts",absent,"--gatk",absent);
        run(2,"--counts",absent,"--compare","maybe");
    }

    private String segment(String sample, int length, boolean baseline) throws Exception {
        return Path.of(file("@HD\tVN:1.5\n@SQ\tSN:chr1\tLN:"+length+"\n@RG\tID:g\tSM:"+sample
                +"\n"+GatkCopyTable.SEGMENTS+"\nchr1\t1\t10\t10\t1\nchr1\t11\t20\t10\t-1\n"
                +(baseline ? "chr1\t21\t30\t10\t0\nchr1\t31\t40\t10\t0\n" : ""))).getFileName().toString();
    }

    @Test void GATKSegmentsCountNonNeutralRegionsAndWarnOnFlatBaselines() throws Exception {
        var p = run(0,"--segments",file(MANIFEST+"x\tA\t"+segment("x",200,true)+"\ny\tB\t"+segment("y",200,true)+"\n"));
        assertTrue(Files.readString(p.resolve("burden.tsv")).contains("cohort\tALL\t2\t4\t2\t0"));
        assertTrue(Files.readString(p.resolve("chromosomes.tsv")).contains("detail\tALL\tchr1\tgain\t2\t2\t2"));
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("ZERO_SPREAD"));
    }

    @Test void refusesInconsistentSampleDictionaryAndMissingBaseline() throws Exception {
        String x = segment("x",200,true);
        run(2,"--segments",file(MANIFEST+"y\tA\t"+x+"\n"));
        run(2,"--segments",file(MANIFEST+"x\tA\t"+x+"\ny\tB\t"+segment("y",300,true)+"\n"));
        run(2,"--segments",file(MANIFEST+"x\tA\t"+x+"\ny\tB\t"+segment("y",200,false)+"\n"));
        run(3,"--segments",file(MANIFEST+"x\tA\tmissing.seg\n"));
    }
}
