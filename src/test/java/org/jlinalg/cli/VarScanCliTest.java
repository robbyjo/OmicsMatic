/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class VarScanCliTest {
    @TempDir Path temp;
    private static final String HEADER = "id ref_plus ref_minus alt_plus alt_minus other_plus other_minus "
            + "amplicons below15 nonsynonymous in_1000g common_dbsnp142 low_quality_region universal_with_controls noisy_sample\n";
    private static final String FLAGS = " 20 16 1 0 0 0 0 0\n";
    private static final String ROW = "v1 49 49 1 1 0 0" + FLAGS;
    private static final String RATES = "id alliance beataml\n";

    private void run(String text, int code) throws IOException {
        Path file = temp.resolve("input.tsv.gz");
        if (text != null) {
            try (var gzip = new GZIPOutputStream(Files.newOutputStream(file))) {
                gzip.write(text.replace(' ','\t').getBytes(java.nio.charset.StandardCharsets.UTF_8));
            }
        }
        var log = new ByteArrayOutputStream();
        String op = text != null && text.startsWith(RATES) ? "cohort" : "panel";
        try (var stream = new PrintStream(log)) {
            int result = VarScanCli.run(new String[]{op,"--input",file.toString(),"--out",temp.resolve("out").toString()},
                    stream,stream);
            assertEquals(code,result,log::toString);
        }
        assertEquals(code == 0,Files.isRegularFile(temp.resolve("out/" + op + ".tsv")));
        if (code != 0) {
            assertTrue(log.toString().contains(code == 3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(temp.resolve("out/summary.tsv")));
        }
    }

    private String read(String name) throws IOException {
        return Files.readString(temp.resolve("out").resolve(name)).replace("\r\n","\n");
    }

    private String[] line(int n) throws IOException {
        return read("panel.tsv").split("\n")[n].split("\t");
    }

    @Test void equalityIncluded() throws IOException {
        run(HEADER + ROW,0);
        assertEquals("0.02",line(1)[2]);
        assertEquals(99.0/398,Double.parseDouble(line(1)[4]),1e-12);
        assertEquals("untested",line(1)[7]);
        assertEquals("retained_for_review",line(1)[10]);
    }

    @Test void otherCountsAndCoverage() throws IOException {
        run(HEADER + ROW + "v2 49 49 1 1 0 1" + FLAGS,0);
        assertEquals(line(1)[4],line(2)[4]);
        assertEquals("101",line(2)[1]);
        assertEquals("vaf",line(2)[11]);
    }

    @Test void ampBoundary() throws IOException {
        run(HEADER + ROW.replace("20 16","20 17"),0);
        assertEquals("gene_not_evaluable",line(1)[10]);
    }

    @Test void directionAndStudyFiltersDiffer() throws IOException {
        run(HEADER + "v1 7 7 1 0 0 0" + FLAGS + "v2 14 0 1 0 0 0" + FLAGS,0);
        assertEquals("Pass",line(1)[8]);
        assertEquals("one_direction",line(1)[11]);
        assertEquals("retained_for_review",line(2)[10]);
    }

    @Test void excludesDepthBelow15() throws IOException {
        run(HEADER + "v1 6 6 1 1 0 0" + FLAGS,0);
        assertEquals("depth",line(1)[11]);
    }

    @Test void strandThresholdIsStrict() throws IOException {
        run(HEADER + "v1 40 40 1 9 0 0" + FLAGS + "v2 40 40 9 1 0 0" + FLAGS,0);
        assertEquals("untested",line(1)[7]);
        assertEquals("untested",line(2)[7]);
    }

    @Test void extremeDirectionSwitchesTail() throws IOException {
        run(HEADER + "v1 40 40 20 0 0 0" + FLAGS,0);
        assertEquals("left",line(1)[7]);
        assertEquals("Fail",line(1)[8]);
    }

    @Test void usesBalancedFallback() throws IOException {
        run(HEADER + "v1 0 0 0 19 0 0" + FLAGS,0);
        assertEquals("right",line(1)[7]);
        assertEquals("Fail",line(1)[8]);
    }

    @Test void baselineFloor() throws IOException {
        run(HEADER + "v1 500 479 10 10 0 0" + FLAGS + "v2 500 480 10 10 0 0" + FLAGS,0);
        assertEquals("0",line(1)[3]);
        assertEquals("1",line(2)[3]);
    }

    @Test void noSilentUnderflow() throws IOException {
        run(HEADER + "v1 0 0 1000 1000 0 0" + FLAGS,0);
        assertEquals("0.0",line(1)[4]);
        assertTrue(read("WARNINGS.md").contains("rounding"));
    }

    @Test void missingReview() throws IOException {
        run(HEADER + ROW.replace("16 1","16 NA"),0);
        assertEquals("incomplete",line(1)[10]);
        assertEquals("nonsynonymous",line(1)[12]);
        assertTrue(read("WARNINGS.md").contains("unresolved"));
    }

    @Test void independentExclusions() throws IOException {
        run(HEADER + "v1 49 49 1 1 0 0 10 1 0 1 1 1 1 1\n",0);
        assertEquals("synonymous,in_1000g,common_dbsnp142,low_quality_region,universal_with_controls,noisy_sample",
                line(1)[11]);
    }

    @Test void incompatibleRatesStayMissing() throws IOException {
        run(RATES + "a 0.32 0.25\nb 0.25 0.2136\nc 0 1\n",0);
        assertTrue(read("cohort.tsv").contains("a\t32\tNA\nb\t25\t69\nc\t0\t323\n"));
        assertTrue(read("WARNINGS.md").contains("denominator"));
    }

    @Test void duplicate() throws IOException { run(HEADER + ROW + ROW,2); }
    @Test void empty() throws IOException { run(HEADER,2); }
    @Test void missingFile() throws IOException { run(null,3); }

    @ParameterizedTest @ValueSource(strings={"-1","0.5","NA","3000001","1e3"})
    void badCount(String count) throws IOException { run(HEADER + ROW.replace("49",count),2); }

    @ParameterizedTest @ValueSource(strings={"20 21","0 0"})
    void impossibleCoverage(String counts) throws IOException { run(HEADER + ROW.replace("20 16",counts),2); }

    @ParameterizedTest @ValueSource(strings={"0.11111","2","1.01","NA","21%","-0.1"})
    void invalidRate(String rate) throws IOException { run(RATES + "a 0.32 " + rate + "\n",2); }
}
