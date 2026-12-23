/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class DecodeQcTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream log = new ByteArrayOutputStream();
    private final PrintStream stream = new PrintStream(log);
    private static final String GOOD = "X\t20.8\t.1\t.05\t.05\t.36\t.95\t30\t.1\t0\t0\t.25\t1000\t.3\t.02\t.009\t19\t20\t.99";
    private static final String REPORT = "X\tauto\twhole\tstats\tself\t.7\thaps\tchip\tY\tSNP";
    private static final String WGS = "## METRICS CLASS\tpicard.analysis.WgsMetrics\n"
            + "GENOME_TERRITORY\tPCT_15X\tPCT_EXC_ADAPTER\tPCT_EXC_DUPE\tPCT_EXC_OVERLAP\tPCT_EXC_TOTAL\tMEAN_COVERAGE\n";
    private static final String CHIP = "VARIANT_TYPE\tTRUTH_SAMPLE\tCALL_SAMPLE\tNON_REF_GENOTYPE_CONCORDANCE\n"
            + "INDEL\tY\tX\t?\nSNP\tY\tX\t.99\n";
    private static final String COUNTS = "SN\treads mapped:\t20\t# notes\nSN\treads properly paired:\t19\n";

    private void write(String name, String value) throws IOException {
        Files.writeString(dir.resolve(name), value);
    }

    private String read(String file) throws IOException {
        return Files.readString(dir.resolve("result").resolve(file)).replace("\r", "");
    }

    private int run(String option, String data) throws IOException {
        write("in", data);
        return SevenBridgesQcCli.run(new String[]{"decode", option, dir.resolve("in").toString(),
                "--out", dir.resolve("result").toString()}, stream, stream);
    }

    private void reports() throws IOException {
        write("auto", WGS + "99\t.95\t.05\t.1\t.05\t.36\t20.8\n\n## HISTOGRAM\tjava.lang.Integer\n1\t2\n");
        write("whole", WGS + "1000\t.7\t0\t.1\t0\t.25\t30\n");
        write("self", "#SEQ_ID\tRG\tCHIP_ID\tFREEMIX\nX\tALL\tNA\t.009\n");
        write("chip", CHIP);
        write("stats", COUNTS);
        write("haps", "SNP_PAIRS DOUBLE_ERROR_FRACTION PASS_FAIL\n50 2e-2 FAIL\n");
    }

    private void badReport(String data, int code) throws IOException {
        assertEquals(code, run("--reports", DecodeReports.HEADER + "\n" + data + "\n"));
        assertTrue(read("WARNINGS.md").contains(code == 3 ? "SKIP3" : "FAIL2"));
        assertFalse(Files.exists(dir.resolve("result/qaqc_metric.tsv")));
        assertFalse(Files.exists(dir.resolve("result/sources.tsv")));
    }

    @Test void independentDenominatorsAndInclusiveTies() throws IOException {
        assertEquals(0, run("--input", DecodeQc.INPUT + "\n" + GOOD));
        assertTrue(read("qaqc_metric.tsv").contains("X\t95\t26\tFemale\t36000\t2\t0.9\t95\t1\n"));
        assertTrue(read("decisions.tsv").contains("X\tPASS\t-\t-\tAVAILABLE\n"));
        assertTrue(read("WARNINGS.md").contains("NX"));
    }

    @Test void failOverridesReviewAndPreservesAllTriggers() throws IOException {
        String bad = GOOD.replace("20.8", "20").replace(".95", ".94").replace(".009", ".05")
                .replace("\t19\t", "\t18\t").replace(".99", ".98");
        assertEquals(0, run("--input", DecodeQc.INPUT + "\n" + bad));
        assertTrue(read("decisions.tsv").contains("FAIL\tFREEMIX,COVERAGE\tFREEMIX,PROPER_PAIRS,AUTO_15X,DISCORDANCE"));
        assertTrue(read("summary.tsv").contains("1\t0\t0\t1\t1\t0\t0\t0\t1\n"));
        assertTrue(log.toString().contains("DISCORDANCE TIE"));
    }

    @Test void noChipIsNeverConcordance() throws IOException {
        assertEquals(0, run("--input", DecodeQc.INPUT + "\n" + GOOD.replace(".99", "-").replace(".009", ".01")));
        assertTrue(read("decisions.tsv").contains("REVIEW\tFREEMIX\t-\tNO_CHIP"));
        assertTrue(read("qaqc_metric.tsv").endsWith("\t-1\n"));
        assertTrue(log.toString().contains("NO_CHIP"));
    }

    @Test void ratiosComparedBeforeDisplayRounding() throws IOException {
        assertEquals(0, run("--input", DecodeQc.INPUT + "\n" + GOOD.replace("20.8", "20.7" + "9".repeat(75))));
        assertTrue(read("decisions.tsv").contains("REVIEW\tCOVERAGE"));
    }

    @Test void lateInvalidExclusionsLeaveNoPartialResults() throws IOException {
        String bad = GOOD.replace("X", "private_sample").replace(".36", ".19");
        assertEquals(2, run("--input", DecodeQc.INPUT + "\n" + GOOD + "\n" + bad));
        assertTrue(read("WARNINGS.md").contains("Line 3"));
        assertFalse(log.toString().contains("private_sample"));
        assertFalse(Files.exists(dir.resolve("result/decisions.tsv")));
    }

    @Test void emptyHeaderOnly() throws IOException {
        assertEquals(0, run("--input", DecodeQc.INPUT + "\n"));
        assertTrue(log.toString().contains("NO_RESULT"));
    }

    @Test void verifyIdentifiersHistogramAndType() throws IOException {
        reports();
        assertEquals(0, run("--reports", DecodeReports.HEADER + "\n" + REPORT));
        assertTrue(read("qaqc_metric.tsv").contains("X\t95\t26\tMale\t36000\t2\t0.9\t95\t1\n"));
        assertEquals(8, read("sources.tsv").lines().count());
        assertTrue(log.toString().contains("read_haps flags"));
    }

    @Test void zeroPairsAndUnavailableChip() throws IOException {
        reports();
        write("haps", "SNP_PAIRS DOUBLE_ERROR_FRACTION PASS_FAIL\n0 0 FAIL\n");
        assertEquals(0, run("--reports", DecodeReports.HEADER + "\n" + REPORT.replace("chip\tY\tSNP", "-\t-\t-")));
        assertTrue(read("qaqc_metric.tsv").contains("\t-\t0.9\t95\t-1"));
        assertTrue(read("WARNINGS.md").contains("INCOMPLETE REPORT"));
    }

    @Test void unreadableReportSkipsWithoutPublishingSamplePath() throws IOException {
        reports();
        badReport(REPORT.replace("chip", "private_file"), 3);
        assertFalse(log.toString().contains("private_file"));
    }

    @Test void mismatchedSample() throws IOException {
        reports();
        badReport(REPORT.replace("Y", "Z"), 2);
    }

    @Test void unmeasuredConcordanceIsInvalid() throws IOException {
        reports();
        badReport(REPORT.replace("SNP", "INDEL"), 2);
    }

    @Test void duplicateCounters() throws IOException {
        reports();
        write("stats", COUNTS + COUNTS);
        badReport(REPORT, 2);
    }

    @Test void repeatedConcordance() throws IOException {
        reports();
        write("chip", CHIP + "SNP\tY\tX\t.8\n");
        badReport(REPORT, 2);
    }

    @Test void sameTerritoryFile() throws IOException {
        reports();
        badReport(REPORT.replace("whole", "auto"), 2);
    }

    @Test void wrongSelfSample() throws IOException {
        reports();
        write("self", "#SEQ_ID\tRG\tFREEMIX\nZ\tALL\t0\n");
        badReport(REPORT, 2);
    }
}
