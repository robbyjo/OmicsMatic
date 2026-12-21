/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class GatkHetsTest {
    @TempDir Path root;
    private static final String DICT = "@SQ\tSN:1\tLN:100\n@SQ\tSN:2\tLN:100\n@RG\tID:GATKCopyNumber\tSM:";
    private static final String PAIR = "1\t1\t16\t14\tA\tT\n1\t2\t15\t14\tC\tG\n2\t1\t25\t25\tG\tC\n";
    private static final String CASE = "1\t1\t0\t0\tA\tN\n1\t2\t25\t25\tC\tG\n2\t1\t40\t0\tG\tN\n";

    private String file(String id, String rows) throws Exception {
        return Files.writeString(root.resolve(id),DICT+id+"\n"+GatkCopyTable.COUNTS+"\n"+rows).toString();
    }

    private String ratios(String rows) throws Exception {
        return Files.writeString(root.resolve("ratios"),DICT+"T\n"+GatkCopyTable.RATIOS+"\n"+rows).toString();
    }

    private Path run(int expected,String... flags) throws Exception {
        Path dest=root.resolve("new");
        var args=new ArrayList<>(List.of("--method","genotype-hets","--out",dest.toString()));
        args.addAll(List.of(flags));
        var buf=new ByteArrayOutputStream();
        try (var log=new PrintStream(buf)) {
            assertEquals(expected,GatkToolsCli.run(args.toArray(String[]::new),log,log),buf.toString());
        }
        if (expected!=0) {
            assertTrue(buf.toString().contains(expected==3 ? "SKIP3" : "FAIL2"));
            if (Files.isDirectory(dest)) try (var paths=Files.list(dest)) {
                assertFalse(paths.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return dest;
    }

    @Test void pairedSitesAreGenotypedInNormalAndCaseDepthZeroIsExplicit() throws Exception {
        Path d=run(0,"--tumor-counts",file("T",CASE),"--normal-counts",file("N",PAIR));
        String audit=Files.readString(d.resolve("site-review.tsv"));
        assertTrue(audit.contains("SELECTED_ZERO_DEPTH"));
        assertTrue(audit.contains("NORMAL_DEPTH"));
        assertTrue(audit.contains("1\t1\tA\tN\tT\t0\t30\tNA\t"));
        assertTrue(Files.readString(d.resolve("sample.hets.tsv")).endsWith("2\t1\t40\t0\tG\tN\n"));
        assertTrue(Files.readString(d.resolve("site-summary.tsv")).contains("3\t2\t2\t1\t2\t"));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("zero case depth"));
    }

    @Test void legacyPermitsSeparateCaseDepthFilter() throws Exception {
        Path d=run(0,"--tumor-counts",file("T",CASE),"--normal-counts",file("N",PAIR),
                "--gatk-version","4.1.9.0","--minimum-total-allele-count-case","40");
        assertTrue(Files.readString(d.resolve("site-summary.tsv")).contains("3\t1\t2\t0\t2\t"));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("Join counts by coordinate"));
    }

    @Test void currentVersionRejectsPositivePairedMinimum() throws Exception {
        run(2,"--tumor-counts",file("T",CASE),"--normal-counts",file("N",PAIR),
                "--minimum-total-allele-count-case","1");
    }

    @Test void closedTargetsAndDepthEqualityAcrossContigs() throws Exception {
        Path d=run(0,"--tumor-counts",file("T",PAIR),"--ratios",ratios("1\t1\t1\t0\n2\t1\t2\t0\n"),
                "--minimum-total-allele-count-case","30");
        String tab=Files.readString(d.resolve("site-review.tsv"));
        assertTrue(tab.contains("OUTSIDE_RATIOS"));
        assertTrue(Files.readString(d.resolve("site-summary.tsv")).contains("3\t2\tNA\t"));
        assertFalse(Files.exists(d.resolve("sample.hets.normal.tsv")));
    }

    @Test void strictThresholdAndSaturation() throws Exception {
        double score=GatkHets.logRatio(7,5,.05,false);
        assertTrue(Double.isFinite(score));
        assertEquals(Double.NEGATIVE_INFINITY,GatkHets.logRatio(500,500,.05,false));
        Path d=run(0,"--tumor-counts",file("T","1\t3\t7\t5\tA\tG\n"),
                "--genotyping-homozygous-log-ratio-threshold",Double.toString(score));
        assertTrue(Files.readString(d.resolve("site-review.tsv")).contains("NOT_HET"));
        assertTrue(Files.readString(d.resolve("site-summary.tsv")).contains("NO_RESULT"));
    }

    @Test void undefinedScoreIsNotAHet() throws Exception {
        Path d=run(0,"--tumor-counts",file("T","1\t3\t7\t5\tA\tG\n"),"--genotyping-base-error-rate","0.8");
        assertTrue(Files.readString(d.resolve("site-review.tsv")).contains("UNDEFINED_LOG_RATIO"));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("nonfinite"));
    }

    @Test void validatesTargetsEvenBeyondFinalCount() throws Exception {
        run(2,"--tumor-counts",file("T",CASE),"--ratios",ratios("2\t1\t2\t0\n2\t4\t5\t0\n2\t5\t6\t0\n"));
    }

    @ParameterizedTest
    @ValueSource(strings={"1\t1\t16\t14\tG\tT\n","1\t1\t16\t14\tA\tT\n",PAIR+"2\t3\t1\t1\tG\tA\n"})
    void rejectMismatchedSites(String normal) throws Exception {
        run(2,"--tumor-counts",file("T",CASE),"--normal-counts",file("N",normal));
    }

    @Test void noCopyRatioCallingOptions() throws Exception {
        run(2,"--tumor-counts",file("T",CASE),"--calling-z","3");
    }

    @Test void missingNormalSkips() throws Exception {
        run(3,"--tumor-counts",file("T",CASE),"--normal-counts",root.resolve("absent").toString());
    }

    @Test void originalAndNativeDisagreementStopsReview() throws Exception {
        Path t=Path.of(file("T",PAIR));
        Files.writeString(root.resolve("sample.hets.tsv"),DICT+"T\n"+GatkCopyTable.COUNTS+"\n"+CASE);
        assertThrows(IOException.class,()->GatkHets.select(Map.of(),root,t,null,null,
                new HashMap<>(),new ArrayList<>(),true));
    }
}
