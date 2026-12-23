/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class StudyAdcDuplicatesTest {
    @TempDir Path tmp;
    private static final String CON =
            "FID1\tID1\tFID2\tID2\tN\tN_IBS0\tN_IBS1\tN_IBS2\tConcord\tHomConc\tHetConc\n";
    private static final String MISS = " FID IID MISS_PHENO N_MISS N_GENO F_MISS\n";
    private static final String UDS = "NACCID\tNACCVNUM\tNACCAVST\tNPFORMVER\tBIRTHMO\tBIRTHYR\n";
    private static final String MDS = "NACCID\tNPFORMVER\tMDSBIRTHMO\tMDSBIRTHYR\n";
    private static final String PSAM = "#IID SEX\n";
    private static final String FIRST = "90_NACC101", SECOND = "10_NACC102";
    private static final String U1 = "NACC101\t2\t2\t1\t5\t1940\n";
    private static final String M2 = "NACC102\t1\t5\t1940\n";

    private static String pair(String a, String b) {
        return "0\t" + a + "\t0\t" + b + "\t9800\t0\t0\t9800\t1.00000\t1.00000\t1.00000\n";
    }

    private static String miss(String iid, int percent) {
        return "   0   " + iid + "   Y   " + (percent * 100) + " 10000   0.0" + percent + "\n";
    }

    private static String file(Path parent, String name, String data) throws IOException {
        Path path = parent.resolve(name);
        if (data != null) Files.writeString(path, data);
        return path.toString();
    }

    private Path run(int code, String mode, String input, String missing, String uds, String mds)
            throws IOException {
        Path root = Files.createTempDirectory(tmp, "adc-");
        Path out = root.resolve("results");
        var args = new ArrayList<>(List.of("adc-duplicates", "--source", mode,
                "--input", file(root, "source." + mode, input), "--out", out.toString()));
        if (mode.equals("con")) {
            args.addAll(List.of("--missing", file(root, "calls.imiss", missing),
                    "--uds", file(root, "uds.tsv", uds), "--mds", file(root, "mds.tsv", mds)));
        }
        var log = new ByteArrayOutputStream();
        try (var sink = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int actual = StudyStatsCli.run(args.toArray(String[]::new), sink, sink);
            assertEquals(code, actual, log.toString(StandardCharsets.UTF_8));
        }
        if (code != 0) {
            String label = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(StandardCharsets.UTF_8).contains(label));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(label));
            for (String name : List.of("review.tsv","script-01a.txt","script-01b.txt","renamed.psam"))
                assertFalse(Files.exists(out.resolve(name)), name);
        } else {
            assertTrue(Files.isRegularFile(out.resolve("review.tsv")));
            if (mode.equals("psam")) assertFalse(Files.exists(out.resolve("script-01a.txt")));
            else {
                assertFalse(Files.exists(out.resolve("script-01b.txt")));
                assertFalse(Files.exists(out.resolve("renamed.psam")));
            }
        }
        return out;
    }

    private Path one(int code, String missing, String uds, String mds) throws IOException {
        return run(code, "con", CON + pair(FIRST, SECOND), missing, uds, mds);
    }

    private Path psam(int code, String data) throws IOException {
        return run(code, "psam", data, null, null, null);
    }

    @Test void scriptOrderUsesThreeSeparateBlocksAndCounterintuitiveNoNpRule() throws Exception {
        // Both fields present, both missing, different birth month, and only the second present.
        String pairs = CON + pair(FIRST, SECOND) + pair("80_NACC103","20_NACC104")
                + pair("71_NACC105","11_NACC106") + pair("22_NACC107","30_NACC108");
        String missing = MISS + miss("22_NACC107",1) + miss("11_NACC106",1) + miss("71_NACC105",2)
                + miss("20_NACC104",2) + miss(FIRST,2) + miss(SECOND,1)
                + miss("30_NACC108",2) + miss("80_NACC103",1);
        String uds = UDS + U1 + "NACC103\t1\t1\t-4\t2\t1941\nNACC105\t1\t1\t1\t3\t1942\n"
                + "NACC107\t1\t1\t9999\t6\t1943\n";
        String mds = MDS + M2 + "NACC104\t999\t2\t1941\nNACC106\t1\t4\t1942\nNACC108\t-9\t6\t1943\n";
        Path out = run(0,"con",pairs,missing,uds,mds);
        assertEquals("0 11_NACC106\n0 71_NACC105\n0 90_NACC101\n0 80_NACC103\n0 22_NACC107\n",
                Files.readString(out.resolve("script-01a.txt")));
        String review = Files.readString(out.resolve("review.tsv"));
        for (String iid : List.of(FIRST, SECOND, "80_NACC103", "20_NACC104", "11_NACC106", "30_NACC108"))
            assertTrue(review.contains(iid), iid);
        assertTrue(Files.size(out.resolve("WARNINGS.md")) > 0);
    }

    @Test void missingSentinelsExcludeMinusNineAndOverrideCallRate() throws Exception {
        // A nonmissing NPFORMVER takes priority even on the higher-missingness row.
        String missing = MISS + miss(FIRST,1) + miss(SECOND,2);
        Path negative = one(0, missing, UDS + "NACC101\t2\t2\t-9\t5\t1940\n", MDS + M2);
        assertEquals("0 10_NACC102\n", Files.readString(negative.resolve("script-01a.txt")));
        for (String sentinel : List.of("-4","999","9999","888")) {
            String a = "NACC101\t2\t2\t" + sentinel + "\t5\t1940\n";
            Path out = one(0, missing, UDS + a, MDS + "NACC102\t-9\t5\t1940\n");
            assertEquals("0 90_NACC101\n", Files.readString(out.resolve("script-01a.txt")), sentinel);
            Path both = one(0, missing, UDS + a, MDS + "NACC102\t888\t5\t1940\n");
            assertEquals("0 90_NACC101\n", Files.readString(both.resolve("script-01a.txt")), sentinel);
        }
    }

    @Test void eligibleVisitOnlyAndEqualRatesUseAsciiIidOrder() throws Exception {
        String visits = "NACC101\t1\t2\t-4\t2\t1939\n" + U1 + "NACC101\t3\t2\t1\t6\t1941\n";
        Path out = one(0, MISS + miss(FIRST,1) + miss(SECOND,1), UDS + visits, MDS + M2);
        assertEquals("0 90_NACC101\n", Files.readString(out.resolve("script-01a.txt")));
        // "10" precedes "2" as text, even though 2 is the smaller numeric prefix.
        Path lexical = run(0, "con", CON + pair("2_NACC101",SECOND),
                MISS + miss("2_NACC101",1) + miss(SECOND,1), UDS + U1, MDS + M2);
        assertEquals("0 2_NACC101\n", Files.readString(lexical.resolve("script-01a.txt")));
        String uds = UDS.strip() + "\tNPSEX\tHISPANIC\tRACE\n" + U1.strip() + "\t1\t0\t1\n";
        String mds = MDS.strip() + "\tNPSEX\tMDSHISPANIC\tMDSRACE\n" + M2.strip() + "\t2\t1\t2\n";
        Path extras = one(0, MISS + miss(SECOND,1) + miss(FIRST,1), uds, mds);
        assertEquals("0 90_NACC101\n", Files.readString(extras.resolve("script-01a.txt")));
    }

    @Test void absentBirthDataDoesNotMakeAMatchEvenIfBothAreAbsent() throws Exception {
        for (String mds : List.of("NACC102\t1\t999\t1940\n","NACC102\t1\t5\t9999\n",
                "NACC102\t1\t5\t1941\n")) {
            Path out = one(0, MISS + miss(FIRST,2) + miss(SECOND,1), UDS + U1, MDS + mds);
            assertEquals("0 10_NACC102\n0 90_NACC101\n", Files.readString(out.resolve("script-01a.txt")));
        }
        Path identical = one(0, MISS + miss(FIRST,2) + miss(SECOND,1),
                UDS + "NACC101\t2\t2\t1\t888\t1940\n", MDS + "NACC102\t1\t888\t1940\n");
        assertEquals("0 10_NACC102\n0 90_NACC101\n", Files.readString(identical.resolve("script-01a.txt")));
    }

    @Test void missingOrAmbiguousRowsRejectTheWholeJoin() throws Exception {
        String missing = MISS + miss(FIRST,2) + miss(SECOND,1);
        one(2, missing, UDS + "NACC101\t1\t2\t1\t5\t1940\n", MDS + M2);
        one(2, missing, UDS + U1 + U1, MDS + M2);
        one(2, missing, UDS + U1, MDS + M2 + M2);
        one(2, missing, UDS + U1, MDS + M2 + "NACC101\t1\t5\t1940\n");
        one(2, MISS + miss(FIRST,1), UDS + U1, MDS + M2);
        one(2, missing + miss(SECOND,1), UDS + U1, MDS + M2);
    }

    @Test void nonzeroFamilyAndInvalidConcordanceCountsFail() throws Exception {
        String pairs = CON + pair(FIRST,SECOND);
        String missing = MISS + miss(FIRST,1) + miss(SECOND,2);
        for (String malformed : List.of(pairs.replace("0\t90_", "5\t90_"),
                pairs.replace("0\t10_", "5\t10_"), pairs.replace("9800\t0\t0\t9800","9800\t1\t0\t9800")))
            run(2,"con",malformed,missing,UDS + U1,MDS + M2);
        one(2, missing.replace("0   10_", "5   10_"), UDS + U1, MDS + M2);
    }

    @Test void missingCodesCannotServeAsVisitKeysEvenWhenPresentOnBothSides() throws Exception {
        for (String sentinel : List.of("-4", "999", "888", "9999")) {
            String bad = "01_" + sentinel;
            Path out = run(2, "con", CON + pair(bad,SECOND), MISS + miss(bad,1) + miss(SECOND,2),
                    UDS + U1.replace("NACC101", sentinel), MDS + M2);
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NACCID is an 01a missing code"));
        }
    }

    @Test void unavailableInputsAreSkipped() throws Exception {
        one(3, null, UDS + U1, MDS + M2);
        one(3, MISS + miss(FIRST,1) + miss(SECOND,2), null, MDS + M2);
        psam(3, null);
    }

    @Test void uniqueAgreedNamesYieldSpaceDelimitedRenamedPsamOnly() throws Exception {
        Path out = psam(0, PSAM + "003_NACC101 1\nNACC102 2\n1_NACC103 1\n");
        assertEquals("#FID IID SEX\n0 NACC101 1\n0 NACC102 2\n0 NACC103 1\n",
                Files.readString(out.resolve("renamed.psam")));
        assertFalse(Files.exists(out.resolve("script-01b.txt")));
        Path extra = psam(0, "#IID\tPHENO\tSEX\n02_NACC103\t7\t2\n");
        assertEquals("#FID IID SEX PHENO\n0 NACC103 2 7\n", Files.readString(extra.resolve("renamed.psam")));
    }

    @Test void duplicateListUsesLaterOriginalIidsAndSexInSourceOrder() throws Exception {
        Path out = psam(0, PSAM + "90_NACC102 2\n30_NACC101 1\n21_NACC102 1\n01_NACC101 2\n10_NACC102 2\n");
        assertEquals("21_NACC102 1\n01_NACC101 2\n10_NACC102 2\n", Files.readString(out.resolve("script-01b.txt")));
        assertFalse(Files.exists(out.resolve("renamed.psam")));
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        for (String term : List.of("IID SEX", "--remove", "--make-bed", "renamed.psam"))
            assertTrue(warnings.contains(term), term);
        assertEquals(6,Files.readAllLines(out.resolve("review.tsv")).size());
    }

    @Test void mismatchOrCollisionAtLastUnderscoreWithholdsRenaming() throws Exception {
        Path out = psam(0, PSAM + "12_NACC101_extra 2\n34_NACC102_extra 1\ncode56_NACC103 1\n");
        assertFalse(Files.exists(out.resolve("renamed.psam")));
        assertFalse(Files.exists(out.resolve("script-01b.txt")));
        String review = Files.readString(out.resolve("review.tsv"));
        assertTrue(review.contains("\tNACC101\textra\t"));
        assertTrue(review.contains("\tcodeNACC103\tNACC103\t"));
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("01b and 01c disagree"));
        assertTrue(warnings.contains("01c name collisions"));
    }

    @Test void missingSexProducesOneTrailingSeparatorOnlyInThe01bDiagnostic() throws Exception {
        Path out = psam(0, PSAM + "1_NACC101 2\n2_NACC101 NA\n3_NACC101 1\n");
        assertEquals("2_NACC101 \n3_NACC101 1\n", Files.readString(out.resolve("script-01b.txt")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("blank SEX"));
        assertTrue(Files.readString(out.resolve("review.tsv")).contains("2_NACC101\tNA\t"));
        assertFalse(Files.exists(out.resolve("renamed.psam")));
    }

    @Test void repeatedPairsKeepRepeatedScriptRowsWithoutResolvingAnIdentity() throws Exception {
        Path out = run(0,"con",CON + pair(FIRST,SECOND) + pair(SECOND,FIRST),
                MISS + miss(FIRST,2) + miss(SECOND,1), (UDS + U1).replace('\t',','), (MDS + M2).replace('\t',','));
        assertEquals("0 90_NACC101\n0 90_NACC101\n", Files.readString(out.resolve("script-01a.txt")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Repeated IID"));
    }

    @Test void roundedRatesMustBeConsistentWithCounts() throws Exception {
        String valid = MISS + "0 " + FIRST + " Y 61 7993 0.007632\n" + miss(SECOND,1);
        one(0, valid, UDS + U1, MDS + M2);
        one(2, valid.replace("0.007632","0.0078"), UDS + U1, MDS + M2);
        one(2, valid.replace("0.007632","NaN"), UDS + U1, MDS + M2);
        run(2,"con",CON,valid,UDS + U1,MDS + M2);
    }

    @Test void malformedPsamCannotPublishAPartialResult() throws Exception {
        for (String data : List.of("#FID IID SEX\n0 12_NACC101 2\n", "#IID X\n12_NACC101 2\n",
                PSAM + "10_NACC101 2\n10_NACC101 1\n", PSAM + "10_NACC101 2\n20_NACC102\n"))
            psam(2, data);
    }
}
