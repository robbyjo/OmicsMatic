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

class StudyKingCohortsTest {
    @TempDir Path tmp;
    private static final String ROSTER = "FID\tIID\tGROUP\n"
            + "A\t001\tROSMAP\nB\t001\tNACC\nA\t1\tROSMAP\nb\t001\tNACC\nD\t4\tROSMAP\n";
    private static final String PAIRS = "FID1\tID1\tFID2\tID2";
    private static final String KIN = PAIRS + "\tKinship\n";
    private static final String REVIEW = PAIRS + "\tDECISION\n";
    private static final String CON = PAIRS + "\tN\tN_IBS0\tN_IBS1\tN_IBS2\tConcord\tHomConc\tHetConc\n";
    private static final String MATCH = "A\t001\tB\t001\t";
    private static final String REVERSE = "B\t001\tA\t001\t";
    private static final String OTHER = "A\t1\tb\t001\t";
    private static final String IDENTICAL = "8145\t0\t0\t8145\t1.00000\t1.00000\t1.00000\n";

    private Path run(int code, String source, String input, String roster, String prefer,
                     String review) throws IOException {
        Path dir = Files.createTempDirectory(tmp, "case-");
        Path report = dir.resolve("input." + source), out = dir.resolve("report");
        if (input != null) Files.writeString(report, input);
        Path members = Files.writeString(dir.resolve("roster.tsv"), roster);
        var args = new ArrayList<>(List.of("king-cohorts", "--source", source, "--input", report.toString(),
                "--roster", members.toString(), "--prefer-group", prefer, "--out", out.toString()));
        if (review != null) {
            args.add("--review");
            args.add(Files.writeString(dir.resolve("decisions.tsv"), review).toString());
        }
        var log = new ByteArrayOutputStream();
        try (var sink = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int actual = StudyStatsCli.run(args.toArray(String[]::new), sink, sink);
            assertEquals(code, actual, log.toString(StandardCharsets.UTF_8));
        }
        if (code != 0) {
            String status = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(StandardCharsets.UTF_8).contains(status));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(status));
            for (String file : List.of("keep.tsv", "remove.tsv", "review.tsv", "second-ids.txt"))
                assertFalse(Files.exists(out.resolve(file)), file);
        } else {
            if (review == null) {
                assertFalse(Files.exists(out.resolve("keep.tsv")));
                assertFalse(Files.exists(out.resolve("remove.tsv")));
            }
            if (source.equals("con")) assertFalse(Files.exists(out.resolve("second-ids.txt")));
        }
        return out;
    }

    private Path kin(int code, String input, String review) throws IOException {
        return run(code, "kin0", input, ROSTER, "NACC", review);
    }

    @Test void previewPreservesSecondColumnOrderAndMultiplicityWhileReviewUsesUnorderedPairs() throws Exception {
        Path out = kin(0, KIN + MATCH + "0.5\nA\t1\tB\t001\t0.2\n" + REVERSE + "0.5\n", null);
        assertEquals(List.of("B 001", "B 001", "A 001"), Files.readAllLines(out.resolve("second-ids.txt")));
        var rows = Files.readAllLines(out.resolve("review.tsv"));
        assertEquals(REVIEW.strip(), rows.get(0));
        assertEquals(3, rows.size());
        assertTrue(rows.subList(1,3).stream().allMatch(row -> row.endsWith("\tpending")));
        kin(3, KIN + MATCH + "0.5\nA\t1\tB\t001\t0.2\n" + REVERSE + "0.5\n",
                Files.readString(out.resolve("review.tsv")));
    }

    @Test void confirmedOverlapPrefersCohortRegardlessOfReportAndReviewOrder() throws Exception {
        Path out = kin(0, KIN + MATCH + "0.5\n" + OTHER + "0.5\n",
                REVIEW + "b\t001\tA\t1\tdistinct\n" + REVERSE + "same-person\n");
        assertEquals(List.of("FID\tIID","B\t001","A\t1","b\t001","D\t4"), Files.readAllLines(out.resolve("keep.tsv")));
        assertEquals(List.of("FID\tIID","A\t001"), Files.readAllLines(out.resolve("remove.tsv")));
        assertEquals(List.of("B 001","b 001"), Files.readAllLines(out.resolve("second-ids.txt")));
        Path other = run(0, "kin0", KIN + REVERSE + "0.5\n", ROSTER, "ROSMAP", REVIEW + MATCH + "same-person\n");
        assertEquals(List.of("FID\tIID","B\t001"), Files.readAllLines(other.resolve("remove.tsv")));
    }

    @Test void explicitKeepRefersToReviewDirectionAndPreservesRosterOrder() throws Exception {
        Path out = kin(0, KIN + OTHER + "0.31\n" + MATCH + "0.34\n",
                REVIEW + REVERSE + "keep-second\nb\t001\tA\t1\tkeep-first\n");
        assertEquals(List.of("FID\tIID","A\t001","b\t001","D\t4"), Files.readAllLines(out.resolve("keep.tsv")));
        assertEquals(List.of("FID\tIID","B\t001","A\t1"), Files.readAllLines(out.resolve("remove.tsv")));
    }

    @Test void concordanceAloneDoesNotDeclareSharedIdentity() throws Exception {
        Path out = run(0,"con",CON + MATCH + IDENTICAL,ROSTER,"NACC",null);
        assertEquals(2, Files.readAllLines(out.resolve("review.tsv")).size());
        assertTrue(Files.readString(out.resolve("review.tsv")).contains("\tpending"));
        Path distinct = run(0,"con",CON + MATCH + IDENTICAL,ROSTER,"NACC",REVIEW + REVERSE + "distinct\n");
        assertEquals(List.of("FID\tIID"), Files.readAllLines(distinct.resolve("remove.tsv")));
        assertEquals(6, Files.readAllLines(distinct.resolve("keep.tsv")).size());
        Path confirmed = run(0,"con",CON + MATCH + IDENTICAL,ROSTER,"NACC",REVIEW + REVERSE + "same-person\n");
        assertEquals(List.of("FID\tIID","A\t001"), Files.readAllLines(confirmed.resolve("remove.tsv")));
    }

    @Test void rejectsImpossibleIncompleteOrNonintegerConcordanceCounts() throws Exception {
        for (String counts : List.of("8144\t0\t0\t8145","8145\t-1\t1\t8145","8145\t0\t0\t8145.0"))
            run(2,"con",CON + MATCH + counts + "\t1\t1\t1\n",ROSTER,"NACC",null);
        run(2,"con",KIN + MATCH + "0.5\n",ROSTER,"NACC",null);
    }

    @Test void selfUnknownDuplicateAndAmbiguousCohortLabelsFail() throws Exception {
        kin(2, KIN + "A\t001\tA\t001\t0.5\n", null);
        kin(2, KIN + "a\t001\tB\t001\t0.5\n", null);
        String report = KIN + MATCH + "0.5\n";
        for (String roster : List.of(ROSTER + "B\t001\tNACC\n", ROSTER + "E\t5\tOTHER\n",
                ROSTER.replace("D\t4\tROSMAP","D\t4\t")))
            run(2,"kin0",report,roster,"NACC",null);
        run(2,"kin0",report,ROSTER,"nacc",null);
    }

    @Test void requiresExactlyOneRecognizedDecisionForEachPair() throws Exception {
        String report = KIN + MATCH + "0.5\n";
        for (String review : List.of(REVIEW, REVIEW + OTHER + "distinct\n", REVIEW + MATCH + "drop-both\n",
                REVIEW + MATCH + "distinct\n" + REVERSE + "same-person\n",
                REVIEW + MATCH + "distinct\n" + OTHER + "keep-first\n"))
            kin(2, report, review);
        kin(2, KIN + "A\t001\tA\t1\t0.5\n", REVIEW + "A\t001\tA\t1\tsame-person\n");
    }

    @Test void conflictsRejectEntirePartitionAndPendingSkipsEvenWithDecidedRows() throws Exception {
        String second = "B\t001\tA\t1\t";
        String report = KIN + MATCH + "0.5\n" + second + "0.3\n";
        kin(2, report, REVIEW + MATCH + "same-person\n" + second + "keep-second\n");
        kin(3, report, REVIEW + MATCH + "keep-first\n" + second + "pending\n");
    }

    @Test void headerOnlyReportAndAbsentFileHaveDifferentOutcomes() throws Exception {
        Path out = kin(0, KIN, null);
        assertEquals(List.of(REVIEW.strip()), Files.readAllLines(out.resolve("review.tsv")));
        assertEquals(0L, Files.size(out.resolve("second-ids.txt")));
        kin(3, null, null);
    }

    @Test void segmentEvidenceNeverPassesAsKin0OrAsProofOfIdentity() throws Exception {
        String report = PAIRS + "\tIBD1Seg\tIBD2Seg\tPropIBD\tInfType\n" + MATCH + "0\t1\t1\tDup/MZ\n";
        Path preview = run(0,"seg",report,ROSTER,"NACC",null);
        assertFalse(Files.exists(preview.resolve("second-ids.txt")));
        run(2,"seg",report.replace("0\t1\t1\t","0\t1\t0.2\t"),ROSTER,"NACC",null);
        kin(2, report,null);
        kin(2, CON + MATCH + IDENTICAL,null);
        run(2,"con",CON + MATCH + IDENTICAL.replaceFirst("1\\.00000", "0.50000"),ROSTER,"NACC",null);
        Path kept = run(0,"seg",report,ROSTER,"NACC",REVIEW + REVERSE + "distinct\n");
        assertEquals(6, Files.readAllLines(kept.resolve("keep.tsv")).size());
    }

    @Test void rejectsMultipleIdentitiesAndPreservesStrings() throws Exception {
        String extra = "A\t001\tb\t001\t";
        kin(2,KIN + MATCH + "0.5\n" + extra + "0.5\n",
                REVIEW + MATCH + "same-person\n" + extra + "same-person\n");
        kin(2, KIN + "A\t001 \tB\t001\t0.5\n",null);
        kin(2, "A\t001\tB\t001\t0.5\n",null);
        Path empty = kin(0,KIN,REVIEW);
        assertEquals(6,Files.readAllLines(empty.resolve("keep.tsv")).size());
        assertEquals(1,Files.readAllLines(empty.resolve("remove.tsv")).size());
    }
}
