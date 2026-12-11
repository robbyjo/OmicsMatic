/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BionanoSmapReviewTest {
    @TempDir Path dir;
    private static final String HEADER = "#h SmapEntryID\tRefcontigID1\tRefcontigID2\tRefStartPos\tRefEndPos\tConfidence\tType\tLinkID\tSVfreq";
    private static final String CONTROL = "Present_in_%_of_BNG_control_samples";

    private int run(String... args) {
        try (var log = new PrintStream(new ByteArrayOutputStream())) { return BionanoSmapReview.run(args, log, log); }
    }

    @Test void dispositionsSeparateControlPrevalenceMaskConfidenceAndHumanAdjudication() throws Exception {
        Path smap = Files.writeString(dir.resolve("calls.smap"), HEADER + "\t" + CONTROL + "\n"
                + "1\t1\t1\t10.5\t20\t0.9\tdeletion\t-1\t0.1\t0.9\n"
                + "2\t1\t1\t35\t45\t-1\tduplication\t-1\t0.4\t0\n"
                + "3\t1\t1\t60\t70\t0.7\tinversion\t5\t0.8\t0.2\n"
                + "4\t1\t1\t99\t100\t1\tinsertion\t-1\t0.001\t1\n"
                + "5\t1\t-1\t60\t-1\t0.9\tinversion_partial\t3\t0.3\t0\n"
                + "6\t1\t1\t12\t19\t0.5\ttranslocation_intrachr\t-1\t0.3\t0\n"
                + "7\t1\t2\t30\t71\t0.99\ttranslocation_interchr\t-1\t0.01\t0\n"
                + "8\t1\t1\t12\t19\t0.5\ttrans_intrachr_common\t-1\t0.3\t0\n");
        Path bed = Files.writeString(dir.resolve("mask.bed"), "chr1\t14\t15\n");
        Path key = Files.writeString(dir.resolve("key.tsv"), "ref_id\tbed_contig\n1\tchr1\n2\tchr2\n");
        Path evidence = Files.writeString(dir.resolve("review.tsv"), "SmapEntryID\tsmap_sha256\tevent_class\tmanual_decision\tmanual_note\n"
                + "6\t" + FollowupSupport.hash(smap) + "\tintrachromosomal_fusion\tretain\tReviewer inspected the alignment\n"
                + "8\t" + FollowupSupport.hash(smap) + "\tintrachromosomal_translocation\tpending\t\n");
        String[] args = {"--input",smap.toString(),"--out",dir.resolve("full").toString(),"--profile","p225",
                "--reference-build","GRCh38","--mask-bed",bed.toString(),"--mask-mode","span","--position-origin","zero",
                "--contig-key",key.toString(),"--evidence",evidence.toString()};
        assertEquals(0, run(args));
        List<String> lines = Files.readAllLines(dir.resolve("full/results/calls.tsv"));
        assertEquals(9, lines.size());
        assertTrue(lines.get(1).contains("BELOW_1_PERCENT\tOVERLAP\tEXCLUDE"));
        assertTrue(lines.get(2).contains("UNSCORED_DUPLICATION\t0.0\tBELOW_1_PERCENT\tCLEAR\tQUEUE_FOR_MANUAL_REVIEW"));
        assertTrue(lines.get(3).contains("BOUNDARY_REVIEW\t0.2\tBELOW_1_PERCENT\tCLEAR\tUNRESOLVED"));
        assertTrue(lines.get(4).contains("AT_LEAST_1_PERCENT\tCLEAR\tEXCLUDE"));
        assertTrue(lines.get(5).contains("INCOMPLETE_BREAKPOINTS\tLINKED_DETAIL"));
        assertTrue(lines.get(6).endsWith("intrachromosomal_fusion\t0.3\tABOVE\t0.0\tBELOW_1_PERCENT\tCLEAR\tQUEUE_FOR_MANUAL_REVIEW\tretain\tReviewer inspected the alignment"));
        assertTrue(lines.get(7).contains("UNSPECIFIED\t0.0\tBELOW_1_PERCENT\tCLEAR\tUNRESOLVED"));
        assertTrue(lines.get(8).contains("intrachromosomal_translocation\t0.65\tBELOW\t0.0\tBELOW_1_PERCENT\tCLEAR\tEXCLUDE"));
    }

    @Test void percentAnnotationIsNeverSubstitutedWithSampleFrequency() throws Exception {
        Path smap = Files.writeString(dir.resolve("raw.smap"), HEADER + "\n1\t1\t1\t2\t2.5\t-1\tdeletion\t-1\t0.0001\n");
        Path dest = dir.resolve("partial");
        assertEquals(3, run("--input",smap.toString(),"--out",dest.toString(),"--profile","p225","--reference-build","GRCh38"));
        assertTrue(Files.readAllLines(dest.resolve("results/calls.tsv")).get(1).contains("indel\t0.0\tMISSING\tNA\tMISSING\tNOT_SUPPLIED\tUNRESOLVED"));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("SKIP3"));
        assertEquals(0, run("--input",smap.toString(),"--out",dir.resolve("inventory").toString()));
        assertEquals(3, run("--input",dir.resolve("absent").toString(),"--out",dir.resolve("missing").toString()));
        assertFalse(Files.exists(dir.resolve("missing/results")));
    }

    @Test void emitsTheOriginalSmapStructureOnlyForPopulationFrequencyZero() throws Exception {
        String head = "# SMAP File Version:\t0.9\n" + HEADER + "\t" + CONTROL + "\n#f original-format\n";
        String zero = "1\t1\t1\t10.5\t20\t0.9\tdeletion\t-1\t0.8\t0\n";
        String rare = "2\t1\t1\t32\t45\t-1\tduplication\t-1\t0.0\t0.001\n";
        String supporting = "3\t1\t-1\t45\t-1\t0.8\tinversion_partial\t5\t0.2\t-1.0\n";
        Path raw = Files.writeString(dir.resolve("input.smap"), head + rare + zero + supporting);
        assertEquals(0, run("--profile","absent-controls","--input",raw.toString(),"--out",dir.resolve("selected").toString()));
        assertEquals(head + zero, Files.readString(dir.resolve("selected/results/selected.smap")));
        assertTrue(Files.readString(dir.resolve("selected/results/calls.tsv")).contains("MISSING\tNOT_SUPPLIED\tLINKED_DETAIL"));
        Files.writeString(raw, head + zero + rare.replace("0.001", "NA"));
        assertEquals(3, run("--profile","absent-controls","--input",raw.toString(),"--out",dir.resolve("partial-freq").toString()));
        assertFalse(Files.exists(dir.resolve("partial-freq/results/selected.smap")));
        assertTrue(Files.readString(dir.resolve("partial-freq/results/calls.tsv")).contains("UNRESOLVED"));
    }

    @Test void refusesMismatchedGenomeEvidenceAndDuplicateIds() throws Exception {
        String row = "1\t1\t1\t4\t9\t1\tdeletion\t-1\t0\n";
        Path smap = Files.writeString(dir.resolve("legacy.smap"), "# $ RefAligner -ref /human/hg19_DLE.cmap\n" + HEADER + "\n" + row);
        assertEquals(2, run("--input",smap.toString(),"--out",dir.resolve("badbuild").toString(),"--profile","p225","--reference-build","GRCh38"));
        assertFalse(Files.exists(dir.resolve("badbuild/results")));
        Path evidence = Files.writeString(dir.resolve("bad.tsv"), "smap_sha256\tSmapEntryID\n" + "0".repeat(64) + "\t1\n");
        assertEquals(2, run("--input",smap.toString(),"--out",dir.resolve("badhash").toString(),"--evidence",evidence.toString()));
        Path repeated = Files.writeString(dir.resolve("duplicate.smap"), HEADER + "\n" + row + row);
        assertEquals(2, run("--input",repeated.toString(),"--out",dir.resolve("dupe").toString()));
        assertFalse(Files.exists(dir.resolve("dupe/results")));
    }

    @Test void oneBasedFractionalCoordinatesObserveHalfOpenBedEdges() throws Exception {
        Path smap = Files.writeString(dir.resolve("s.smap"), HEADER + "\t" + CONTROL + "\n"
                + "1\t1\t1\t10.99\t10.99\t1\tinsertion\t-1\t0\t0\n"
                + "2\t1\t1\t11\t11\t1\tinsertion\t-1\t0\t0\n"
                + "3\t1\t1\t12\t12\t1\tinsertion\t-1\t0\t0\n");
        Path bed = Files.writeString(dir.resolve("mask.bed"), "1\t10\t11\n");
        assertEquals(0,run("--input",smap.toString(),"--out",dir.resolve("edges").toString(),"--profile","p225",
                "--reference-build","GRCh38","--mask-bed",bed.toString(),"--mask-mode","breakpoints","--position-origin","one"));
        var rows=Files.readAllLines(dir.resolve("edges/results/calls.tsv"));
        assertEquals(List.of("CLEAR","OVERLAP","CLEAR"), rows.subList(1,4).stream().map(s->Arrays.asList(s.split("\t",-1)).get(15)).toList());
    }
}
