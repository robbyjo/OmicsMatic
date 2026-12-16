/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ArchrSummitConsensusTest {
    @TempDir Path tmp;

    private Path write(String name, String content) throws IOException {
        return Files.writeString(tmp.resolve(name),content);
    }

    private void reference() throws IOException {
        // A single N at zero-based 70; locations 0--59 contain alternating G,C.
        String seq = "GC".repeat(30) + "A".repeat(10) + "N" + "A".repeat(29);
        write("genome.fa",">chr1\n" + seq + "\n");
        write("genome.fa.fai","chr1\t100\t6\t100\t101\n");
    }

    private static String summit(int s, String name, double value) {
        return "chr1\t" + s + "\t" + (s+1) + "\t" + name + "\t" + value + "\n";
    }

    private int run(String out, String... more) {
        var args = new ArrayList<>(List.of("archr","reproducible-peaks","--roster",tmp.resolve("roster.tsv").toString(),
                "--fasta",tmp.resolve("genome.fa").toString(),"--fai",tmp.resolve("genome.fa.fai").toString(),
                "--blacklist",Files.isRegularFile(tmp.resolve("mask.bed")) ? tmp.resolve("mask.bed").toString() : "none",
                "--build","test","--extend-summits","2","--out",tmp.resolve(out).toString()));
        args.addAll(List.of(more));
        var sink = new PrintStream(OutputStream.nullOutputStream());
        return JLinAlgCli.run(args.toArray(String[]::new),sink,sink);
    }

    private static final String HEADER = "group\treplicate\tcells\tsummits\n";

    @Test void normalizedReplicateSupportAndBetweenGroupMerge() throws IOException {
        reference();
        write("a",summit(10,"a1",20) + summit(13,"weak",1) + summit(30,"a2",10));
        write("b",summit(11,"b1",30) + summit(30,"b2",20) + summit(48,"b3",10));
        write("q",summit(12,"c",1) + summit(53,"d",2));
        write("roster.tsv",HEADER+"A\tR1\t10\ta\nA\tR2\t10\tb\nB\tR1\t10\tq\n");
        assertEquals(0,run("out"));
        var result = Files.readAllLines(tmp.resolve("out/union.bed"));
        assertEquals(List.of("chr1\t8\t13","chr1\t28\t33","chr1\t51\t56"),result);
        var groups = Files.readString(tmp.resolve("out/groups.tsv"));
        assertTrue(groups.contains("a1\t20.0\t1.0\t1.0\t2\t1.0"));
        assertTrue(groups.contains("b2\t20.0\t0.667\t0.5\t2\t1.0"));
        assertTrue(groups.contains("d\t2.0\t1.0\t1.0\tNA\t1.0"));
    }

    @Test void centerBlacklistBeforeWindowBoundsAndReferenceNAfterRanking() throws IOException {
        reference();
        write("mask.bed","chr1\t19\t21\nchr1\t20\t22\n");
        write("in",summit(0,"edge",9)+summit(20,"masked",8)+summit(23,"window-overlaps-mask",7)
                +summit(71,"n",6)+summit(43,"ok",5)+"chrM\t0\t1\tm\t4\n");
        write("roster.tsv",HEADER+"z\tr\t1\tin\n");
        assertEquals(0,run("out","--peaks-per-cell","1"));
        assertEquals(List.of("chr1\t21\t26"),Files.readAllLines(tmp.resolve("out/union.bed")));
        assertTrue(Files.readString(tmp.resolve("out/group-summary.tsv")).contains("z\t1\t1\t6\t1\t1\t4\t1\t1\t1\t1"));
    }

    @Test void emptyReplicateCountsTowardMajorityAndEmptyResultsWarn() throws IOException {
        reference();
        write("a",summit(32,"only",1));write("b","");
        write("roster.tsv",HEADER+"q\ta\t1\ta\nq\tb\t1\tb\n");
        assertEquals(0,run("out","--min-reps","majority"));
        assertEquals(0,Files.size(tmp.resolve("out/union.bed")));
        assertTrue(Files.readString(tmp.resolve("out/WARNINGS.md")).contains("zero peaks"));
    }

    @Test void invalidSummitAndMissingFileLeaveOnlyDiagnostics() throws IOException {
        reference();
        write("roster.tsv",HEADER+"a\tb\t10\tx\n");
        assertEquals(3,run("missing"));
        write("x","chr1\t12\t23\tb\t1\n");
        assertEquals(2,run("bad"));
        assertFalse(Files.exists(tmp.resolve("bad/union.bed")));
        assertTrue(Files.readString(tmp.resolve("bad/WARNINGS.md")).contains("one-base summit"));
    }

    @Test void tiedRanksUseTruncatedMidrankAndStableCoordinateOrder() throws IOException {
        reference();
        write("a",summit(15,"right",3)+summit(12,"left",3)+summit(40,"far",3));
        write("roster.tsv",HEADER+"A\tR\t1\ta\n");
        assertEquals(0,run("out","--max-peaks","1"));
        var rows=Files.readAllLines(tmp.resolve("out/union.tsv"));
        assertEquals(2,rows.size());
        assertTrue(rows.get(1).contains("left\t3.0\t0.5\t0.5\tNA\t1.0"));
    }

    @Test void chromosomeCapTiesFollowHumanOrderOrDeclaredStudyOrder() throws IOException {
        String seq = "A".repeat(100);
        write("genome.fa",">chr10\n"+seq+"\n>chr2\n"+seq+"\n");
        write("genome.fa.fai","chr10\t100\t7\t100\t101\nchr2\t100\t114\t100\t101\n");
        write("a","chr10\t10\t11\tp10\t5\nchr2\t10\t11\tp2\t5\n");
        write("roster.tsv",HEADER+"g\tr\t1\ta\n");
        assertEquals(0,run("natural","--max-peaks","1","--no-log","--no-config"));
        assertEquals(List.of("chr2\t8\t13"),Files.readAllLines(tmp.resolve("natural/union.bed")));
        assertTrue(Files.readString(tmp.resolve("natural/WARNINGS.md")).contains("retention-cap tie"));
        Path seqlevels=write("seqlevels.txt","chr10\nchr2\n");
        assertEquals(0,run("specified","--max-peaks","1","--seqlevels",seqlevels.toString()));
        assertEquals(List.of("chr10\t8\t13"),Files.readAllLines(tmp.resolve("specified/union.bed")));
    }
}
