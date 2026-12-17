/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class SignalsCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream messages = new ByteArrayOutputStream();
    static final String HEAD = "cell_id\tchr\tstart\tend\tstate\tcopy\talleleA\talleleB\ttotalcounts\n";
    static final String ONE = "c1\t1\t1\t20\t2\t2.0\t100\t0\t100\n";
    static final String TWO = "c1\t1\t21\t40\t2\t2.1\t0\t100\t100\n";
    static final String THREE = "c1\t1\t41\t60\t2\t1.9\t50\t50\t100\n";

    int run(String... args) {
        var p = new PrintStream(messages);
        return SignalsCli.run(args,p,p);
    }
    Path output(String file) { return dir.resolve("out").resolve(file); }
    int phased(String rows,String... options) throws IOException {
        Path input = Files.writeString(dir.resolve("input.tsv"),HEAD+rows);
        var command = new ArrayList<>(List.of("phased","--input",input.toString(),"--out",dir.resolve("out").toString()));
        command.addAll(List.of(options));
        return run(command.toArray(String[]::new));
    }
    void invalid(String rows,String... options) throws IOException {
        assertEquals(2,phased(rows,options));
        assertTrue(messages.toString().contains("FAIL2"));
        assertTrue(Files.readString(output("WARNINGS.md")).contains("FAIL2"));
        assertFalse(Files.exists(output("calls.tsv")));
    }
    List<String> values(String field) throws IOException {
        try (var t = AnalysisFileSupport.open(output("calls.tsv"),field)) {
            return t.getRecords().stream().map(row -> row.get(field)).toList();
        }
    }

    @Test void help() { assertEquals(0,run("--help")); }
    @Test void unknownOperation() { assertEquals(2,run("bad")); }
    @Test void unknownFlag() { assertEquals(2,run("phased","--typo","x")); }
    @Test void missingFile() throws IOException {
        assertEquals(3,run("phased","--input",dir.resolve("gone").toString(),"--out",dir.resolve("out").toString()));
        assertTrue(Files.readString(output("WARNINGS.md")).contains("SKIP3"));
    }
    @Test void missingRuntime() throws IOException {
        String input = Files.writeString(dir.resolve("input.tsv"),"placeholder").toString();
        assertEquals(3,run("call","--bins",input,"--haplotypes",input,"--cell","c1",
                "--rscript",dir.resolve("missing").toString(),"--source",dir.toString(),"--out",dir.resolve("out").toString()));
        assertTrue(messages.toString().contains("SKIP3"));
        assertFalse(Files.exists(output("profile.pdf")));
    }
    @Test void wrongSourceRejectedBeforeStartingR() throws IOException {
        String input = Files.writeString(Files.createDirectory(dir.resolve("R")).resolve("callHSCN.R"),"unexpected").toString();
        assertEquals(2,run("call","--bins",input,"--haplotypes",input,"--cell","c1",
                "--rscript",input,"--source",dir.toString(),"--out",dir.resolve("out").toString()));
        assertTrue(messages.toString().contains("byte-exact"));
    }
    @Test void previousWinnerRepeatedAtEnd() throws IOException {
        assertEquals(0,phased(ONE+TWO+THREE));
        assertEquals(List.of("2|0","0|2","0|2"),values("state_AS_phased"));
        assertEquals(List.of("A-Hom","B-Hom","B-Hom"),values("state_phase"));
        assertEquals(List.of("0.0","1.0","0.5"),values("BAF"));
    }
    @Test void groupBoundaryRestartsHmm() throws IOException {
        assertEquals(0,phased(ONE+TWO+(THREE+THREE.replace("41\t60","61\t80")).replace("c1\t1","c1\tX")));
        assertEquals(List.of("2|0","2|0","1|1","1|1"),values("state_AS_phased"));
        assertEquals(List.of("LOH","LOH","NO","NO"),values("LOH"));
    }
    @Test void zeroCopiesClampedAfterDecoding() throws IOException {
        assertEquals(0,phased(TWO+THREE.replace("\t2\t1.9","\t0\t0.0")));
        assertEquals(List.of("0|2","0|0"),values("state_AS_phased"));
        assertEquals(List.of("1.0","0.5"),values("state_BAF"));
    }
    @Test void uniformTransitionAndZeroError() throws IOException {
        assertEquals(0,phased(ONE+TWO+THREE,"--self","0","--loh-error","0"));
        assertEquals(List.of("2|0","0|2","0|2"),values("state_AS_phased"));
    }
    @Test void empty() throws IOException { invalid(""); }
    @Test void singleton() throws IOException { invalid(ONE); }
    @Test void duplicateBins() throws IOException { invalid(ONE+ONE); }
    @Test void interleavedGroups() throws IOException { invalid(ONE+TWO+(ONE+TWO).replace("c1","c2")+THREE); }
    @Test void outOfOrder() throws IOException { invalid(TWO+ONE); }
    @Test void invalidChromosome() throws IOException { invalid((ONE+TWO).replace("c1\t1","c1\t23")); }
    @Test void mismatchedDepth() throws IOException { invalid(ONE+TWO.replace("100\n","99\n")); }
    @Test void nonfiniteCopy() throws IOException { invalid(ONE+TWO.replace("2.1","NaN")); }
    @Test void negativeCount() throws IOException { invalid(ONE+TWO.replace("\t0\t100","\t-1\t100")); }
    @Test void impossibleError() throws IOException { invalid(ONE+TWO,"--loh-error","0.5"); }
    @Test void impossibleTransition() throws IOException { invalid(ONE+TWO,"--self","1.1"); }
    @Test void preservePriorRun() throws IOException {
        assertEquals(0,phased(ONE+TWO));
        String old = Files.readString(output("calls.tsv"));
        assertEquals(2,phased(TWO+THREE));
        assertEquals(old,Files.readString(output("calls.tsv")));
    }
}
