/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;

import static org.junit.jupiter.api.Assertions.*;

class SouporcellMatchTest {
    @TempDir Path scratch;

    private Path run(String name, String records, int first, int second, int[][] counts) throws IOException {
        Path dir = Files.createDirectory(scratch.resolve(name));
        Files.writeString(dir.resolve(SouporcellMatch.COMMON), "##fileformat=VCFv4.2\n#CHROM POS ID REF ALT\n" + records);
        Files.writeString(dir.resolve("clusters.tsv"), "barcode status assignment\ncell-z singlet " + first
                + "\ncell-a singlet " + second + "\ncell-x doublet 0/7\n");
        var ref = new StringBuilder("%%MatrixMarket matrix coordinate integer general\n%\n" + counts.length + " 3 " + counts.length*3 + "\n");
        var alt = new StringBuilder(ref);
        for (int i = 0; i < counts.length; i++) {
            for (int j = 0; j < 3; j++) {
                ref.append(i+1).append(' ').append(j+1).append(' ').append(j == 2 ? 99 : counts[i][2*j]).append('\n');
                alt.append(i+1).append(' ').append(j+1).append(' ').append(j == 2 ? 99 : counts[i][2*j+1]).append('\n');
            }
        }
        Files.writeString(dir.resolve("ref.mtx"), ref);
        Files.writeString(dir.resolve("alt.mtx"), alt);
        return dir;
    }

    private static String loci() { return "1 10 rsA A C\n1 20 . G T\n"; }

    @Test void ranksOrientedPairsAndReversesExperiments() throws Exception {
        Path a = run("a", loci(), 2,0, new int[][]{{8,0,0,8},{0,8,8,0}});
        Path b = run("b", loci(), 0,7, new int[][]{{0,8,7,1},{8,0,1,7}});
        var direct = SouporcellMatch.match(a,b,SouporcellMatch.COMMON,1);
        assertEquals(2,direct.matches()); assertEquals(2,direct.covered());
        assertEquals(2,direct.firstSinglets()); assertEquals(2,direct.secondClusters());
        assertEquals(List.of(new SouporcellMatch.Pair(0,0,0), new SouporcellMatch.Pair(2,7,0.03125)), direct.candidates());
        var reverse = SouporcellMatch.match(b,a,SouporcellMatch.COMMON,1);
        assertEquals(List.of(new SouporcellMatch.Pair(0,0,0), new SouporcellMatch.Pair(7,2,0.03125)), reverse.candidates());
    }

    @Test void zeroEligibleLociPreserveTiedCandidateEncounterOrder() throws Exception {
        var a = run("a", loci(), 2,0, new int[][]{{1,1,4,4},{1,1,4,4}});
        var b = run("b", loci(), 11,7, new int[][]{{8,0,8,0},{0,8,0,8}});
        var result = SouporcellMatch.match(a,b,SouporcellMatch.COMMON,1);
        assertEquals(0,result.covered());
        assertEquals(List.of(new SouporcellMatch.Pair(2,11,0),new SouporcellMatch.Pair(2,7,0)),result.candidates());
        assertTrue(result.warnings().stream().anyMatch(s -> s.contains("no donor-identification information")));
        assertTrue(result.warnings().stream().anyMatch(s -> s.contains("tie")));
        assertTrue(SouporcellMatch.match(a,b,SouporcellMatch.COMMON,0).candidates().isEmpty());
    }

    @Test void positionIsTextAndOnlyFourthVcfFieldIsChecked() throws Exception {
        var a = run("a","1 2 . A G\n1 10 a C A\n2 1 b G A\n2 2 c A C\n", 2,0,
                new int[][]{{4,4,8,0},{7,1,1,7},{0,8,8,0},{0,8,8,0}});
        var b = run("b","1 10 OTHER C G\n2 1 d G C\n2 2 e G C\n", 0,1,
                new int[][]{{7,1,1,7},{8,0,0,8},{0,8,8,0}});
        // "10" precedes "2" as text: original advances experiment 2 and misses the chr1:10 overlap.
        // On chr2, different ALT is retained at position 1, different REF excluded at position 2.
        var result = SouporcellMatch.match(a,b,SouporcellMatch.COMMON,1);
        assertEquals(1,result.matches()); assertEquals(1,result.covered());
        assertTrue(result.warnings().stream().anyMatch(s -> s.contains("different VCF ALT")));
    }

    @Test void originalFilenamePrecedenceAndCliPublishesOnlyNewDestination() throws Exception {
        var a = run("a",loci(),1,0,new int[][]{{8,0,0,8},{0,8,8,0}});
        var b = run("b",loci(),0,1,new int[][]{{0,8,8,0},{8,0,0,8}});
        Path result = scratch.resolve("result");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(a.resolve(SouporcellMatch.MERGED)))) {
            gzip.write(("##source=test\n"+loci()).getBytes(StandardCharsets.UTF_8));
        }
        String[] args = {"--experiment1",a.toString(),"--experiment2",b.toString(),"--shared","1","--out",result.toString()};
        var errors = new ByteArrayOutputStream();
        try (var log = new PrintStream(errors,true,StandardCharsets.UTF_8)) {
            assertEquals(3,SouporcellMatchCli.run(args,log,log));
            assertFalse(Files.exists(result.resolve("results")));
            assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("SKIP3"));
            assertTrue(Files.readString(result.resolve("manifest.yaml")).contains("analysis_status: skipped"));
            assertTrue(errors.toString(StandardCharsets.UTF_8).contains(SouporcellMatch.MERGED));
            result = scratch.resolve("completed");
            args[args.length - 1] = result.toString();
            Files.copy(a.resolve(SouporcellMatch.MERGED),b.resolve(SouporcellMatch.MERGED));
            assertEquals(0,SouporcellMatchCli.run(args,log,log));
            assertTrue(Files.readString(result.resolve("manifest.yaml")).contains("input_sha256_after:"));
            var table = Files.readAllLines(result.resolve("results/candidates.tsv"));
            assertEquals(List.of("experiment1_cluster\texperiment2_cluster\tloss","1\t1\t0.0","0\t0\t0.0"),table);
            assertTrue(Files.isRegularFile(result.resolve("WARNINGS.md")));
            assertEquals(2,SouporcellMatchCli.run(args,log,log));
            assertEquals(table,Files.readAllLines(result.resolve("results/candidates.tsv")));
        }
    }

    @Test void invalidSettingsRetainActionAndManifestWithoutResults() throws Exception {
        Path output = scratch.resolve("failed");
        var errors = new ByteArrayOutputStream();
        try (var stream = new PrintStream(errors,true,StandardCharsets.UTF_8)) {
            String[] args = {"--out",output.toString(),"--typo","x"};
            assertEquals(2,SouporcellMatchCli.run(args,stream,stream));
        }
        assertTrue(errors.toString(StandardCharsets.UTF_8).contains("FAIL2."));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("Unknown option"));
        assertTrue(Files.readString(output.resolve("manifest.yaml")).contains("analysis_status: failed"));
        assertFalse(Files.exists(output.resolve("results")));
    }

    @Test void flagsInvalidAxesAndPreservesOriginalZipTruncation() throws Exception {
        var a = run("a",loci(),0,2,new int[][]{{8,0,0,8},{0,8,8,0}});
        var b = run("b",loci(),1,3,new int[][]{{0,8,8,0},{8,0,0,8}});
        Files.writeString(a.resolve("ref.mtx"),"2 2 9\n",java.nio.file.StandardOpenOption.APPEND);
        var result = SouporcellMatch.match(a,b,SouporcellMatch.COMMON,1);
        assertTrue(result.warnings().stream().anyMatch(s -> s.contains("shorter file")));
        String good = Files.readString(b.resolve("alt.mtx"));
        Files.writeString(b.resolve("alt.mtx"),good.replace("1 1 8","1 2 8"));
        assertTrue(assertThrows(IOException.class, () -> SouporcellMatch.match(a,b,SouporcellMatch.COMMON,1)).getMessage().contains("coordinates disagree"));
        Files.writeString(b.resolve("alt.mtx"),good);
        Files.writeString(b.resolve(SouporcellMatch.COMMON),"2 1 rs A G\n");
        assertTrue(assertThrows(IOException.class, () -> SouporcellMatch.match(a,b,SouporcellMatch.COMMON,1)).getMessage().contains("different chromosomes"));
        Files.writeString(b.resolve(SouporcellMatch.COMMON),loci());
        Files.writeString(a.resolve("clusters.tsv"),"barcode status assignment\nz singlet 3\ny singlet 4\n");
        assertTrue(assertThrows(IOException.class, () -> SouporcellMatch.match(a,b,SouporcellMatch.COMMON,1)).getMessage().contains("cluster 0"));
    }
}
