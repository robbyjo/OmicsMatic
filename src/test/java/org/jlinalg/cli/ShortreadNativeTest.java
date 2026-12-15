/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;

import static org.junit.jupiter.api.Assertions.*;

class ShortreadNativeTest {
    @TempDir Path temp;

    private static String lastLine(Path file) throws IOException {
        List<String> lines = Files.readAllLines(file);
        return lines.get(lines.size() - 1);
    }

    private Path qa(String name, String fastq, Map<String,String> options) throws Exception {
        Path file = temp.resolve(name + ".fq.gz");
        try (var out = new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write(fastq.getBytes(StandardCharsets.US_ASCII));
        }
        var opts = new HashMap<>(options);
        opts.put("input",file.toString());
        opts.put("sample-name",name);
        Path result = Files.createDirectory(temp.resolve(name));
        ShortreadNative.run("qa",opts,result,new HashMap<>(),new ArrayList<>());
        return result;
    }

    @Test void fullFileCountsSortIupacSequencesAndKeepOriginalMissingValues() throws Exception {
        Path dir = qa("lane","@a\nM.\n+id\n!\"\n@b\nc\n+\nI\n@c\nC\n+\nI\n@d\nG\n+\n!\n",Map.of());
        assertEquals("lane\tread\tfilter\taligned\nlane\t4\tNA\tNA\n",Files.readString(dir.resolve("read-counts.tsv")));
        assertEquals("lane\tA\tC\tG\tT\tN\nlane\t0\t2\t1\t0\t2\n",Files.readString(dir.resolve("base-calls.tsv")));
        assertEquals(List.of("sequence\tcount\ttype\tlane","C\t2\tread\tlane","M-\t1\tread\tlane","G\t1\tread\tlane"),Files.readAllLines(dir.resolve("frequent-sequences.tsv")));
        assertEquals(List.of("nOccurrences\tnReads\ttype\tlane","1\t2\tread\tlane","2\t1\tread\tlane"),Files.readAllLines(dir.resolve("sequence-distribution.tsv")));
        assertEquals("2\t\"\t1\t1\tlane",lastLine(dir.resolve("per-cycle-quality.tsv")));
        assertEquals(96,Files.readAllLines(dir.resolve("base-quality.tsv")).size());
        assertEquals(1,Files.readAllLines(dir.resolve("per-tile-read-counts.tsv")).size());
        assertEquals("lane\tNA",lastLine(dir.resolve("adapter-contamination.tsv")));
        assertEquals(513,Files.readAllLines(dir.resolve("read-quality-score.tsv")).size());
    }

    @Test void qualityDetectionHonorsTheTenThousandReadWindowAndForcedOffset() throws Exception {
        Path dir = qa("late","@a\nA\n+\nI\n".repeat(10000) + "@b\nG\n+\nh\n",Map.of());
        assertTrue(Files.readAllLines(dir.resolve("per-cycle-quality.tsv")).contains("1\th\t71\t1\tlate"));
        Path solexa = qa("solexa","@a\nGT\n+\n;~\n",Map.of());
        assertEquals("1\t;\t-5\t1\tsolexa",Files.readAllLines(solexa.resolve("per-cycle-quality.tsv")).get(1));
        assertEquals("NA\tNA\tsolexa\tread",lastLine(solexa.resolve("read-quality-score.tsv")));
        Path phred = qa("phred","@a\nGT\n+\n;~\n",Map.of("quality-type","phred"));
        assertEquals("1\t;\t26\t1\tphred",Files.readAllLines(phred.resolve("per-cycle-quality.tsv")).get(1));
    }

    @Test void rejectsMalformedOrNonreportableLibraries() {
        assertThrows(IOException.class,() -> qa("truncated","@1\nAG\n+\n",Map.of()));
        assertThrows(IOException.class,() -> qa("width","@1\nAG\n+\n!\n",Map.of()));
        assertThrows(IOException.class,() -> qa("bases","@1\nU\n+\n!\n",Map.of()));
        assertThrows(IOException.class,() -> qa("empty","",Map.of()));
        assertThrows(IOException.class,() -> qa("density","@1\n\n+\n\n@2\nG\n+\n!\n",Map.of()));
    }

    @Test void diskAndMemoryCountsMatchThroughMergesAndRemoveTemporaryDatabase() throws Exception {
        String[] encoded = {"A","B","C","B","D","A","B","D"};
        try (var small = new ShortreadNativeSequences(temp,100);
             var spilled = new ShortreadNativeSequences(temp,2)) {
            for (String sequence : encoded) {
                small.add(sequence);
                spilled.add(sequence);
            }
            assertEquals(small.summarize(),spilled.summarize());
            assertEquals(new ShortreadNativeSequences.Hit("C",3),spilled.summarize().top().get(0));
        }
        try (var files = Files.list(temp)) { assertEquals(0,files.count()); }
    }

    @Test void constantReadAverageUsesAbsoluteMeanOrUnitBandwidthFallback() {
        var zero = new ShortreadNativeDensity();
        var nonzero = new ShortreadNativeDensity();
        for (int i = 0; i < 10; i++) {
            zero.add(0,3);
            nonzero.add(1,3);
        }
        double bw = .9 * Math.pow(10,-.2);
        assertEquals(-3 * bw,zero.estimate()[0].quality(),1e-12);
        assertEquals(1./3 - bw,nonzero.estimate()[0].quality(),1e-12);
        // ShortRead 1.70.0 / R 4.6.2, seven copies of the quality string B!!!.
        var reference = new ShortreadNativeDensity();
        for (int i = 0; i < 7; i++) reference.add(33,4);
        var points = reference.estimate();
        assertEquals(-6.84378309599571,points[0].quality(),1e-13);
        assertEquals(.000881523571916683,points[0].density(),1e-14);
        assertEquals(.0792693288876394,points[254].density(),1e-13);
    }
}
