/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SamReaderFactory;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Bowtie1RiboAlignTest {
    @TempDir Path dir;
    private static final String HEADER = "@HD\tVN:1.0\tSO:unsorted\n@SQ\tSN:gene\tLN:500\n";
    private static final String RECORD = "r\t0\tgene\t5\t255\t5M\t*\t0\t0\tACGTA\tIIIII\tNM:i:0\n";

    @Test void bamHandoffPreservesRepeatedAlignmentsAndTranscribedCoordinates() throws Exception {
        Path sam = Files.writeString(dir.resolve("input.sam"), HEADER + RECORD + RECORD);
        Path bam = dir.resolve("output.bam");
        assertEquals(Map.of(5,2L),Bowtie1RiboAlign.readAlignments(sam,bam));
        try (var reader = SamReaderFactory.makeDefault().open(bam)) {
            int count = 0;
            for (var r : reader) {
                assertEquals(5,r.getAlignmentStart());
                assertEquals(9,r.getAlignmentEnd());
                assertEquals(0,r.getIntegerAttribute("NM"));
                count++;
            }
            assertEquals(2,count);
        }
        assertEquals(Map.of(),Bowtie1RiboAlign.readAlignments(Files.writeString(sam,HEADER),null));
    }

    @Test void inconsistentTranscriptOrientationIsRejected() throws Exception {
        Path sam = Files.writeString(dir.resolve("wrong.sam"),HEADER + RECORD.replace("r\t0\t","r\t16\t"));
        assertThrows(IOException.class,() -> Bowtie1RiboAlign.readAlignments(sam,null));
    }

    @Test void missingTrimmedReadsAndMissingDepletionParametersGiveDistinctDiagnostics() throws Exception {
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            String[] base = {"--reads",dir.resolve("missing.fq").toString(),"--rrna-index","r","--transcript-index","t"};
            for (int i = 0; i < 2; i++) {
                Path target = dir.resolve("case" + i);
                var args = new java.util.ArrayList<>(java.util.List.of(base));
                if (i == 1) args.addAll(java.util.List.of("--rrna-mismatches","2"));
                args.addAll(java.util.List.of("--out",target.toString()));
                assertEquals(i==0?2:3,Bowtie1RiboAlign.run(args.toArray(String[]::new),stream,stream));
                assertTrue(Files.isRegularFile(target.resolve("WARNINGS.md")));
                assertFalse(Files.exists(target.resolve("read-accounting.tsv")));
            }
        }
    }
}
