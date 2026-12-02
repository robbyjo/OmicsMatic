/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import static org.junit.jupiter.api.Assumptions.assumeTrue;
import htsjdk.samtools.SamReaderFactory;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SamCoordinateMergeTest {
    @TempDir Path dir;

    private String sam(String sample, int position, int length) {
        return "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:" + length + "\n"
                + "@RG\tID:lane\tSM:" + sample + "\n@PG\tID:align\tPN:mapper-" + sample + "\n"
                + "read\t0\tchr1\t" + position + "\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:lane\tPG:Z:align\tNM:i:0\n";
    }

    private int run(String runtime, String out) {
        var stream = new PrintStream(new ByteArrayOutputStream());
        return HtsToolsCli.run(new String[]{"--method","sam-merge","--samtools",runtime,"--input",dir.resolve("files.txt").toString(),
                "--out",dir.resolve(out).toString(),"--seed","1"},stream,stream);
    }

    private String runtime() {
        String exe = System.getenv("JLINALG_SAMTOOLS");
        assumeTrue(exe != null, "Set JLINALG_SAMTOOLS to the pinned 1.24 executable");
        return exe;
    }

    @Test void collidingHeaderIdsKeepEachSampleAndProgram() throws Exception {
        Path a = Files.writeString(dir.resolve("lane A.sam"),sam("donor-A",30,100));
        Path b = Files.writeString(dir.resolve("lane B.sam"),sam("donor-B",5,100));
        Files.writeString(dir.resolve("files.txt"),a.getFileName()+"\n"+b+"\n");
        assertEquals(0,run(runtime(),"merged"));
        var samples = new ArrayList<String>();
        var programs = new ArrayList<String>();
        try (var reader = SamReaderFactory.makeDefault().open(dir.resolve("merged/alignment.bam"))) {
            for (var record : reader) {
                samples.add(record.getReadGroup().getSample());
                programs.add(reader.getFileHeader().getProgramRecord(record.getStringAttribute("PG")).getProgramName());
            }
        }
        assertEquals(List.of("donor-B","donor-A"),samples);
        assertEquals(List.of("mapper-donor-B","mapper-donor-A"),programs);
        assertFalse(Files.exists(dir.resolve("merged/WARNINGS.md")));
        assertEquals(2,run(runtime(),"merged"));
    }

    @Test void incompatibleReferenceAndUnsortedInputPublishFailureDiagnostics() throws Exception {
        String exe=runtime();
        Files.writeString(dir.resolve("a.sam"),sam("A",30,100));
        Files.writeString(dir.resolve("b.sam"),sam("B",5,101));
        Files.writeString(dir.resolve("files.txt"),"a.sam\nb.sam\n");
        assertEquals(2,run(exe,"dictionary"));
        assertTrue(Files.readString(dir.resolve("dictionary/WARNINGS.md")).contains("Conflicting reference dictionary"));
        assertFalse(Files.exists(dir.resolve("dictionary/results.tsv")));
        String line = sam("B",2,100).lines().filter(s -> s.startsWith("read")).findFirst().orElseThrow();
        Files.writeString(dir.resolve("b.sam"),sam("B",50,100)+line+"\n");
        assertEquals(2,run(exe,"order"));
        assertTrue(Files.readString(dir.resolve("order/WARNINGS.md")).contains("Alignment order decreases"));
    }

    @Test void missingRuntimeProvidesSkippedStatusAndRecovery() throws Exception {
        Files.writeString(dir.resolve("files.txt"),"a.sam\n");
        assertEquals(3,run(dir.resolve("missing-samtools").toString(),"skip"));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("1.24"));
        assertTrue(Files.readString(dir.resolve("skip/analysis-status.json")).contains("skipped-dependency-unavailable"));
    }
}
