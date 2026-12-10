/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class AtaqvTssTest {
    @TempDir Path dir;
    private Path bam(boolean indexed) {
        var h = new SAMFileHeader();
        h.addSequence(new SAMSequenceRecord("chr1",10000));
        h.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        Path path = dir.resolve("sample.bam");
        try (var writer = new SAMFileWriterFactory().setCreateIndex(indexed).makeBAMWriter(h,true,path.toFile())) {
            for (int i = 0; i < 3; i++) {
                var r = new SAMRecord(h);
                r.setReadName(i == 0 ? "background" : "center");
                r.setFlags(99);
                r.setReferenceName("chr1");
                r.setMateReferenceName("chr1");
                int pos = i == 0 ? 440 : 502;
                r.setAlignmentStart(pos);
                r.setMateAlignmentStart(pos);
                r.setInferredInsertSize(i == 0 ? 130 : 0);
                r.setCigarString("10M");
                r.setMappingQuality(60);
                r.setReadString("AAAAAAAAAA");
                r.setBaseQualityString("IIIIIIIIII");
                writer.addAlignment(r);
            }
        }
        return path;
    }

    private static int run(String... args) {
        try (var output = new PrintStream(new ByteArrayOutputStream())) {
            return AtaqvCli.run(args,output,output);
        }
    }

    @Test void countsOneTemplatePerSiteAndUsesSingleCenterPosition() throws Exception {
        Path input = bam(true);
        Path bed = Files.writeString(dir.resolve("sites.bed"),"chr1\t500\t501\tx\t0\t+\n");
        Path out = dir.resolve("result");
        assertEquals(0,run("metrics","--bam",input.toString(),"--tss",bed.toString(),"--tss-extension","50","--out",out.toString()));
        var profile = Files.readAllLines(out.resolve("tss-profile.tsv"));
        assertEquals(102,profile.size());
        var center = profile.get(51).split("\t");
        assertArrayEquals(new String[]{"51","0","2"},Arrays.copyOf(center,3));
        assertEquals(2/1.01,Double.parseDouble(center[3]),1e-13);
        assertEquals("1",profile.get(50).split("\t")[2]);
        assertEquals("1",profile.get(52).split("\t")[2]);
    }

    @Test void missingIndexAndShortProfileExplainRecoveryWithoutPartialMetrics() throws Exception {
        Path input = bam(false);
        Path bed = Files.writeString(dir.resolve("sites.bed"),"chr1\t500\t501\n");
        for (int extension : new int[]{49,50}) {
            Path out = dir.resolve("result-"+extension);
            assertEquals(extension==49?2:3,run("metrics","--bam",input.toString(),"--tss",bed.toString(),
                    "--tss-extension",Integer.toString(extension),"--out",out.toString()));
            assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
            assertFalse(Files.exists(out.resolve("metrics.tsv")));
            assertFalse(Files.exists(out.resolve("tss-profile.tsv")));
        }
    }
}
