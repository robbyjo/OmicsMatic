/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import htsjdk.samtools.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class RibowaltzCliTest {
    @TempDir Path tmp;
    static final String READS="sample\ttranscript\tend5\tend3\tlength\tcds_start\tcds_stop\n";
    static final String ANN="transcript\tl_utr5\tl_cds\tl_utr3\ntx\t99\t306\t100\n";
    String file(String name,String s) throws IOException {return Files.writeString(tmp.resolve(name),s).toString();}
    int run(String op,String dest,String... args) {
        var cmd=new ArrayList<>(List.of(op,"--out",tmp.resolve(dest).toString()));
        cmd.addAll(List.of(args));
        return RibowaltzCli.run(cmd.toArray(String[]::new),System.out,System.err);
    }
    List<String> lines(String name) throws IOException {return Files.readAllLines(tmp.resolve(name));}
    String reads() throws IOException {
        var sb=new StringBuilder(READS);
        for (int p:new int[]{89,88,88,87,100,406}) sb.append("S\ttx\t").append(p).append('\t').append(p+26).append("\t27\t100\t405\n");
        return file("reads.tsv",sb.toString());
    }
    @Test void fitApplyAndRegionFrames() throws IOException {
        String inp=reads(), ann=file("anno.tsv",ANN);
        assertEquals(0,run("profile","fit","--reads",inp,"--annotation",ann));
        assertTrue(lines("fit/offsets.tsv").contains("27\t100.0\t100.0\tT\t12\t14\t12\t14\tS"));
        assertEquals("S\t5end\t12",lines("fit/best-offsets.tsv").get(1));
        var sites=lines("fit/sites.tsv");
        assertEquals(7,sites.size());assertEquals("S\ttx\t87\t99\t113\t27\t100\t405\t-1\t-306\t5utr\t102\t96",sites.get(1));
        assertTrue(lines("fit/frames.tsv").contains("S\t27\t5' UTR\t2\t1\t100.0"));
        assertTrue(lines("fit/region-frames.tsv").contains("S\tCDS\t0\t3\t75.0"));
        assertEquals(0,run("apply","applied","--reads",inp,"--annotation",ann,"--offsets",tmp.resolve("fit/offsets.tsv").toString()));
        assertEquals(sites,lines("applied/sites.tsv"));
        assertEquals(lines("fit/frames.tsv"),lines("applied/frames.tsv"));
        assertFalse(Files.exists(tmp.resolve("fit/site-sort")));
    }

    @Test void bamUsesMappedSenseReferenceWidthAndPreservesSecondaryRecords() throws IOException {
        var header=new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("tx|v1",500));
        Path bam=tmp.resolve("reads.bam");
        try (var w=new SAMFileWriterFactory().makeBAMWriter(header,false,bam.toFile())) {
            int i=0;
            for (int p:new int[]{87,88,88,89,100,406,125,125}) {
                var r=new SAMRecord(header);
                r.setReadName("read"+i);r.setReferenceName("tx|v1");r.setAlignmentStart(p);
                r.setMappingQuality(30);
                int len=i==7?35:27;
                r.setCigarString(i==7?"8S27M":"27M");r.setReadString("A".repeat(len));
                r.setBaseQualityString("I".repeat(len));r.setSecondaryAlignment(i==2);
                r.setReadNegativeStrandFlag(i==6);w.addAlignment(r);i++;
            }
        }
        String manifest=file("bams.tsv","sample\tbam\nS\treads.bam\n"), ann=file("anno.tsv",ANN);
        assertEquals(0,run("profile","bam","--bams",manifest,"--annotation",ann,"--refseq-sep","|"));
        assertEquals(0,run("profile","tab","--reads",reads(),"--annotation",ann));
        for (String product:List.of("offsets.tsv","sites.tsv","frames.tsv","lengths.tsv")) {
            assertEquals(lines("tab/"+product),lines("bam/"+product),product);
        }
    }
    @Test void reportEmptyFilterAndNeverPublishRejectedFit() throws IOException {
        String inp=file("weak.tsv",READS+"S\ttx\t110\t136\t27\t100\t405\nS\ttx\t111\t137\t27\t100\t405\nS\ttx\t112\t138\t27\t100\t405\n");
        assertEquals(0,run("lengths","lengths","--reads",inp,"--periodicity-threshold","50"));
        assertTrue(lines("lengths/lengths.tsv").get(1).endsWith("\tfalse"));
        assertTrue(Files.readString(tmp.resolve("lengths/WARNINGS.md")).contains("No footprint length passed"));
        assertEquals(2,run("offsets","none","--reads",inp,"--length-filter","periodicity"));
        assertFalse(Files.exists(tmp.resolve("none/offsets.tsv")));
        assertEquals(3,run("offsets","missing","--reads",tmp.resolve("absent").toString()));
        assertTrue(Files.readString(tmp.resolve("missing/WARNINGS.md")).contains("SKIP3"));
    }
    @Test void invalidAnnotationAndAbsentSuppliedLengthsRejectPartialOutputs() throws IOException {
        String ann=file("anno.tsv",ANN), inp=reads();
        String offsets=file("offsets.tsv","sample\tlength\tcorrected_offset_from_5\tcorrected_offset_from_3\nS\t26\t12\t13\n");
        assertEquals(2,run("apply","missing-length","--reads",inp,"--annotation",ann,"--offsets",offsets));
        assertFalse(Files.exists(tmp.resolve("missing-length/sites.tsv")));
        assertEquals(0,run("profile","mismatch","--reads",inp,"--annotation",file("wrong",ANN.replace("99\t306","100\t306"))));
        assertTrue(Files.readString(tmp.resolve("mismatch/WARNINGS.md")).contains("disagreed"));
    }
}
