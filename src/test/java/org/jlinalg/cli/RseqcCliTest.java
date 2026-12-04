package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class RseqcCliTest {
    @TempDir Path tmp;
    private static final String HEADER="@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:5000\n";
    private String run(String method,String reads,String annotation,String...extra) throws Exception {
        Path sam=tmp.resolve("sample.sam"),bed=tmp.resolve("sample.bed");
        Files.writeString(sam,HEADER+reads); Files.writeString(bed,annotation);
        var args=new ArrayList<>(List.of(method,"--input",sam.toString()));
        if (!method.equals("bam-stat")) args.addAll(List.of("--bed",bed.toString()));
        args.addAll(Arrays.asList(extra));
        var bytes=new ByteArrayOutputStream();
        assertEquals(0,RseqcCli.run(args.toArray(String[]::new),new PrintStream(bytes),System.err));
        return bytes.toString();
    }

    private String read(int flag,int start,int mapq,String cigar) {
        return "r\t"+flag+"\tchr1\t"+start+"\t"+mapq+"\t"+cigar+"\t*\t0\t0\t*\t*\n";
    }

    @Test void readCountersRespectFilterPriorityAndRetainSupplementary() throws Exception {
        String s=run("bam-stat", read(1536,101,60,"10M")+read(1024,101,60,"10M")+read(256,101,60,"10M")
                +read(0,101,29,"10M")+read(2048,101,30,"5M10N5M"),"");
        for (String row:List.of("total_records\t5","qc_failed\t1","duplicate\t1","secondary\t1","below_mapq\t1","splice\t1","unique\t1"))
            assertTrue(s.contains(row+"\n"),row);
    }

    @Test void strandnessSamplesOverlappingReadsAndUsesStrictThreshold() throws Exception {
        String bed="chr1\t100\t200\tp\t0\t+\nchr1\t150\t170\tm\t0\t-\n";
        String reads=read(0,1,60,"10M")+read(0,101,60,"5S5M90N5M")+read(0,153,60,"10M")+read(16,103,60,"10M");
        String s=run("infer-experiment",reads,bed,"--sample-size","2","--fail-above","0.50");
        assertTrue(s.contains("usable\t2\n")); assertTrue(s.contains("failed_fraction\t0.5\n"));
        assertTrue(s.contains("exceeds_threshold\tfalse\n"));
        assertTrue(run("infer-experiment",reads,bed,"--sample-size","2","--fail-above","0.49").contains("exceeds_threshold\ttrue"));
        assertTrue(run("infer-experiment",reads+read(65,105,60,"10M"),bed).contains("layout\tunknown"));
    }

    @Test void distributionUsesMBlocksAndOpenMidpointBoundaries() throws Exception {
        String bed="chr1\t100\t200\tp\t0\t+\t110\t190\t0\t2\t30,30,\t0,70,\n";
        String s=run("read-distribution",read(0,106,0,"10M")+read(0,115,1,"5M38N5M")+read(0,178,30,"5=2X"),bed);
        assertTrue(s.contains("total_reads\t3\ntotal_tags\t3\nassigned_tags\t2\n"));
        assertTrue(s.contains("CDS_Exons\t40\t1\t")); assertTrue(s.contains("Introns\t40\t1\t"));
    }
}
