/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import htsjdk.samtools.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Macs3FilterdupTest {
    @TempDir Path tmp;
    private int run(String... args) {
        try (var sink=new PrintStream(OutputStream.nullOutputStream())) {return Macs3Filterdup.run(args,sink,sink);}
    }
    @Test void autoCapMatchesTenSourceProbabilityControlsIncludingStrictBoundary() {
        long[][] cases={{1,100000,1},{1,100001,0},{23,2913022398L,0},{10001,1000,26},{1000,100,26},
                {30,30,7},{12,1,12},{242,671,5},{289,2913022398L,0},{100000,2913022398L,1}};
        for (long[] a:cases) assertEquals(a[2],Macs3Filterdup.autoCap(a[0],a[1]),Arrays.toString(a));
    }
    @Test void pooledInputsAreSortedDistinctEndpointPairsWithSharedCopyCaps() throws Exception {
        Path a=Files.writeString(tmp.resolve("first"),"chr2\t10\t13\nchr1\t8\t15\nchr1\t8\t14\n");
        Path b=tmp.resolve("second.gz");
        try(var os=new GZIPOutputStream(Files.newOutputStream(b))) {
            os.write("chr1\t8\t14\nchr2\t10\t13\nchr1\t8\t14\n".getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        Path out=tmp.resolve("filtered");
        assertEquals(0,run("--input",a.toString(),"--input",b.toString(),"--format","BEDPE","--keep-dup","2","--out",out.toString()));
        assertEquals("chr1\t8\t14\nchr1\t8\t14\nchr1\t8\t15\nchr2\t10\t13\nchr2\t10\t13\n",Files.readString(out.resolve("fragments.bedpe")));
        assertTrue(Files.readString(out.resolve("summary.tsv")).contains("6\t5\t1\t2\t2\t"));
    }
    @Test void zeroCapKeepsOneAndDryRunOnlyPublishesCounts() throws Exception {
        Path input=Files.writeString(tmp.resolve("input"),"chr1\t2\t8\tdisplay\nchr1\t2\t8\tdisplay\n");
        Path out=tmp.resolve("dry");assertEquals(0,run("--input",input.toString(),"--format","BEDPE","--keep-dup","0","--dry-run","--out",out.toString()));
        assertFalse(Files.exists(out.resolve("fragments.bedpe")));
        assertTrue(Files.readString(out.resolve("summary.tsv")).contains("2\t1\t1\t0\t0\t"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("first three columns"));
    }
    private Path bam() {
        var h=new SAMFileHeader();h.addSequence(new SAMSequenceRecord("chrA",1000));h.addSequence(new SAMSequenceRecord("chrB",1000));
        Path p=tmp.resolve("flags.bam");
        try(var w=new SAMFileWriterFactory().makeBAMWriter(h,true,p.toFile())) {
            int[] flags={99,147,67,3,65,99|4,99|8,99|256,99|512,99|1024,99|2048,0,99,99,99};
            for(int i=0;i<flags.length;i++) {
                int pos=i<12?101+20*i:i==12?401:i==13?501:101;
                int mate=i==11?0:i==12?801:i==13?510:pos+6;
                int tlen=i==0||i==14?-33:i==11||i==13?0:i==12?-20:33;
                var r=new SAMRecord(h);r.setReadName("q"+i);r.setFlags(flags[i]);r.setReferenceName("chrA");r.setAlignmentStart(pos);
                r.setMappingQuality(0);r.setCigarString("10M");r.setMateReferenceName(i==11?"*":i==12?"chrB":"chrA");
                r.setMateAlignmentStart(mate);r.setInferredInsertSize(tlen);r.setReadString("AAAAAAAAAA");r.setBaseQualityString("IIIIIIIIII");
                w.addAlignment(r);
            }
        }
        return p;
    }
    @Test void sourceFlagGateIncludesMarkedDuplicatesZeroTLENAndUnpaired() throws Exception {
        Path input=bam();
        String unique="chrA\t-1\t-1\nchrA\t100\t133\nchrA\t140\t173\nchrA\t160\t193\nchrA\t280\t313\nchrA\t400\t420\nchrA\t500\t500\n";
        for(String mode:List.of("all","auto","0","1")) {
            Path out=tmp.resolve("bam-"+mode);
            assertEquals(0,run("--input",input.toString(),"--format","BAMPE","--keep-dup",mode,"--out",out.toString()));
            assertEquals(mode.equals("all")?unique.replace("chrA\t100\t133\n","chrA\t100\t133\nchrA\t100\t133\n"):unique,
                    Files.readString(out.resolve("fragments.bedpe")));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("unpaired or unusual"));
        }
    }
    @Test void externalMergeWorksAcrossMoreRunsThanOpenFileLimit() throws Exception {
        Path input=tmp.resolve("sorting"); StringBuilder rows=new StringBuilder();
        for (int i=83;i>0;i--) rows.append("chr1\t").append(i%2).append("\t").append(i%2+5).append('\n');
        Files.writeString(input,rows);
        Path work=Files.createDirectory(tmp.resolve("work"));
        Macs3Filterdup.analyze(List.of(input.toString()),Map.of("format","BEDPE","keep-dup","1"),work,new HashMap<>(),new ArrayList<>(),1);
        assertEquals("chr1\t0\t5\nchr1\t1\t6\n",Files.readString(work.resolve("fragments.bedpe")));
        assertFalse(Files.exists(work.resolve("sort")));
    }
    @Test void malformedOrEmptySecondInputFailsWithoutPartialCalls() throws Exception {
        Path good=Files.writeString(tmp.resolve("good"),"chr1\t3\t10\n");
        for(String text:List.of("","chr1\t-3\t5\n","chr1\t3\t3\n")) {
            Path bad=Files.createTempFile(tmp,"bad",".bed");Files.writeString(bad,text);
            Path out=tmp.resolve("case"+bad.getFileName());
            assertEquals(2,run("--input",good.toString(),bad.toString(),"--format","BEDPE","--keep-dup","all","--out",out.toString()));
            assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));assertFalse(Files.exists(out.resolve("fragments.bedpe")));
        }
        assertEquals(3,run("--input",tmp.resolve("missing").toString(),"--format","BAMPE","--out",tmp.resolve("skip").toString()));
    }
}
