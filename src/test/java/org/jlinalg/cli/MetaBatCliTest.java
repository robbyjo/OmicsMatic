/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MetaBatCliTest {
    @TempDir Path d;

    @Test void reproducesStudyFlagsAndSupportsLargeUnsignedSeeds() throws Exception {
        var flags=MetaBatOriginal.options(true,Map.of("min-contig","1500","min-bin-size","100000","threads","10","seed","18446744073709551615"));
        assertTrue(flags.containsAll(List.of("-m","1500","-s","100000","-t","10","--saveCls","18446744073709551615")));
        assertThrows(IllegalArgumentException.class,()->MetaBatOriginal.options(true,Map.of("min-contig","1499")));
        assertThrows(IOException.class,()->MetaBatOriginal.options(true,Map.of("seed","-1")));
        assertTrue(MetaBatOriginal.options(false,Map.of("percent-identity","97","include-edge-bases","true")).contains("--percentIdentity"));
    }
    @Test void retainedFastaAndInternalAssignmentsAreDistinctAndValidated() throws Exception {
        Path asm=Files.writeString(d.resolve("asm.fa"),">A full description\nacgg\n>B\nTTCT\n");
        Path dir=Files.createDirectory(d.resolve("bins"));
        Path log=Files.writeString(d.resolve("runtime.log"),"1 bins (4 bases in total) formed.\n");
        Files.writeString(dir.resolve("bin"),"A\t18\nB\t0\n");
        Files.writeString(dir.resolve("bin.1.fa"),">A\nACGG\n");
        Files.writeString(dir.resolve("bin.unbinned.fa"),">B\nTTCT\n");
        var seq=MetaBatOriginalFiles.fasta(asm);
        var result=MetaBatOriginalFiles.verifyBins(dir,log,seq,false,true,d,new ArrayList<>());
        assertEquals(4L,result.get("emitted_bases"));
        assertTrue(Files.readString(d.resolve("bin-contigs.tsv")).contains("A\t1\t18\t4"));
        Files.writeString(dir.resolve("bin.1.fa"),">A\nCCGG\n");
        assertThrows(IOException.class,()->MetaBatOriginalFiles.verifyBins(dir,log,seq,false,true,d,new ArrayList<>()));
    }
    @Test void zeroEdgesMayOmitMembershipButCannotOmitCompletion() throws Exception {
        Path dir=Files.createDirectory(d.resolve("bins"));
        Path log=Files.writeString(d.resolve("runtime.log"),"0 bins (0 bases in total) formed.\n");
        var warnings=new ArrayList<String>();
        var result=MetaBatOriginalFiles.verifyBins(dir,log,Map.of(),true,true,d,warnings);
        assertEquals(0L,result.get("formed_bins"));assertEquals(false,result.get("original_membership_written"));
        assertTrue(warnings.get(0).contains("zero bins"));
        Files.writeString(log,"Initializing\n");
        assertThrows(IOException.class,()->MetaBatOriginalFiles.verifyBins(dir,log,Map.of(),true,true,d,warnings));
    }
    @Test void depthNeedsTheOrderedDictionaryAndVarianceColumnForEachBam() throws Exception {
        var references=new LinkedHashMap<String,Integer>();
        references.put("short",5); references.put("long",100);
        var info=new MetaBatOriginalFiles.BamInfo(references,0);
        List<Path> bams=List.of(d.resolve("x.bam"));
        var warnings=new ArrayList<String>();
        Path output=Files.writeString(d.resolve("depth.tsv"),"contigName\tcontigLen\ttotalAvgDepth\tx.bam\tx.bam-var\nlong\t100\t0\t0\t0\n");
        Path log=Files.writeString(d.resolve("runtime.log"),"Finished\n");
        var result=MetaBatOriginalFiles.verifyDepth(output,log,bams,info,true,10,warnings);
        assertEquals(1,result.get("reported_contigs"));assertFalse(warnings.isEmpty());
        assertThrows(IOException.class,()->MetaBatOriginalFiles.verifyDepth(output,log,bams,info,true,1,warnings));
        assertThrows(IOException.class,()->MetaBatOriginalFiles.verifyDepth(output,log,bams,info,false,10,warnings));
    }
    @Test void retainsOriginalUndefinedVarianceWithoutLosingFiniteMean() throws Exception {
        var info=new MetaBatOriginalFiles.BamInfo(Map.of("one",1),1);
        Path file=Files.writeString(d.resolve("one.tsv"),"contigName\tcontigLen\ttotalAvgDepth\tx.bam\tx.bam-var\none\t1\t1\t1\t-nan\n");
        Path log=Files.writeString(d.resolve("runtime.log"),"Finished\n");
        var warnings=new ArrayList<String>();
        var summary=MetaBatOriginalFiles.verifyDepth(file,log,List.of(d.resolve("x.bam")),info,true,1,warnings);
        assertEquals(1L,summary.get("undefined_variance_values"));
        assertTrue(warnings.stream().anyMatch(w->w.contains("undefined sample variance")));
    }
    @Test void missingRuntimeReturnsSkipWithNoBinsAndExistingDestinationIsProtected() throws Exception {
        Path fasta=Files.writeString(d.resolve("asm.fa"),">a\nACGT\n");
        Path out=d.resolve("new");
        String[] args={"bin-original","--assembly",fasta.toString(),"--runtime-dir",d.resolve("absent").toString(),"--out",out.toString()};
        PrintStream stream=new PrintStream(OutputStream.nullOutputStream());
        assertEquals(3,MetaBatCli.run(args,stream,stream));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(out.resolve("bins")));
        assertEquals(2,MetaBatCli.run(args,stream,stream));
    }
    @Test void checksSharedLengthsAndRejectsVarianceFreeInput() throws Exception {
        Path fasta=Files.writeString(d.resolve("asm.fa"),">A\nacgg\n>B\nTTCT\n");
        var seq=MetaBatOriginalFiles.fasta(fasta);
        var warnings=new ArrayList<String>();
        Path depth=Files.writeString(d.resolve("depth.tsv"),"contigName\tcontigLen\ttotalAvgDepth\tx.bam\tx.bam-var\nA\t4\t0\t0\t0\n");
        MetaBatOriginalFiles.validateInputDepth(depth,seq,warnings);assertEquals(1,warnings.size());
        Files.writeString(depth,"contigName\tcontigLen\ttotalAvgDepth\tx.bam\nA\t4\t0\t0\n");
        assertThrows(IOException.class,()->MetaBatOriginalFiles.validateInputDepth(depth,seq,warnings));
    }
}
