/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MethylDackelCountsTest {
    @TempDir Path root;

    Path file(String name,String body) throws IOException {return Files.writeString(root.resolve(name),body);}
    Path reference(String seq) throws IOException {
        file("ref.fa.fai","chr1\t"+seq.length()+"\t6\t"+seq.length()+"\t"+(seq.length()+1)+"\n");
        return file("ref.fa",">chr1\n"+seq+"\n");
    }
    int run(String op,String label,Path calls,String... extra) {
        var args=new ArrayList<>(List.of(op,"--calls",calls.toString(),"--out",root.resolve(label).toString()));
        args.addAll(List.of(extra));
        try (var stream=new PrintStream(new ByteArrayOutputStream())) {
            return MethylDackelCli.run(args.toArray(String[]::new),stream,stream);
        }
    }
    String result(String run,String name) throws IOException {return Files.readString(root.resolve(run).resolve(name));}
    static String call(int position,long m,long u) {
        return "chr1\t"+position+"\t"+(position+1)+"\t"+(int)(100.0*m/(m+u))+"\t"+m+"\t"+u+"\n";
    }

    @Test void mergesBothStrandsKeepsCHHBoundariesAndTruncatesSourcePercent() throws IOException {
        Path fasta=reference("cgacngact");
        Path input=file("calls","track name=example\n"+call(0,1,2)+call(1,1,1)+call(3,4,1)+call(5,1,1)+call(7,1,2));
        assertEquals(0,run("merge-context","ok",input,"--reference",fasta.toString()));
        assertEquals("track type=\"bedGraph\" description=\"merged Methylation metrics\"\n"+
                "chr1\t0\t2\t40\t2\t3\nchr1\t3\t6\t71\t5\t2\nchr1\t7\t8\t33\t1\t2\n",result("ok","merged.bedGraph"));
    }

    @Test void keepsIndependentPendingContextsAndSourceOrderWithOneUncoveredStrand() throws IOException {
        Path fasta=reference("cgcagc");
        Path input=file("calls",call(1,2,3)+call(4,1,0)+call(5,0,1));
        assertEquals(0,run("merge-context","ok",input,"--reference",fasta.toString()));
        assertEquals("track type=\"bedGraph\" description=\"merged Methylation metrics\"\n"+
                "chr1\t5\t6\t0\t0\t1\nchr1\t0\t2\t40\t2\t3\nchr1\t2\t5\t100\t1\t0\n",result("ok","merged.bedGraph"));
        assertTrue(result("ok","WARNINGS.md").contains("coordinate order"));
    }

    @Test void computesWeightedAndSiteMeansWithTouchingDuplicateAndEmptyRegions() throws IOException {
        Path regions=file("regions.bed","chr1\t1\t4\tx\nchr1\t1\t4\ty\nchr1\t2\t3\tp\nchr2\t0\t1\ta\n");
        Path calls=file("calls","chr1\t0\t2\t33\t1\t2\nchr1\t3\t4\t100\t7\t0\nchr1\t4\t5\t0\t0\t1\n");
        assertEquals(0,run("regions","all",calls,"--regions",regions.toString()));
        String data=result("all","regions.tsv");
        for (String name:List.of("x","y")) assertTrue(data.contains(name+"\t2\t2\t8\t2\t10\t0.8\t0.6666666666666666\t66.5"));
        assertTrue(data.contains("p\t0\t0\t0\t0\t0\tNA\tNA\tNA"));
        assertEquals(0,run("regions","threshold",calls,"--regions",regions.toString(),"--min-depth","7"));
        assertTrue(result("threshold","regions.tsv").contains("x\t2\t1\t7\t0\t7\t1.0\t1.0\t100.0"));
    }

    @Test void failsUnmergedFormatBadReferenceUnsortedOrOverflowAndSkipsAbsentFiles() throws IOException {
        Path ref=reference("ACGT");
        assertEquals(2,run("merge-context","wrong",file("wrongcalls",call(0,1,0)),"--reference",ref.toString()));
        assertEquals(2,run("merge-context","unsorted",file("reverse",call(2,2,1)+call(1,1,2)),"--reference",ref.toString()));
        assertEquals(2,run("merge-context","overflow",file("overflowCalls",call(1,4294967295L,0)+call(2,1,0)),"--reference",ref.toString()));
        assertEquals(2,run("merge-context","already",file("merged","chr1\t1\t3\t50\t1\t1\n"),"--reference",ref.toString()));
        for (String name:List.of("wrong","unsorted","overflow","already")) {
            assertFalse(Files.exists(root.resolve(name+"/merged.bedGraph")));
            assertTrue(result(name,"WARNINGS.md").contains("FAIL2"));
        }
        assertEquals(3,run("regions","absent",root.resolve("missing"),"--regions",root.resolve("absent-bed").toString()));
    }
}
