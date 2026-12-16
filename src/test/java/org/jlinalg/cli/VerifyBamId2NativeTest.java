/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class VerifyBamId2NativeTest {
    @TempDir Path dir;
    private int run(String op,String dest,String... rest) {
        var args=new ArrayList<>(List.of(op,"--out",dir.resolve(dest).toString()));
        args.addAll(List.of(rest)); return VerifyBamId2Native.run(args.toArray(String[]::new),System.out,System.err);
    }
    private int likelihood(String dest,String depth) {
        return run("likelihood",dest,"--pileup",dir.resolve("p").toString(),"--sites-bed",dir.resolve("bed").toString(),
                "--sites-ud",dir.resolve("ud").toString(),"--sites-mu",dir.resolve("mu").toString(),"--alpha","0.37",
                "--intended-pcs","1,0","--contaminant-pcs","-1,0","--depth-policy",depth);
    }
    private void panel(int n,String calls) throws Exception {
        var obs=new StringBuilder(); var bed=new StringBuilder(); var ud=new StringBuilder(); var mu=new StringBuilder();
        for (int i=1;i<=n;i++) {
            obs.append("chr1\t"+i+"\tA\t"+calls.length()+"\t"+calls+"\t"+"I".repeat(calls.length())+"\n");
            bed.append("chr1\t"+(i-1)+"\t"+i+"\tA\tC\n"); ud.append("0.4\t-0.2\n"); mu.append("chr1:"+i+"\t0.8\n");
        }
        Files.writeString(dir.resolve("p"),obs);Files.writeString(dir.resolve("bed"),bed);
        Files.writeString(dir.resolve("ud"),ud);Files.writeString(dir.resolve("mu"),mu);
    }
    @Test void strictDecimalThresholdRetainsEqualityAndSeparatesUnavailableFits() throws Exception {
        String header="#SEQ_ID\tFREEMIX\tFREELK0\tFREELK1\n";
        Files.writeString(dir.resolve("one"),header+"a\t0.03\t2\t1\nb\t3.00000000000000001E-2\t2\t1\n");
        Files.writeString(dir.resolve("two"),header+"c\tNA\tNA\tNA\nd\t0.1\t0.00\t0\n");
        Files.writeString(dir.resolve("list"),"one\ntwo\n");
        assertEquals(0,run("filter","f","--list",dir.resolve("list").toString()));
        assertEquals("4\t1\t1\t2\t0.03",Files.readAllLines(dir.resolve("f/summary.tsv")).get(1));
        assertTrue(Files.readString(dir.resolve("f/decisions.tsv")).contains("a\t0.03\t0.03\tretain"));
        assertTrue(Files.isRegularFile(dir.resolve("f/WARNINGS.md")));
    }
    @Test void duplicateSampleAndAbsentInputsHaveExplicitStatuses() throws Exception {
        Files.writeString(dir.resolve("x"),"#SEQ_ID\tFREEMIX\na\t0.01\na\t0.02\n");
        assertEquals(2,run("filter","dup","--input",dir.resolve("x").toString()));
        assertFalse(Files.exists(dir.resolve("dup/decisions.tsv")));
        assertEquals(3,run("filter","missing","--input",dir.resolve("absent").toString()));
    }
    @Test void asymmetricAncestryAndOtherAlleleMatchesAnalyticalOneReadLikelihood() throws Exception {
        panel(1,"C");
        assertEquals(0,likelihood("alt","all"));
        var values=Files.readAllLines(dir.resolve("alt/likelihood.tsv")).get(1).split("\t");
        double pAlt=.37*.2+.63*.6;
        assertEquals(-Math.log(pAlt*.9999+(1-pAlt)*.0001/3),Double.parseDouble(values[1]),2e-14);
        panel(1,"G"); assertEquals(0,likelihood("other","all"));
        values=Files.readAllLines(dir.resolve("other/likelihood.tsv")).get(1).split("\t");
        assertEquals(-Math.log(2*.0001/3),Double.parseDouble(values[1]),1e-13);
        assertEquals("NA",values[3]);
    }
    @Test void sourceSanityUsesStrictMarkerCountsAndRejectsReorderedInputs() throws Exception {
        panel(1000,".,Cc"); assertEquals(2,likelihood("small","source"));
        panel(1001,".,Cc"); assertEquals(0,likelihood("pass","source"));
        assertEquals("1001",Files.readAllLines(dir.resolve("pass/likelihood.tsv")).get(1).split("\t")[7]);
        Files.writeString(dir.resolve("mu"),"chr1:99\t0.8\n");
        assertEquals(2,likelihood("axes","all"));
        assertFalse(Files.exists(dir.resolve("axes/profile.tsv")));
    }
    @Test void duplicatePileupAndUnderflowAreDiagnosed() throws Exception {
        panel(1,"G".repeat(1000));assertEquals(0,likelihood("underflow","all"));
        String[] row=Files.readAllLines(dir.resolve("underflow/likelihood.tsv")).get(1).split("\t");
        assertEquals("NA",row[3]);assertEquals("1",row[9]);
        Files.writeString(dir.resolve("p"),Files.readString(dir.resolve("p")).repeat(2));
        assertEquals(2,likelihood("duplicate","all"));
    }
}
