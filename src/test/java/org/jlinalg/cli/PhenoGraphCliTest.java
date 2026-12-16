/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.Arrays;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PhenoGraphCliTest {
    @TempDir Path temp;

    private void invalid(String text,String mode,int code,String message,String... extra) throws Exception {
        var pcs = temp.resolve("data.tsv");
        if (text!=null) Files.writeString(pcs,text);
        var out = temp.resolve("results");
        var err = new ByteArrayOutputStream();
        var args = new java.util.ArrayList<>(Arrays.asList("cluster","--pcs",pcs.toString(),
                "--python",temp.resolve("absent.exe").toString(),"--out",out.toString(),"--preset",mode));
        args.addAll(Arrays.asList(extra));
        assertEquals(code,PhenoGraphCli.run(args.toArray(String[]::new),System.out,new PrintStream(err)));
        assertTrue(err.toString().contains(message),err.toString());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code==3?"SKIP3":"FAIL2"));
        assertFalse(Files.exists(out.resolve("assignments.tsv")));
        assertFalse(Files.exists(out.resolve("pcs.txt")));
    }

    private String matrix(int n) {
        var s = new StringBuilder("cell\tPC1\tPC2\n");
        for (int i=0;i<n;i++) s.append("cell"+i+"\t"+i+"\t3.4\n");
        return s.toString();
    }

    @Test void sweepRejectsSeed() throws Exception { invalid(matrix(101),"sweep",2,"seed","--seed","9"); }
    @Test void invalidSeed() throws Exception { invalid(matrix(20),"broad",2,"seed","--seed","-3"); }
    @Test void missingPcs() throws Exception { invalid(null,"cd4",3,"data.tsv"); }
    @Test void missingRuntime() throws Exception { invalid(matrix(16),"broad",3,"absent.exe"); }
    @Test void tooFewCells() throws Exception { invalid(matrix(100),"sweep",2,"more than 100"); }
    @Test void missingPC() throws Exception { invalid(matrix(61).replace("PC2","PC3"),"cd4",2,"PC headers"); }
    @Test void nonfinite() throws Exception { invalid(matrix(61).replace("3.4","NaN"),"cd4",2,"finite PC2"); }
    @Test void duplicateCell() throws Exception { invalid(matrix(61).replace("cell53","cell23"),"cd4",2,"Duplicate"); }

    @Test void labelPermutationAndDegeneratePartitions() {
        int[] a = {-1,7,8,-1,7};
        int[] b = {0,3,1,0,3};
        assertEquals(1.0,PhenoGraphCli.adjustedRand(a,b));
        assertEquals(1.0,PhenoGraphCli.adjustedRand(new int[3],new int[]{2,2,2}));
        assertEquals(1.0,PhenoGraphCli.adjustedRand(new int[]{1,2,3},new int[]{5,9,7}));
        assertEquals(0.0,PhenoGraphCli.adjustedRand(new int[3],new int[]{5,9,7}));
    }

    @Test void largeCohortProductsBeyondLong() {
        int n = 400000;
        int[] a = IntStream.range(0,n).map(i -> i%2).toArray();
        int[] b = IntStream.range(0,n).map(i -> (i/2)%2).toArray();
        assertEquals(-1.0/(n-2),PhenoGraphCli.adjustedRand(a,b),1e-17);
    }

    private Path compare(String content,int expected) throws Exception {
        var input = Files.writeString(temp.resolve("calls.tsv"),"cell\tk10\tk15\n"+content);
        var out = temp.resolve("results");
        assertEquals(expected,PhenoGraphCli.run(new String[]{"compare","--assignments",input.toString(),
                "--out",out.toString()},System.out,System.err));
        return out.resolve("adjusted-rand.tsv");
    }

    @Test void negativeAgreementKeepsOutliers() throws Exception {
        Path report = compare("a\t-1\t0\nb\t-1\t1\nc\t0\t0\nd\t0\t1\n",0);
        assertEquals("setting\tk10\tk15\nk10\t1.0\t-0.5\nk15\t-0.5\t1.0\n",Files.readString(report));
    }
    @Test void invalidLabel() throws Exception { assertFalse(Files.exists(compare("a\t-2\t0\n",2))); }
    @Test void noSilentDrops() throws Exception { assertFalse(Files.exists(compare("a\t-1\t0\nb\t0\t\n",2))); }
}
