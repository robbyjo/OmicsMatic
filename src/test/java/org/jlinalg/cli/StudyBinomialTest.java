/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.stats.BinomialEnrichment.*;
import static org.jlinalg.stats.BinomialEnrichment.Tail.*;

class StudyBinomialTest {
    @TempDir Path dir;
    private static final String HEADER = "family\tid\tsuccesses\ttrials\tprobability\talternative\ttests\trule\n";
    private static final String FIRST = "a\ts1\t8\t8\t.5\ttwo.sided\t2\tnone\n";
    private static final String SECOND = "a\ts2\t8\t8\t.5\tgreater\t2\tnone\n";
    private static final String FULL = HEADER.stripTrailing() + "\treported_p\treported_q\treported_or\n";

    private String file(String name) throws IOException {
        return Files.readString(dir.resolve("out").resolve(name)).replace("\r","");
    }

    private void run(String text, String mode, int expected) throws IOException {
        Path input = dir.resolve("in.tsv");
        if (text != null) Files.writeString(input,text);
        var log = new ByteArrayOutputStream();
        var stream = new PrintStream(log);
        int status = StudyStatsCli.run(new String[]{"binomial","--source",mode,"--input",input.toString(),
                "--out",dir.resolve("out").toString()},stream,stream);
        assertEquals(expected,status,log::toString);
        if (status != 0) {
            assertTrue(file("WARNINGS.md").contains(status == 3 ? "SKIP3" : "FAIL2"));
            try (var files = Files.list(dir.resolve("out"))) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
    }

    private void reject(String data) throws IOException { run(HEADER+data,"table",2); }
    private static double p(int x, int n, double probability, Tail alternative) {
        return Math.exp(logProbability(x,n,probability,alternative));
    }

    @Test void asymmetricExactProbabilityOrdering() {
        for (int n=1;n<=32;n++) {
            for (double prob : new double[]{.01,.1,.25,.5,.75,.97}) {
                double[] mass = new double[n+1];
                mass[0] = Math.pow(1-prob,n);
                for (int i=1;i<=n;i++) mass[i] = mass[i-1]*(n-i+1)/i*prob/(1-prob);
                for (int x=0;x<=n;x++) {
                    double left=0,right=0,both=0;
                    for (int i=0;i<=n;i++) {
                        if (i<=x) left+=mass[i];
                        if (i>=x) right+=mass[i];
                        if (mass[i]<=mass[x]*(1+1e-7)) both+=mass[i];
                    }
                    assertEquals(left,p(x,n,prob,LESS),1e-12);
                    assertEquals(right,p(x,n,prob,GREATER),1e-12);
                    assertEquals(both,p(x,n,prob,TWO_SIDED),1e-12);
                    assertEquals(right-mass[x],p(x,n,prob,STRICT_GREATER),1e-12);
                }
            }
        }
    }

    @Test void structuralZerosAndCertainEvents() {
        for (var method : Tail.values()) {
            assertEquals(method==STRICT_GREATER ? 0 : 1,p(5,5,1,method));
            assertEquals(method==STRICT_GREATER ? 0 : 1,p(0,5,0,method));
        }
        assertEquals(0,p(1,5,0,GREATER));
        assertEquals(0,p(3,5,1,LESS));
        assertEquals(0,p(4,5,1,TWO_SIDED));
        assertEquals(1,p(4,5,1,STRICT_GREATER));
    }

    @Test void longSearchBounds() {
        int n = Integer.MAX_VALUE;
        assertEquals((1.0-n)*Math.log(2),logProbability(0,n,.5,TWO_SIDED),1e-5);
        assertEquals((1.0-n)*Math.log(2),logProbability(n,n,.5,TWO_SIDED),1e-5);
    }

    @Test void tinyTailsBeforeAdjustment() {
        double log = logProbability(1076,1076,.5,GREATER);
        assertEquals(0,Math.exp(log));
        assertEquals(Double.MIN_VALUE,Math.exp(adjustLogBH(new double[]{log},4)[0]));
        assertEquals(log + Math.log(2),logProbability(1076,1076,.5,TWO_SIDED),1e-12);
    }

    @Test void rejectInvalidApiArguments() {
        assertThrows(IllegalArgumentException.class, () -> logProbability(0,0,.5,LESS));
        assertThrows(IllegalArgumentException.class, () -> logProbability(1,5,Double.NaN,TWO_SIDED));
        assertThrows(IllegalArgumentException.class, () -> adjustLogBH(new double[]{Double.NaN},1));
        assertThrows(IllegalArgumentException.class, () -> adjustLogBH(new double[]{0,0},1));
        assertThrows(IllegalArgumentException.class, () -> adjustLogBH(new double[]{.2},1));
    }

    @Test void groupedCorrectionAndDirections() throws IOException {
        run(HEADER + FIRST + "b\ts1\t170\t217\t1/2\tgreater\t1\tnone\n" + SECOND,"table",0);
        var values = file("results.tsv").lines().skip(1).map(s -> s.split("\t")).toList();
        assertEquals(3,values.size());
        assertEquals(.0078125,Double.parseDouble(values.get(0)[10]),1e-15);
        assertEquals(.00390625,Double.parseDouble(values.get(1)[10]),1e-15);
        for (int i=0;i<2;i++) assertEquals(.0078125,Double.parseDouble(values.get(i)[12]),1e-15);
        assertEquals(7.5567e-18,Double.parseDouble(values.get(2)[12]),1e-21);
    }

    @Test void strictGateDoesNotExcludeEquality() throws IOException {
        run(HEADER + "a\tone\t1\t10\t0.1\tgreater\t4\tp144\n" +
                "a\ttwo\t2\t10\t0.1\tgreater\t4\tp144\n"+
                "a\tthree\t14\t100\t7/100\tgreater\t4\tp144\n","table",0);
        assertTrue(file("families.tsv").contains("a\t3\t4\t2\t1\t0"));
        assertTrue(file("results.tsv").contains("BELOW_TWICE_EXPECTED"));
        assertTrue(file("WARNINGS.md").contains("PARTIAL FAMILY"));
        assertTrue(file("WARNINGS.md").contains("ROUNDING"));
        assertEquals(.2639010709,Double.parseDouble(file("results.tsv").lines().toList().get(2).split("\t")[10]),1e-12);
    }

    @Test void exactAdjustedBoundary() throws IOException {
        String a = "a\tx\t1\t1\t.03\tgreater\t5\tnone\n";
        run(HEADER+a+a.replace("x","y")+a.replace("x","z"),"table",0);
        assertTrue(file("WARNINGS.md").contains("BOUNDARY"));
        assertTrue(file("families.tsv").contains("a\t3\t5\t3\t0\t0\t0"));
    }

    @Test void noEstimatesOnSuppressedCounts() throws IOException {
        run(FULL+"a\tid\t<5\t111\t91/2351\ttwo.sided\t1\tnone\t.803\t1\tNA\n","table",0);
        var v = file("results.tsv").lines().toList().get(1).split("\t");
        assertEquals("SUPPRESSED",v[8]);
        for (int k : List.of(9,10,11,17)) assertEquals("NA",v[k]);
        assertEquals(.803,Double.parseDouble(v[12]),1e-14);
        assertTrue(file("WARNINGS.md").contains("NO_RESULT"));
        assertTrue(file("WARNINGS.md").contains("DIFFERENCE"));
    }

    @Test void underflowWarning() throws IOException {
        run(FULL+"a\tx\t1076\t1076\t.5\tgreater\t4\tnone\t0\tNA\tNA\n","table",0);
        assertTrue(file("WARNINGS.md").contains("UNDERFLOW"));
        assertTrue(file("WARNINGS.md").contains("DIFFERENCE"));
    }

    @Test void reportedValuesRetained() throws IOException {
        run(FULL+FIRST.stripTrailing()+"\t.007\t.02\tNA\n","table",0);
        assertTrue(file("results.tsv").contains(".007\t.02\tNA\tDIFFERENCE\tDIFFERENCE"));
    }

    @Test void invalidFinalRow() throws IOException { reject(FIRST+SECOND.replace("8\t8","9\t8")); }
    @Test void duplicateIds() throws IOException { reject(FIRST+FIRST); }
    @Test void unequalFamilySizes() throws IOException { reject(FIRST+SECOND.replace("\t2\t","\t3\t")); }
    @Test void tooFewDeclaredTests() throws IOException { reject((FIRST+SECOND).replace("\t2\t","\t1\t")); }
    @Test void noInputRecords() throws IOException { reject(""); }
    @Test void badAlternative() throws IOException { reject(FIRST.replace("two.sided","one")); }
    @Test void badRule() throws IOException { reject(FIRST.replace("none","p144")); }
    @Test void emptyDenominator() throws IOException { reject(FIRST.replace(".5","0/0")); }
    @Test void outOfRangeFraction() throws IOException { reject(FIRST.replace(".5","8/5")); }
    @Test void paddedId() throws IOException { reject(FIRST.replace("s1"," s1")); }
    @Test void roundedEndpoint() throws IOException { reject(FIRST.replace(".5",".999999999999999999")); }
    @Test void badProbability() throws IOException { reject(FIRST.replace(".5","1.000000000000000001")); }
    @Test void probabilityUnderflow() throws IOException { reject(FIRST.replace(".5","1e-400")); }
    @Test void cannotInferHiddenCount() throws IOException { reject(FIRST.replace("8\t8","<5\t8")); }
    @Test void changedSupplement() throws IOException { run(HEADER+FIRST,"p144",2); }
    @Test void missingFile() throws IOException { run(null,"p144",3); }
}
