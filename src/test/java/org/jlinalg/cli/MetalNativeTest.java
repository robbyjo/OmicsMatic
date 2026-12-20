/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

/** Independent, hand-calculable tests of the native analysis and its result admission. */
class MetalNativeTest {
    @TempDir Path temp;

    private static final String HEADER = "MARKER\tALLELE1\tALLELE2\tEFFECT\tPVALUE\tN\tSTDERR\tFREQ\tSTRAND\n";
    private static final String ROW = "x A C .2 - 100 .1 - +";

    private String input(String... rows) throws IOException {
        var data = new StringBuilder(HEADER);
        for (String row : rows) data.append(row.replace(' ', '\t')).append('\n');
        return Files.writeString(Files.createTempFile(temp,"study ", ".tsv"),data).toString();
    }

    private String invoke(int expected, Path out, String scheme, String... options) {
        var args = new ArrayList<>(List.of("--scheme",scheme,"--inputs"));
        args.addAll(List.of(options));
        args.addAll(List.of("--out",out.toString()));
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected,MetalNative.run(args.toArray(String[]::new),console,console),log::toString);
        }
        return log.toString(UTF_8);
    }

    private Path run(int expected, String scheme, String... options) {
        Path out = temp.resolve(UUID.randomUUID().toString());
        String log = invoke(expected,out,scheme,options);
        if (expected != 0) {
            assertTrue(log.contains(expected == 3 ? "SKIP3" : "FAIL2"),log);
            assertFalse(Files.exists(out.resolve("primary.tsv")));
            assertFalse(Files.exists(out.resolve("post-gc.tsv")));
        }
        return out;
    }

    private static Map<String,Map<String,String>> read(Path out, String name, String key) throws IOException {
        List<String> lines = Files.readAllLines(out.resolve(name));
        String[] header = lines.get(0).split("\t",-1);
        var rows = new HashMap<String,Map<String,String>>();
        for (String line : lines.subList(1,lines.size())) {
            String[] fields = line.split("\t",-1);
            assertEquals(header.length,fields.length,line);
            var row = new HashMap<String,String>();
            for (int i=0; i<fields.length; i++) assertNull(row.put(header[i],fields[i]),header[i]);
            assertNotNull(row.get(key),line);
            assertNull(rows.put(row.get(key),row),line);
        }
        return rows;
    }

    private static Map<String,Map<String,String>> primary(Path out) throws IOException {
        return read(out,"primary.tsv","MarkerName");
    }

    private static void number(Map<String,String> row, String name, double expected) {
        assertNotNull(row.get(name),name);
        assertEquals(expected,Double.parseDouble(row.get(name)),1e-10,name);
    }

    @Test void alignsStrandsAndSwapsBeforeComputingFrequenciesAndHeterogeneity() throws IOException {
        String a = input("x A C .2 - 100.25 .2 .2 +");
        String b = input("only G T .2 - 180 .1 .8 +", "x C A .2 - 200.5 .2 .6 +");
        String c = input("x T G .4 - 260.75 .2 .9 -");
        Path out = run(0,"stderr",a,b,c);
        assertFalse(Files.exists(out.resolve("post-gc.tsv")));
        var rows = primary(out);
        assertEquals(Set.of("x","only"),rows.keySet());
        var x = rows.get("x");
        assertEquals("a",x.get("Allele1"));
        assertEquals("c",x.get("Allele2"));
        assertEquals("+-+",x.get("Direction"));
        assertEquals("NA",x.get("Weight"));
        // Aligned effects are .2, -.2 and .4, each with precision 25.
        number(x,"Effect",.4/3);
        number(x,"StdErr",1/Math.sqrt(75));
        number(x,"Zscore",2/Math.sqrt(3));
        number(x,"DeclaredN",561.5);
        number(x,"Freq1",.5);
        number(x,"FreqSE",Math.sqrt(.26/3));
        number(x,"MinFreq",.2);
        number(x,"MaxFreq",.9);
        number(x,"HetDf",2);
        number(x,"HetChiSq",14./3);
        number(x,"HetISq",400./7);
        // With two degrees of freedom the chi-square survival function is exp(-Q/2).
        number(x,"log10HetP",-7./(3*Math.log(10)));

        var single = rows.get("only");
        assertEquals("t",single.get("Allele1"));
        assertEquals("g",single.get("Allele2"));
        assertEquals("?-?",single.get("Direction"));
        number(single,"Effect",-.2);
        number(single,"Freq1",.2);
        number(single,"HetDf",0);
        number(single,"HetChiSq",0);
        number(single,"log10HetP",0);
    }

    @Test void appliesStudyLambdasBeforePoolingAndKeepsPrimaryQAfterPostGc() throws IOException {
        String a = input("x A C 3 - 500 .5 - +");
        String b = input("x A C 1 - 100 1 - +");
        Path out = run(0,"stderr",a,b,"--gc","4,0.8","--post-gc","9");
        var x = primary(out).get("x");
        // Corrected variances are both 1. A factor below 1 must not increase precision.
        number(x,"Effect",2);
        number(x,"StdErr",Math.sqrt(.5));
        number(x,"log10P",-2.3299643869580593);
        number(x,"HetChiSq",2);
        number(x,"HetISq",50);
        number(x,"log10HetP",-.8032734666618601);
        assertEquals("++",x.get("Direction"));
        var post = read(out,"post-gc.tsv","MarkerName").get("x");
        number(post,"Effect",2);
        number(post,"StdErr",3*Math.sqrt(.5));
        number(post,"DeclaredN",600);
        assertEquals("+",post.get("Direction"));
        for (String field : List.of("HetChiSq","HetISq","HetDf","log10HetP"))
            assertEquals("NA",post.get(field),field);
        var factors = read(out,"control.tsv","study");
        assertEquals(Set.of("1","2","pooled"),factors.keySet());
        number(factors.get("1"),"applied_lambda",4);
        number(factors.get("2"),"applied_lambda",1);
        number(factors.get("pooled"),"applied_lambda",9);
    }

    @Test void automaticControlUsesUpperMiddleStatisticAndFloorsDeflation() throws IOException {
        String a = input("x A C 3 - 100 1 - +", "y A C .1 - 100 1 - +",
                "z A C 2 - 100 1 - +", "w A C .2 - 100 1 - +");
        String b = input("x A C .4 - 200 1 - +", "y A C .1 - 200 1 - +",
                "z A C .3 - 200 1 - +", "w A C .2 - 200 1 - +");
        Path out = run(0,"stderr",a,b,"--gc","auto");
        var factors = read(out,"control.tsv","study");
        double lambda = 4/.4549364;
        number(factors.get("1"),"raw_lambda",lambda);
        number(factors.get("1"),"applied_lambda",lambda);
        number(factors.get("2"),"raw_lambda",.09/.4549364);
        number(factors.get("2"),"applied_lambda",1);
        var x = primary(out).get("x");
        number(x,"Effect",(3+.4*lambda)/(1+lambda));
        number(x,"StdErr",Math.sqrt(lambda/(1+lambda)));
    }

    @Test void sampleSizeUsesSignedZAndSquareRootWeightsForNonAllelicUnits() throws IOException {
        // Two-sided normal probabilities corresponding to |Z| = 2 and 1.
        String a = input("gene - - + .04550026389635842 100 - - +");
        String b = input("gene - - - .31731050786291415 400 - - +");
        var x = primary(run(0,"samplesize",a,b,"--gc","4,1")).get("gene");
        for (String field : List.of("Allele1","Allele2","Effect","StdErr","Freq1"))
            assertEquals("NA",x.get(field),field);
        assertEquals("+-",x.get("Direction"));
        number(x,"Weight",500);
        number(x,"DeclaredN",500);
        number(x,"Zscore",-10/Math.sqrt(500));
        number(x,"HetChiSq",1.8);
        number(x,"HetISq",100*.8/1.8);
    }

    @Test void sampleSizePostGcReimportsPrintedPAndWeight() throws IOException {
        String a = input("x A C - .123456789 100.126 - .34128 +");
        String b = input("y A C + .2 240 - .2 +");
        Path out = run(0,"samplesize",a,b,"--post-gc","2");
        var x = primary(out).get("x");
        number(x,"Weight",100.126);
        number(x,"Zscore",-1.5404250099124495);
        number(x,"log10P",Math.log10(.123456789));
        var post = read(out,"post-gc.tsv","MarkerName").get("x");
        // -Phi^{-1}(1 - 0.1235/2) / sqrt(2). The raw P would give -1.0892449704.
        number(post,"Zscore",-1.089119555090329);
        number(post,"Weight",100.13);
        number(post,"Freq1",.3413);
        number(post,"FreqSE",0);
        assertEquals("-",post.get("Direction"));
    }

    @Test void missingCohortSkipsWholeAnalysis() throws IOException {
        run(3,"stderr",input(ROW),temp.resolve("missing.tsv").toString());
    }

    @Test void rejectsDoubleCountingAndIncompatibleAlleles() throws IOException {
        String a = input(ROW);
        run(2,"stderr",a,a);
        run(2,"stderr",a,input("y A C .2 - 100 .1 - +",ROW,ROW));
        run(2,"stderr",a,input("x A G .2 - 100 .1 - +"));
    }

    @Test void refusesInvalidLateRowsAndMixedFrequencyAvailability() throws IOException {
        String a = input(ROW);
        for (String invalid : List.of("y A C NaN - 100 .1 - +", "y A C .2 - 100 0 - +",
                "y A C .2 - 0 .1 - +", "y A C .2 - 100 .1 .7 +",
                "y A C .2 - 100 .1 - ?", "y A C .2 - 100 .1 -"))
            run(2,"stderr",a,input(ROW,invalid),"--post-gc","1.2");
    }

    @Test void refusesUndefinedSignedStatisticsAndImpossibleControlFactors() throws IOException {
        String a = input("x A C + .01 100 - - +");
        run(2,"samplesize",a,input("x A C 0 .5 200 - - +"));
        run(2,"samplesize",a,input("x A C - 0 200 - - +"));
        String b = input("x A C - .3 200 - - +");
        run(2,"samplesize",a,b,"--gc","1,1,1");
        run(2,"samplesize",a,b,"--gc","0");
        run(2,"samplesize",a,b,"--post-gc","NaN");
    }

    @Test void preservesBothTailsAtOriginalRoundingBoundary() {
        double q = 1.1493087498053156;
        double exact = jdistlib.ChiSquare.cumulative(q,1,false,true)/Math.log(10);
        double historical = MetalPooling.comparisonLogP(q,1);
        assertEquals(-0.5471500034965426,exact,1e-14);
        assertEquals("-0.5472",String.format(Locale.ROOT,"%.4g",exact));
        assertEquals("-0.5471",String.format(Locale.ROOT,"%.4g",historical));
        assertEquals(0.0,MetalPooling.comparisonLogP(1e-8,1));
    }

    @Test void sourceTailUnderflowIsExplicitAndAccurateTailRemains() throws IOException {
        var out = run(0,"stderr",input("x - - 40 - 50 1 - +"),input("x - - -40 - 50 1 - +"));
        var row = primary(out).get("x");
        number(row,"HetChiSq",3200);
        assertTrue(Double.parseDouble(row.get("log10HetP")) < -690);
        assertEquals("NA",row.get("metalLog10HetP"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("underflow"));
    }

    @Test void preservesExtremesWhenPostGcWouldLosePrecision() throws IOException {
        String s = input("x A G 1e-13 - 200 1e-13 - +");
        number(primary(run(0,"stderr",s)).get("x"),"Zscore",1);
        run(2,"stderr",s,"--post-gc","1.2");
        run(2,"samplesize",input("x A G + .5 .0004 - - +"),"--post-gc","auto");
    }

    @Test void rejectsAmbiguousCaseVariantsAndMixedUnits() throws IOException {
        run(2,"stderr",input(ROW),input("X A C .2 - 100 .1 - +"));
        run(2,"stderr",input(ROW),input("g - - .2 - 100 .1 - +"));
        run(2,"stderr",input("x - - .2 - 100 .1 - -"));
        run(2,"stderr",input("x A C .2 - 100 .1 1.2 +"));
    }

    @Test void acceptsGzipAndReportsPalindromicAlleles() throws IOException {
        Path source = Path.of(input("p A T .2 - 100 .1 .2 +"));
        Path gz = temp.resolve("summary.tsv.gz");
        try (var zip = new java.util.zip.GZIPOutputStream(Files.newOutputStream(gz))) {
            Files.copy(source,zip);
        }
        Path out = run(0,"stderr",gz.toString(),"--gc","0.8");
        number(primary(out).get("p"),"StdErr",.1);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Palindromic"));
        number(read(out,"control.tsv","study").get("1"),"applied_lambda",1);
    }

    @Test void refusesExistingOutputWithoutReplacingIt() throws IOException {
        Path out = Files.createDirectory(temp.resolve("already there"));
        Path retained = Files.writeString(out.resolve("primary.tsv"),"prior result");
        invoke(2,out,"stderr",input(ROW),input("x A C .1 - 100 .2 - +"));
        assertEquals("prior result",Files.readString(retained));
    }
}
