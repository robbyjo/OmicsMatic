/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

/** Independent arithmetic and admission tests for sequential sample-overlap correction. */
class MetalOverlapTest {
    @TempDir Path temp;
    private static final String HEAD = "MARKER\tALLELE1\tALLELE2\tEFFECT\tPVALUE\tN\tSTDERR\tFREQ\tSTRAND";
    private static final String COUNTS = HEAD.replace("\tN\t","\tCASES\tCONTROLS\t");
    private static final String X = "x A C + .05 1000 - - +";
    private static final double Z05 = 1.959963984540054;
    private static final double Z50 = .6744897501960817;

    private String study(String header, String... rows) throws IOException {
        var data = new StringBuilder(header).append('\n');
        for (String row : rows) data.append(row.replace(' ','\t')).append('\n');
        return Files.writeString(Files.createTempFile(temp,"table ", ".tsv"),data).toString();
    }

    private Path run(int expected, String scheme, String... options) {
        Path out = temp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("--scheme",scheme,"--inputs"));
        args.addAll(List.of(options));
        args.addAll(List.of("--out",out.toString()));
        var buffer = new ByteArrayOutputStream();
        try (var stream = new PrintStream(buffer,true,UTF_8)) {
            assertEquals(expected,MetalNative.run(args.toArray(String[]::new),stream,stream),buffer::toString);
        }
        if (expected!=0) {
            String log = buffer.toString(UTF_8);
            assertTrue(log.contains(expected==3 ? "SKIP3" : "FAIL2"),log);
            for (String name : List.of("primary","overlap","downstream","post-gc"))
                assertFalse(Files.exists(out.resolve(name+".tsv")),name);
        }
        return out;
    }

    private static List<Map<String,String>> read(Path out, String name) throws IOException {
        var lines = Files.readAllLines(out.resolve(name+".tsv"));
        var names = lines.get(0).split("\t",-1);
        var rows = new ArrayList<Map<String,String>>();
        for (String line : lines.subList(1,lines.size())) {
            var values = line.split("\t",-1);
            assertEquals(names.length,values.length,line);
            var row = new HashMap<String,String>();
            for (int i=0; i<names.length; i++) assertNull(row.put(names[i],values[i]));
            rows.add(row);
        }
        return rows;
    }

    private static Map<String,String> row(Path out, String table, String marker) throws IOException {
        var hits = read(out,table).stream().filter(r -> marker.equals(r.get("MarkerName"))).toList();
        assertEquals(1,hits.size(),marker);
        return hits.get(0);
    }

    private static double value(Map<String,String> row, String key) {
        assertNotNull(row.get(key),key);
        return Double.parseDouble(row.get(key));
    }

    private static void number(Map<String,String> row, String key, double expected) {
        assertEquals(expected,value(row,key),1e-10*Math.max(1,Math.abs(expected)),key);
    }

    private static double rho(Path out, int study, int lower, int shared, int fitted) throws IOException {
        var hits = read(out,"overlap").stream()
                .filter(r -> value(r,"study")==study && value(r,"lower_weight")==lower).toList();
        assertEquals(1,hits.size(),hits::toString);
        var bin = hits.get(0);
        number(bin,"upper_weight",lower+1000);
        number(bin,"markers",shared);
        number(bin,"fitted",fitted);
        return value(bin,"rho");
    }

    // Eight neutral pairs, six concordant and two discordant after reversing the second allele order.
    // The target exceeds the fit cutoff but must still receive the estimated correction.
    private String correlated(boolean second) throws IOException {
        List<String> rows = new ArrayList<>();
        for (int i=0; i<8; i++) {
            boolean positive = i%2==0;
            if (second && i<6) positive = !positive;
            rows.add("fit"+i+(second ? " C A " : " A C ")+(positive ? "+" : "-")
                    +" .5 1000 - "+(second ? ".7" : ".3")+" +");
        }
        rows.add(second ? "target C A + .5 1000 - .7 +" : "target A C + .05 1000 - .3 +");
        rows.add((second ? "onlyB" : "onlyA")+" A C + .5 1000 - .3 +");
        return study(HEAD,rows.toArray(String[]::new));
    }

    @Test void correctsAllSharedMarkersAndRetainsSourceFrequencyDenominator() throws IOException {
        Path out = run(0,"samplesize",correlated(false),correlated(true),"--overlap","on","--post-gc","1.1");
        double r = rho(out,2,2000,9,8);
        assertTrue(r>0 && r<1,"Expected a positive interior correlation, got "+r);
        double w = 2000+2000*r, n = 2000-1000*r;
        var x = row(out,"primary","target");
        number(x,"DeclaredN",2000);
        number(x,"N",n);
        number(x,"Weight",w);
        assertEquals("+-",x.get("Direction"));
        number(x,"Zscore",Math.sqrt(1000)*(Z05-Z50)/Math.sqrt(w));
        double predicted = 1000*(Z05-Z50)/w;
        number(x,"HetChiSq",Math.pow(Z05-predicted,2)+Math.pow(-Z50-predicted,2));
        number(x,"HetDf",1);
        double f = 600/w;
        number(x,"Freq1",f);
        number(x,"FreqSE",Math.sqrt(180/w-f*f));
        number(x,"MinFreq",.3);
        number(x,"MaxFreq",.3);
        var post = row(out,"post-gc","target");
        assertFalse(post.containsKey("N"));
        number(post,"Weight",Math.rint(n*100)/100);
        number(post,"DeclaredN",2000);
        assertEquals("NA",post.get("HetChiSq"));
        for (String key : List.of("onlyA","onlyB")) {
            var single = row(out,"primary",key);
            number(single,"N",1000);
            number(single,"Weight",1000);
            number(single,"DeclaredN",1000);
            number(single,"Freq1",.3);
            number(single,"HetDf",0);
        }
    }

    @Test void thirdStudyUsesCorrectedSampleSizeForBinsAndKeepsEarlierAdjustment() throws IOException {
        String c = study(HEAD,"target A C + .05 1000 - .3 +");
        var out = run(0,"samplesize",correlated(false),correlated(true),c,"--overlap","on");
        double first = rho(out,2,2000,9,8);
        assertTrue(first>0 && first<1);
        // The raw N sum is 3000. Subtracting previous shared participants moves this to [2000,3000).
        assertEquals(0,rho(out,3,2000,1,0));
        var x = row(out,"primary","target");
        number(x,"N",3000-1000*first);
        number(x,"Weight",3000+2000*first);
        number(x,"DeclaredN",3000);
        assertEquals("+-+",x.get("Direction"));
        number(x,"Zscore",Math.sqrt(1000)*(2*Z05-Z50)/Math.sqrt(3000+2000*first));
        var missing = row(out,"primary","fit0");
        assertEquals("++?",missing.get("Direction"));
        number(missing,"N",2000-1000*first);
        number(missing,"Weight",2000+2000*first);
    }

    @Test void downstreamExclusionDoesNotAlterOverlapFitOrPrimaryTable() throws IOException {
        String a = correlated(false), b = correlated(true);
        var unfiltered = run(0,"samplesize",a,b,"--overlap","on");
        var filtered = run(0,"samplesize",a,b,"--overlap","on","--exclude-singletons-from","2");
        for (String table : List.of("overlap","primary"))
            assertEquals(read(unfiltered,table),read(filtered,table),table);
        var survivors = read(filtered,"primary").stream()
                .filter(r -> !r.get("MarkerName").equals("onlyB")).toList();
        assertEquals(10,survivors.size());
        assertEquals(survivors,read(filtered,"downstream"));
        assertEquals("?+",row(filtered,"primary","onlyB").get("Direction"));
        assertEquals("+?",row(filtered,"downstream","onlyA").get("Direction"));
        var reordered = run(0,"samplesize",b,a,"--overlap","on","--exclude-singletons-from","1");
        assertEquals("-+",row(reordered,"downstream","target").get("Direction"));
        assertEquals("?+",row(reordered,"downstream","onlyA").get("Direction"));
        assertTrue(read(reordered,"downstream").stream().noneMatch(r -> r.get("MarkerName").equals("onlyB")));
    }

    @Test void appliesInputControlBeforeChoosingEligiblePairs() throws IOException {
        var out = run(0,"samplesize",correlated(false),correlated(true),"--gc","4,1",
                "--overlap","on","--z-cutoff","1");
        // 1.95996 / sqrt(4) is now below the overlap cutoff.
        double r = rho(out,2,2000,9,9);
        var target = row(out,"primary","target");
        number(target,"Zscore",Math.sqrt(1000)*(Z05/2-Z50)/Math.sqrt(2000+2000*r));
        number(target,"DeclaredN",2000);
    }

    @Test void emptyTruncationSamplesWarnAndLeaveWeightsUnadjusted() throws IOException {
        String a = study(HEAD,"x A C + .05 499.75 - - +","y A C + .05 500 - - +");
        String b = study(HEAD,"x A C - .05 500 - - +","y A C + .05 500 - - +");
        var out = run(0,"samplesize",a,b,"--overlap","on","--z-cutoff",".25");
        assertEquals(2,read(out,"overlap").size());
        assertEquals(0,rho(out,2,0,1,0));
        assertEquals(0,rho(out,2,1000,1,0));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT).contains("overlap"));
        for (String k : List.of("N","Weight","DeclaredN"))
            number(row(out,"primary","x"),k,999.75);
    }

    @Test void effectiveSamplesUseTwiceHarmonicMeanForReportedP077Cohorts() throws IOException {
        // Cohort totals test the arithmetic only. Historical per-marker counts and input order are unknown.
        var out = run(0,"samplesize",
                study(COUNTS,"x A C + .05 5038 412301 - - +"),
                study(COUNTS,"x A C + .05 12398 487930 - - +"),
                study(COUNTS,"x A C + .05 14451 398544 - - +"),
                study(COUNTS,"x A C + .05 13765 640102 - - +"),
                "--overlap","on","--z-cutoff",".1");
        double[] weights = {19908.730676979627,48363.12291137014,55781.39535829732,53900.89440207259};
        double n = Arrays.stream(weights).sum();
        var x = row(out,"primary","x");
        for (String field : List.of("N","DeclaredN","Weight")) number(x,field,n);
        number(x,"Zscore",Z05*Arrays.stream(weights).map(Math::sqrt).sum()/Math.sqrt(n));
        assertEquals(0,rho(out,2,68000,1,0));
        assertEquals(0,rho(out,3,124000,1,0));
        assertEquals(0,rho(out,4,177000,1,0));
    }

    private static final String FREQ = "MARKER\tALLELE1\tALLELE2\tFREQ\tSTRAND";

    @Test void fillsMissingFrequencyByAlignedAllelesWithoutOverwritingObservedValues() throws IOException {
        String a=study(HEAD,"x A C + .05 1000 - .2 +","y A C + .05 100 - .7 +");
        String b=study(HEAD,"x C A - .05 1000 - - +","y A C + .05 100 - .5 +");
        String map=study(FREQ,"x G T .6 +","y A C .9 +");
        var out=run(0,"samplesize",a,b,"--frequency-map",map,"--frequency-study","2","--overlap","on");
        var x=row(out,"primary","x");
        number(x,"Freq1",.3);
        number(x,"MinFreq",.2);
        number(x,"MaxFreq",.4);
        number(row(out,"primary","y"),"Freq1",.6);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Filled 1 missing"));
    }

    @Test void rejectsMissingAmbiguousOrIncompatibleReferenceData() throws IOException {
        String a=study(HEAD,"x A C + .05 500 - .1 +");
        String b=study(HEAD,X);
        for (String map : List.of(study(FREQ,"y A C .4 +"),study(FREQ,"x A C .4 +","x A C .4 +"),
                study(FREQ,"x A C -.01 +"),study(FREQ,"x A T .4 +"),study(FREQ,"x A C .4 ?")))
            run(2,"samplesize",a,b,"--frequency-map",map,"--frequency-study","2");
        run(3,"samplesize",a,b,"--frequency-map",temp.resolve("missing.tsv").toString(),"--frequency-study","2");
        run(2,"samplesize",a,b,"--frequency-study","2");
        run(2,"samplesize",a,b,"--frequency-map",study(FREQ,"x A C .4 +"));
        run(2,"samplesize",a,b,"--frequency-map",study(FREQ,"x A C .4 +"),"--frequency-study","3");
    }

    @Test void matchesIndependentTruncatedLikelihoodAndClampsNegativeEstimate() throws IOException {
        var positive = new MetalOverlap.Bin();
        var negative = new MetalOverlap.Bin();
        for (double[] pair : new double[][]{{.1,.8},{.2,.7},{.8,.5},{.4,-.2}}) {
            positive.add(pair[0],pair[1]);
            negative.add(pair[0],-pair[1]);
        }
        assertEquals(.78174192337,positive.fit(1),2e-6);
        assertEquals(0,negative.fit(1));
    }

    @Test void singularZeroPairIsWarnedAndReproducesEndpoint() throws IOException {
        String a = study(HEAD,"x A C 0 1 1000 - - +");
        String b = study(HEAD,"x A C 0 1 1000 - - +");
        Path out=run(0,"samplesize",a,b,"--overlap","on");
        assertEquals(1,rho(out,2,2000,1,1));
        number(row(out,"primary","x"),"N",1000);
        number(row(out,"primary","x"),"Weight",4000);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("boundary"));
    }

    @Test void rejectsInvalidCountFieldsAndWrongScheme() throws IOException {
        String a = study(COUNTS,"x A C + .05 10 20 - - +");
        for (String invalid : List.of("0 20","20 0","1.5 20","10 -5","10 NaN","10"))
            run(2,"samplesize",a,study(COUNTS,"x A C + .05 "+invalid+" - - +"),"--overlap","on");
        run(2,"stderr",study(COUNTS,"x A C .2 - 10 20 .1 - +"));
    }

    @Test void rejectsUnusableOverlapRequestsAndMissingStudies() throws IOException {
        String a = study(HEAD,X), b = study(HEAD,X);
        run(2,"samplesize",a,"--overlap","on");
        run(2,"samplesize",a,study(HEAD,"other A C + .05 1000 - - +"),"--overlap","on");
        run(2,"samplesize",a,b,"--z-cutoff","1");
        run(2,"samplesize",a,b,"--overlap","off","--z-cutoff","1");
        for (String cutoff : List.of("0","-.01","NaN","Infinity"))
            run(2,"samplesize",a,b,"--overlap","on","--z-cutoff",cutoff);
        for (String index : List.of("0","3","1.5"))
            run(2,"samplesize",a,b,"--overlap","on","--exclude-singletons-from",index);
        run(2,"stderr",study(HEAD,"x A C 1 - 10 .1 - +"),study(HEAD,"x A C 1 - 20 .1 - +"),"--overlap","on");
        run(3,"samplesize",a,temp.resolve("missing.tsv").toString(),"--overlap","on");
    }
}
