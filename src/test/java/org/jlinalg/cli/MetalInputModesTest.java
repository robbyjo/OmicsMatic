/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.UUID;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

/** Signed statistics and forward-strand allele identities through pooling and refits. */
final class MetalInputModesTest {
    @TempDir Path temp;

    private static final String Z = "MARKER ALLELE1 ALLELE2 Z N FREQ STRAND";
    private static final String COUNTS = Z.replace(" N ", " CASES CONTROLS ");
    private static final String MAP = "MARKER ALLELE1 ALLELE2 FREQ STRAND";

    private String table(String header, String... rows) throws IOException {
        String text = header + "\n" + String.join("\n",rows) + "\n";
        return Files.writeString(Files.createTempFile(temp,"input-", ".tsv"),text.replace(' ','\t')).toString();
    }

    private Path run(int code, String scheme, String... options) throws IOException {
        Path dir = temp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("--scheme",scheme,"--out",dir.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log,true,UTF_8)) {
            assertEquals(code,MetalNative.run(args.toArray(String[]::new),console,console),log::toString);
        }
        if (code != 0) {
            assertTrue(log.toString(UTF_8).contains(code == 3 ? "SKIP3" : "FAIL2"),log::toString);
            if (Files.exists(dir)) {
                try (var files = Files.walk(dir)) {
                    assertEquals(List.of(),files.filter(f -> f.toString().endsWith(".tsv")).toList());
                }
            }
        }
        return dir;
    }

    private Path forwardZ(int code, String... options) throws IOException {
        var args = new ArrayList<>(List.of("--statistic","z","--alleles","forward","--inputs"));
        args.addAll(List.of(options));
        return run(code,"samplesize",args.toArray(String[]::new));
    }

    private static List<CSVRecord> rows(Path dir, String name) throws IOException {
        try (var table = PhmTables.open(dir.resolve(name + ".tsv"))) {
            return table.getRecords();
        }
    }

    private static CSVRecord marker(Path dir, String name, String id) throws IOException {
        var found = rows(dir,name).stream().filter(r -> r.get("MarkerName").equals(id)).toList();
        assertEquals(1,found.size(),id);
        return found.get(0);
    }

    private static void alleles(CSVRecord row, String first, String second) {
        assertEquals(first,row.get("Allele1"));
        assertEquals(second,row.get("Allele2"));
    }

    private static void number(CSVRecord row, String key, double expected) {
        assertEquals(expected,Double.parseDouble(row.get(key)),1e-11*Math.max(1,Math.abs(expected)),key);
    }

    @Test void alignsWholeAllelesAndCombinesEffectiveAndDeclaredSamples() throws IOException {
        String a = table(Z,"x GaC g -2 100 .75 +","y T G 4 100 .25 +");
        String b = table(COUNTS,"x G GAC 3 100 300 .5 +","y G T 1 100 100 .25 +");
        var out = forwardZ(0,a,b);
        var x = marker(out,"primary","x");
        alleles(x,"g","gac");
        assertEquals("++",x.get("Direction"));
        // 100 cases and 300 controls contribute N_eff = 300.
        double score = (20 + 3*Math.sqrt(300))/20;
        number(x,"DeclaredN",400);
        number(x,"Weight",400);
        number(x,"Zscore",score);
        number(x,"HetChiSq",13 - score*score);
        number(x,"Freq1",.4375);
        var y = marker(out,"primary","y");
        alleles(y,"g","t");
        assertEquals("-+",y.get("Direction"));
        number(y,"Zscore",(-40+Math.sqrt(200))/Math.sqrt(300));
        number(y,"Freq1",125.0/300);
    }

    @Test void preservesPositiveNegativeAndTinySignedScoresWithoutOrdinaryProbabilityRoundTrip() throws IOException {
        String a = table(Z,"pos A C 45 100 - +","neg A C -45 100 - +","tiny A C -1e-22 100 - +",
                "null A C 0 100 - +");
        Path out = run(0,"samplesize","--statistic","z","--inputs",a);
        for (String id : List.of("pos","neg")) {
            var row = marker(out,"primary",id);
            number(row,"Zscore",id.equals("pos") ? 45 : -45);
            // log10(erfc(45/sqrt(2))) using the normal-tail expansion.
            number(row,"log10P",-441.4746495816131);
        }
        var tiny = marker(out,"primary","tiny");
        assertEquals(-1e-22,Double.parseDouble(tiny.get("Zscore")),1e-35);
        assertEquals("-",tiny.get("Direction"));
        var zero = marker(out,"primary","null");
        assertEquals("0",zero.get("Direction"));
        number(zero,"log10P",0);
    }

    @Test void signedZMatchesLegacyPWithDefaultStrandHandlingAndStudyCorrection() throws IOException {
        String a = table(Z,"x A C 2 100 .3 +");
        String b = table(Z,"x G T 1 400 .7 -");
        String p = table(MetalNative.INPUT,"x A C + .04550026389635842 100 - .3 +");
        String q = table(MetalNative.INPUT,"x G T + .31731050786291415 400 - .7 -");
        Path scores = run(0,"samplesize","--statistic","z","--inputs",a,b,"--gc","4,1");
        Path legacy = run(0,"samplesize","--inputs",p,q,"--gc","4,1");
        var row = marker(scores,"primary","x");
        var ref = marker(legacy,"primary","x");
        alleles(row,"a","c");
        assertEquals("+-",row.get("Direction"));
        number(row,"Zscore",-10/Math.sqrt(500));
        for (String key : List.of("Zscore","Weight","Freq1","HetChiSq","HetISq","log10P","log10HetP"))
            number(row,key,Double.parseDouble(ref.get(key)));
    }

    @Test void signedZAloneAllowsNonAllelicUnits() throws IOException {
        String a = table(Z,"gene - - 1.25 200 - +");
        var row = marker(run(0,"samplesize","--statistic","z","--inputs",a),"primary","gene");
        alleles(row,"NA","NA");
        number(row,"Zscore",1.25);
    }

    @Test void forwardModeKeepsFullAllelesForStderrAndPostGc() throws IOException {
        String a = table(MetalNative.INPUT,"x TA T .4 - 500 .1 .8 +");
        String b = table(MetalNative.INPUT,"x T TA .2 - 250 .1 .4 +");
        var out = run(0,"stderr","--alleles","forward","--inputs",a,b,"--post-gc","4");
        var row = marker(out,"primary","x");
        alleles(row,"t","ta");
        assertEquals("-+",row.get("Direction"));
        number(row,"Effect",-.1);
        number(row,"Freq1",.3);
        var post = marker(out,"post-gc","x");
        alleles(post,"t","ta");
        number(post,"Effect",-.1);
        number(post,"Freq1",.3);
        number(post,"StdErr",2/Math.sqrt(200));
    }

    @Test void forwardModeAloneAcceptsSignedEffectsAndPValues() throws IOException {
        String a = table(MetalNative.INPUT,"x TTT AA - .04550026389635842 300 - .65 +");
        var row = marker(run(0,"samplesize","--alleles","forward","--inputs",a),"primary","x");
        alleles(row,"aa","ttt");
        number(row,"Zscore",2);
        number(row,"Freq1",.35);
    }

    @Test void retainsTenThousandBasesAndRejectsLongerAlleles() throws IOException {
        String longAllele = "A".repeat(10000);
        String valid = table(Z,"x A "+longAllele+" 1 20 - +");
        alleles(marker(forwardZ(0,valid),"primary","x"),"a","a".repeat(10000));
        forwardZ(2,table(Z,"x A "+longAllele+"G 1 20 - +"));
    }

    @Test void leaveOneOutReindexesFrequencyMapAndPreservesOmittedAlleles() throws IOException {
        String a = table(Z,"x T TA 2 100 .2 +","single ACT AG 1 100 .25 +");
        String b = table(Z,"x TA T 3 100 - +");
        String ref = table(MAP,"x ta t .7 +");
        String plan = table("analysis cohort file","Trait A "+Path.of(a).getFileName(),
                "Trait B "+Path.of(b).getFileName());
        Path out = run(0,"samplesize","--statistic","z","--alleles","forward","--cohorts",plan,
                "--leave-one-out","true","--frequency-map",ref,"--frequency-cohort","B");
        Path full = out.resolve("analysis-1/full"), first = out.resolve("analysis-1/panel-1");
        Path second = out.resolve("analysis-1/panel-2");
        var x = marker(full,"primary","x");
        alleles(x,"t","ta");
        number(x,"Freq1",.25);
        number(x,"Zscore",-1/Math.sqrt(2));
        number(marker(first,"primary","x"),"Freq1",.3);
        number(marker(second,"primary","x"),"Freq1",.2);
        var contrast = marker(second,"comparison","x");
        alleles(contrast,"t","ta");
        number(contrast,"retained_z",2);
        assertEquals("true",contrast.get("sign_change"));
        var removed = marker(first,"comparison","single");
        assertEquals("OMITTED_ONLY",removed.get("status"));
        alleles(removed,"act","ag");
    }

    @Test void overlapUsesOrientedScoresAndFiltersOnlyTheDownstreamCopy() throws IOException {
        var left = new ArrayList<String>();
        var right = new ArrayList<String>();
        for (int i = 0; i < 8; i++) {
            double z = i%2==0 ? .6744897501960817 : -.6744897501960817;
            left.add("m"+i+" G GAC "+z+" 1000 .25 +");
            right.add("m"+i+" GAC G "+(i<6 ? -z : z)+" 1000 .75 +");
        }
        left.add("target G GAC 2 1000 .25 +");
        right.add("target GAC G .5 1000 .75 +");
        right.add("private T TA 3 1000 .15 +");
        Path out = forwardZ(0,table(Z,left.toArray(String[]::new)),table(Z,right.toArray(String[]::new)),
                "--overlap","on","--exclude-singletons-from","2","--post-gc","1.1");
        var bins = rows(out,"overlap");
        assertEquals(1,bins.size());
        var bin = bins.get(0);
        number(bin,"markers",9);
        number(bin,"fitted",8);
        double rho = Double.parseDouble(bin.get("rho"));
        assertTrue(rho>0 && rho<1);
        var x = marker(out,"downstream","target");
        alleles(x,"g","gac");
        number(x,"Weight",2000*(1+rho));
        number(x,"N",2000-1000*rho);
        number(x,"Zscore",1.5/Math.sqrt(2*(1+rho)));
        assertEquals(9,rows(out,"downstream").size());
        for (String file : List.of("primary","post-gc")) {
            alleles(marker(out,file,"private"),"t","ta");
            alleles(marker(out,file,"target"),"g","gac");
        }
    }

    @Test void identicalConcatenationsDoNotProveAlleleIdentity() throws IOException {
        String a = table(Z,"x A CG 1 100 - +");
        String b = table(Z,"x AC G 2 100 - +");
        forwardZ(2,a,b);
        forwardZ(2,a,"--frequency-map",table(MAP,"x AC G .24 +"),"--frequency-study","1");
    }

    @Test void defaultModeStillRejectsMultiBaseAllelesAndNeverInfersInputFormat() throws IOException {
        String ordinary = table(MetalNative.INPUT,"x G GAC + .5 100 - .2 +");
        String scores = table(Z,"x G GAC 2 100 .2 +");
        run(2,"samplesize","--inputs",ordinary);
        run(2,"samplesize","--statistic","z","--inputs",scores);
        run(2,"samplesize","--alleles","forward","--inputs",scores);
        forwardZ(2,ordinary);
    }

    @Test void refusesConflictingStatisticsOrUnknownModes() throws IOException {
        String a = table(MetalNative.INPUT,"x A C .2 - 100 .1 .2 +");
        run(2,"stderr","--statistic","z","--inputs",a);
        run(2,"stderr","--alleles","guess","--inputs",a);
        run(2,"samplesize","--statistic","other","--inputs",table(Z,"x A C 1 100 - +"));
    }

    @Test void doesNotInferComplementOrAcceptRepeatedMarkers() throws IOException {
        String a = table(Z,"x A C 1 100 - +");
        forwardZ(2,a,table(Z,"x G T 2 100 - +"));
        forwardZ(2,a,a);
        forwardZ(2,table(Z,"x A C 1 100 - +","x C A 2 100 - +"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"x GAC G .2 -","x GAC GAC .2 +","x GAC G .8 +\nx GAC G .8 +","x ACN G .2 +"})
    void mapUsesTheSameForwardAlleleChecks(String entry) throws IOException {
        forwardZ(2,table(Z,"x G GAC 3 100 - +"),"--frequency-map",table(MAP,entry),"--frequency-study","1");
    }

    @ParameterizedTest
    @ValueSource(strings = {"x T T 1 100 - +","x AA aa 1 100 - +","x AG N 1 100 - +","x - - 1 100 - +",
            "x  G 1 100 - +","x A C 1 100 - -","x T TA 1 100 - -","x G ,GA 1 100 - +",
            "x G <DEL> 1 100 - +","x G G* 1 100 - +","x G GA - 100 - +","x G GA NaN 100 - +",
            "x G GA Infinity 100 - +","x G GA 1e-400 100 - +","x G GA 1 0 - +","x G GA 1 -1 - +",
            "x G GA 1 100 1.1 +","x G GA 1 100 +","x G GA 1 100 - + extra"})
    void malformedLaterRowWithdrawsAllProducts(String invalid) throws IOException {
        forwardZ(2,table(Z,"first T TA -3 100 - +",invalid),"--post-gc","2");
    }

    @ParameterizedTest
    @ValueSource(strings = {"x A G 1 0 1 - +","x A G 1 5 .5 - +","x A G 1 5 0 - +","x A G 1 5 - +"})
    void enforcesCaseAndControlCounts(String invalid) throws IOException {
        forwardZ(2,table(COUNTS,invalid));
    }

    @ParameterizedTest
    @ValueSource(strings = {"MARKER ALLELE1 ALLELE2 N Z FREQ STRAND","MARKER ALLELE1 ALLELE2 Z N STRAND FREQ",
            "MARKER ALLELE1 ALLELE2 Z Z FREQ STRAND","MARKER ALLELE1 ALLELE2 Z N FREQ STRAND EXTRA"})
    void rejectsIncorrectHeaders(String header) throws IOException {
        forwardZ(2,table(header,"x T TA 1 10 .1 +"));
    }

    @Test void missingStudyOrReferenceSkipsRatherThanPublishingPartialResults() throws IOException {
        String valid = table(Z,"x G GAC -1 100 - +");
        String missing = temp.resolve("absent.tsv").toString();
        forwardZ(3,valid,missing);
        forwardZ(3,valid,"--frequency-map",missing,"--frequency-study","1");
    }
}
