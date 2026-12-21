/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

/** Study-specific marker decisions must preserve the appropriate pooling and control populations. */
class MetalEligibilityTest {
    @TempDir Path temp;
    private static final String HEADER = "MARKER ALLELE1 ALLELE2 EFFECT PVALUE N STDERR FREQ STRAND";
    private static final String X = "x A C .2 - 200 .1 .2 +";
    private static final String Y = "y A C .1 - 200 .1 .3 +";

    private String table(String header, String... rows) throws IOException {
        var data = new StringBuilder(header.replace(' ', '\t')).append('\n');
        for (String row : rows) data.append(row.replace(' ', '\t')).append('\n');
        return Files.writeString(Files.createTempFile(temp,"data ", ".tsv"),data).toString();
    }

    private String study(String... rows) throws IOException {
        return table(HEADER,rows);
    }

    private Path run(int expected, String profile, String... args) {
        Path out = temp.resolve(UUID.randomUUID().toString());
        var options = new ArrayList<>(List.of("--qc-profile",profile,"--out",out.toString()));
        if (!Arrays.asList(args).contains("--scheme")) options.addAll(List.of("--scheme","stderr"));
        options.add("--inputs");
        options.addAll(List.of(args));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes,true,UTF_8)) {
            int code = MetalNative.run(options.toArray(String[]::new),log,log);
            assertEquals(expected,code,bytes::toString);
        }
        if (expected != 0) {
            String log = bytes.toString(UTF_8);
            assertTrue(log.contains(expected == 3 ? "SKIP3" : "FAIL2"),log);
            for (String file : List.of("primary.tsv","post-gc.tsv","eligibility.tsv","downstream.tsv"))
                assertFalse(Files.exists(out.resolve(file)),file);
        }
        return out;
    }

    private static Map<String,Map<String,String>> read(Path out, String name, String key) throws IOException {
        List<String> lines = Files.readAllLines(out.resolve(name + ".tsv"));
        String[] columns = lines.get(0).split("\t",-1);
        assertTrue(Arrays.asList(columns).contains(key),name);
        Map<String,Map<String,String>> result = new LinkedHashMap<>();
        for (String line : lines.subList(1,lines.size())) {
            String[] fields = line.split("\t",-1);
            assertEquals(columns.length,fields.length,line);
            var row = new HashMap<String,String>();
            for (int i=0; i<columns.length; i++) assertNull(row.put(columns[i],fields[i]),columns[i]);
            assertNull(result.put(row.get(key),row),line);
        }
        return result;
    }

    private static void check(Path out, Map<String,String> expected) throws IOException {
        var eligibility = read(out,"eligibility","MarkerName");
        assertEquals(expected.keySet(),eligibility.keySet());
        var pooled = new HashSet<String>();
        var selected = new HashSet<String>();
        for (var entry : expected.entrySet()) {
            String marker = entry.getKey(), decision = entry.getValue();
            var row = eligibility.get(marker);
            assertEquals(decision,row.get("Decision"),marker);
            assertNotNull(row.get("Reasons"),marker);
            if (decision.equals("INCLUDE")) selected.add(marker);
            else assertFalse(row.get("Reasons").isBlank(),marker);
            if (!decision.equals("EXCLUDE_PRE")) pooled.add(marker);
        }
        assertEquals(pooled,read(out,"primary","MarkerName").keySet());
        assertEquals(selected,read(out,"downstream","MarkerName").keySet());
    }

    @Test void p130UsesOriginalDecimalMafAndAdmitsAllStudiesOfAnEligibleMarker() throws IOException {
        String a = study("lo A C .1 - 500 .1 0.01 +","hi C A .1 - 500 .1 .99 +",
                "both A C .2 - 200 .1 .005 +","lowMac A C .2 - 200 .1 .045 +");
        String b = study("lo C A .2 - 500 .1 .99 +","hi A C .2 - 500 .1 .01 +",
                "both C A -.4 - 200 .1 .955 +","lowMac C A .2 - 200 .1 .9975 +");
        String mac = table("MARKER MAC","both 20","lowMac 19","hi 20","lo 20");
        Path strict = run(0,"p130-methods",a,b,"--qc-table",mac);
        check(strict,Map.of("lo","EXCLUDE_PRE","hi","EXCLUDE_PRE","both","INCLUDE","lowMac","EXCLUDE_POST"));
        var pooled = read(strict,"primary","MarkerName").get("both");
        assertEquals("++",pooled.get("Direction"));
        assertEquals(.3,Double.parseDouble(pooled.get("Effect")),1e-12);
        assertEquals(400,Double.parseDouble(pooled.get("DeclaredN")),1e-12);
        Path inclusive = run(0,"p130-results",a,b,"--qc-table",mac);
        check(inclusive,Map.of("lo","INCLUDE","hi","INCLUDE","both","INCLUDE","lowMac","EXCLUDE_POST"));
    }

    @Test void p130FrequencySelectionPrecedesAutomaticGcButMacExclusionsFollowIt() throws IOException {
        String a = study("rare A C 10 - 200 1 .001 +","small A C 2 - 200 1 .2 +",
                "keep A C 1 - 200 1 .2 +","rare2 A C 12 - 200 1 .999 +");
        String b = study("rare A C 20 - 200 1 .001 +","small A C 3 - 200 1 .2 +",
                "keep A C 1 - 200 1 .2 +","rare2 A C 16 - 200 1 .999 +");
        Path out = run(0,"p130-methods",a,b,"--gc","auto","--qc-table",
                table("MARKER MAC","rare 1","rare2 1","small 19","keep 20"));
        check(out,Map.of("rare","EXCLUDE_PRE","rare2","EXCLUDE_PRE","small","EXCLUDE_POST","keep","INCLUDE"));
        var controls = read(out,"control","study");
        // Upper middle Z squared of the two pre-admitted rows, including the MAC 19 marker.
        assertEquals(4/.4549364,Double.parseDouble(controls.get("1").get("raw_lambda")),1e-10);
        assertEquals(9/.4549364,Double.parseDouble(controls.get("2").get("raw_lambda")),1e-10);
    }

    @Test void absentMacSkipsOnlyThatMarkerAndWarns() throws IOException {
        Path out = run(0,"p130-methods",study(X,Y),study(Y,X),"--qc-table",table("MARKER MAC","y 20"));
        check(out,Map.of("x","SKIP","y","INCLUDE"));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void p088UsesSuppliedPooledMafWithStrictThreshold() throws IOException {
        // Both markers have high input frequencies. Neither input is a substitute for the pooled MAF.
        Path out = run(0,"p088",study(X,Y),study(Y,X),"--qc-table",table("MARKER MAF","y .005001","x .005"));
        check(out,Map.of("x","EXCLUDE_POST","y","INCLUDE"));
    }

    @Test void p136RetainsReportedSingleCohortConventionAndFlagsUntestableQ() throws IOException {
        String a = study(X,Y,"het A C .37 - 200 .1 .2 +","single A C .2 - 200 .1 .2 +");
        String b = study(Y,X,"het A C -.37 - 200 .1 .2 +");
        // Q=27.38, df=1 gives a tail strictly between 5e-8 and 1e-6.
        Path out = run(0,"p136",a,b,"--qc-table",table("MARKER MAF",
                "x .001","y .000999","het .3","single .4"));
        check(out,Map.of("x","INCLUDE","y","EXCLUDE_POST","het","EXCLUDE_POST","single","INCLUDE"));
        var row = read(out,"eligibility","MarkerName").get("single");
        assertEquals("SINGLE_COHORT",row.get("Reasons"));
        assertEquals("NA",row.get("log10HetP"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SINGLE_COHORT"));
        assertEquals(27.38,Double.parseDouble(read(out,"primary","MarkerName").get("het").get("HetChiSq")),1e-10);
    }

    @Test void p162RequiresBothStrictMafAndInclusiveSampleCoverage() throws IOException {
        String z = "z A C .3 - 200 .1 .25 +";
        Path out = run(0,"p162",study(X,Y,z),study(Y,z,X),"--total-n","400","--qc-table",
                table("MARKER MAF N","z .010001 300","x .01 400","y .02 299"));
        check(out,Map.of("x","EXCLUDE_POST","y","EXCLUDE_POST","z","INCLUDE"));
    }

    @Test void p107CountsOnlyNamedMajorStudiesAndUsesItsOwnQThreshold() throws IOException {
        String a = study(X,"het A C .5 - 200 .1 .2 +");
        String b = study("border A C .37 - 200 .1 .3 +","het A C -.5 - 200 .1 .2 +");
        String c = study("border A C -.37 - 200 .1 .3 +");
        String d = study(X);
        // x occurs twice but only once in the first three studies. The second and third support border.
        Path out = run(0,"p107",a,b,c,d,"--major-studies","1,2,3");
        check(out,Map.of("x","EXCLUDE_POST","border","INCLUDE","het","EXCLUDE_POST"));
    }

    @Test void r034CountsContributingCohortsPerMarkerWithEitherExplicitScheme() throws IOException {
        for (String scheme : List.of("stderr","samplesize")) {
            String values = scheme.equals("stderr") ? " .2 - 200 .1 .2 +" : " + .3 200 - .2 +";
            var inputs = new ArrayList<String>();
            for (int i=0; i<7; i++) {
                String first = "seven A C" + values;
                inputs.add(i==6 ? study(first) : study(first,"six A C" + values));
            }
            inputs.addAll(List.of("--scheme",scheme));
            check(run(0,"r034",inputs.toArray(String[]::new)),Map.of("six","EXCLUDE_POST","seven","INCLUDE"));
        }
    }

    @Test void allMarkersCanFailWithoutPublishingInventedHits() throws IOException {
        Path pre = run(0,"p130-methods",study("x A C .1 - 200 .1 .001 +"),
                study("x A C .1 - 200 .1 .99 +"),"--qc-table",table("MARKER MAC","x 10"));
        check(pre,Map.of("x","EXCLUDE_PRE"));
        Path post = run(0,"p088",study(X),study(X),"--qc-table",table("MARKER MAF","x .005"));
        check(post,Map.of("x","EXCLUDE_POST"));
        for (Path path : List.of(pre,post)) assertFalse(Files.readString(path.resolve("WARNINGS.md")).isBlank());
    }

    @Test void lateDuplicateOrMismatchedAlleleCannotHideBehindFrequencyFiltering() throws IOException {
        String rare = "rare A C .2 - 200 .1 .001 +";
        String a = study(X,rare);
        String mac = table("MARKER MAC","x 100","rare 2");
        run(2,"p130-methods",a,study(X,"rare A G .2 - 200 .1 .001 +"),"--qc-table",mac);
        run(2,"p130-methods",a,study(X,rare,rare),"--qc-table",mac);
    }

    @Test void missingTableSkipsAndInvalidEvidenceFailsAtomically() throws IOException {
        String a = study(X,Y), b = study(Y,X);
        run(3,"p130-methods",a,b,"--qc-table",temp.resolve("absent.tsv").toString());
        run(2,"p130-results",a,b,"--qc-table",table("MARKER MAC","x 20","y -1"));
        run(2,"p088",a,b,"--qc-table",table("MARKER MAF","x .4","y NaN"));
        run(2,"p088",a,b,"--qc-table",table("MARKER MAF","x .4","y .2","x .1"));
        run(2,"p162",a,b,"--total-n","400","--qc-table",table("MARKER MAF N","x .4 300","y .3 2.1"));
    }

    private static final String SUMMARY = "MARKER COHORTS MAJOR MAX_MAF MAF MAC N LOG10_HET_P";

    private Path audit(int expected,String profile,String data,String... args) {
        Path out = temp.resolve(UUID.randomUUID().toString());
        var options = new ArrayList<>(List.of("--qc-profile",profile,"--qc-summary",data,"--out",out.toString()));
        options.addAll(List.of(args));
        var bytes = new ByteArrayOutputStream();
        try (var console = new PrintStream(bytes,true,UTF_8)) {
            assertEquals(expected,MetalNative.run(options.toArray(String[]::new),console,console),bytes::toString);
        }
        assertFalse(Files.exists(out.resolve("primary.tsv")));
        if (expected!=0) {
            assertFalse(Files.exists(out.resolve("eligibility.tsv")));
            assertFalse(Files.exists(out.resolve("downstream.tsv")));
            assertTrue(bytes.toString(UTF_8).contains(expected==3 ? "SKIP3" : "FAIL2"));
        }
        return out;
    }

    @Test void summaryAuditDoesNotRefitOrSilentlyCorrectSampleDenominators() throws IOException {
        String d = table(SUMMARY,"over - - - .1 - 102 -","low - - - .1 - 75 -",
                "ok - - - .1 - 76 -","rare - - - .010 - 76 -","absent - - - - - 76 -");
        Path out = audit(0,"p162",d,"--total-n","101");
        var rows = read(out,"eligibility","MarkerName");
        assertEquals("SKIP",rows.get("over").get("Decision"));
        assertEquals("N_EXCEEDS_TOTAL",rows.get("over").get("Reasons"));
        assertEquals("EXCLUDE_POST",rows.get("low").get("Decision"));
        assertEquals("EXCLUDE_POST",rows.get("rare").get("Decision"));
        assertEquals("SKIP",rows.get("absent").get("Decision"));
        assertEquals(Set.of("ok"),read(out,"downstream","MARKER").keySet());
    }

    @Test void summaryFlagsSingletonsAndRequiresActualHeterogeneityForMultipleStudies() throws IOException {
        String d = table(SUMMARY,"one 1 - - .001 - - 0","edge 2 - - .001 - - -6",
                "fail 2 - - .1 - - -6.000001","unknown 3 - - .1 - - -");
        Path out = audit(0,"p136",d);
        assertEquals(Set.of("one","edge"),read(out,"downstream","MARKER").keySet());
        assertEquals("SKIP",read(out,"eligibility","MarkerName").get("unknown").get("Decision"));
        assertEquals("SINGLE_COHORT",read(out,"eligibility","MarkerName").get("one").get("Reasons"));
    }

    @Test void summaryUsesExplicitMajorAndTotalCoverageAndExactMaf() throws IOException {
        String d = table(SUMMARY,"x 7 1 .010 - 20 - -7","y 6 2 .010000000000000001 - 20 - -7");
        assertEquals(Set.of("y"),read(audit(0,"p107",d),"downstream","MARKER").keySet());
        assertEquals(Set.of("x"),read(audit(0,"r034",d),"downstream","MARKER").keySet());
        assertEquals(Set.of("y"),read(audit(0,"p130-methods",d),"downstream","MARKER").keySet());
        assertEquals(Set.of("x","y"),read(audit(0,"p130-results",d),"downstream","MARKER").keySet());
    }

    @Test void summaryAuditRejectsIncompatibleModesAndMalformedLateRowsAtomically() throws IOException {
        String x = "x 2 2 .2 .2 5 100 -7";
        audit(2,"p107",table(SUMMARY,x,"y 1 2 - - - - -"));
        audit(2,"p107",table(SUMMARY,x,"y 2 2 - - - - 4"));
        audit(2,"p088",table(SUMMARY,x,x));
        audit(2,"p088",table(SUMMARY,x),"--inputs",study(X));
        audit(2,"p088",table(SUMMARY,x),"--post-gc","auto");
        audit(2,"p088",table(SUMMARY,x,"y - - - 0.501 - - -"));
        audit(3,"p088",temp.resolve("missing.tsv").toString());
    }
}
