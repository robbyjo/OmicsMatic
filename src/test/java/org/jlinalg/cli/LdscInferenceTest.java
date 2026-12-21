/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class LdscInferenceTest {
    @TempDir Path dir;
    private static final String SCREEN = "ID H2_Z COV_P";
    private static final String FIT = "ID FAMILY RATIO SE";
    private static final String DELTA = "ID FAMILY ADJUSTED_H2 ADJUSTED_SE BASE_H2 BASE_SE COV";
    private static final String TAIL = "ID FAMILY TEST ESTIMATE SE REPORTED_P REPORTED_FDR";
    private static final String AUDIT = "ID FAMILY GROUP PROP_SNPS PROP_H2 ENRICHMENT";
    private static final String REP = "FAMILY GROUP REPLICATE ENRICHMENT";

    private Path table(String header,String... rows) throws IOException {
        StringJoiner text = new StringJoiner("\n","","\n").add(header);
        for (String row : rows) text.add(row);
        return Files.writeString(Files.createTempFile(dir,"table with spaces ",".tsv"),text.toString().replace(' ','\t'));
    }

    private Path run(int expected,String profile,Path table,String... extras) throws IOException {
        var output = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("ldsc-tools","inference","--profile",profile,"--input",table.toString(),
                "--out",output.toString()));
        args.addAll(List.of(extras));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected,JLinAlgCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertTrue(Files.exists(output.resolve("WARNINGS.md")));
        assertEquals(expected==0 && !profile.equals("p203"),Files.exists(output.resolve("decisions.tsv")));
        assertEquals(expected==0 && profile.equals("p203"),Files.exists(output.resolve("welch.tsv")));
        if (expected!=0) assertTrue(log.toString(UTF_8).contains(expected==3 ? "SKIP3" : "FAIL2"));
        return output;
    }

    private List<String> field(Path result,String name,String column) throws IOException {
        List<String> lines = Files.readAllLines(result.resolve(name+".tsv"));
        int index = Arrays.asList(lines.get(0).split("\t")).indexOf(column);
        return lines.stream().skip(1).map(line -> line.split("\t",-1)[index]).toList();
    }

    private double first(Path result,String name,String column) throws IOException {
        return Double.parseDouble(field(result,name,column).get(0));
    }

    @Test void denominatorsAreThresholdSpecificAndStrict() throws IOException {
        var out = run(0,"p131",table(SCREEN,"a 7 .01","b 8 .025","c 9 .02","d 4 0"),"--complete","true");
        assertEquals(List.of("2","2","2","2","3","3","3","3"),field(out,"decisions","TESTS"));
        assertEquals(List.of("EXCLUDE","EXCLUDE","INCLUDE","EXCLUDE","INCLUDE","EXCLUDE","EXCLUDE","EXCLUDE"),
                field(out,"decisions","Decision"));
    }

    @Test void screenedMissingPStillCounts() throws IOException {
        var out = run(0,"p131",table(SCREEN,"a 8 .026","b 8 NA","c 6 NA"),"--complete","true");
        assertEquals(List.of("EXCLUDE","SKIP","EXCLUDE","EXCLUDE","SKIP","SKIP"),
                field(out,"decisions","Decision"));
        assertEquals("2",field(out,"decisions","TESTS").get(0));
    }

    @Test void unknownZWithholdsFamilyAndNoQualifiersIsValid() throws IOException {
        var out = run(0,"p131",table(SCREEN,"a NA .01","b 9 .02","c 2 .02"),"--complete","true");
        assertEquals(List.of("SKIP","SKIP","EXCLUDE","SKIP","SKIP","EXCLUDE"),field(out,"decisions","Decision"));
        assertEquals(Set.of("NA"),new HashSet<>(field(out,"decisions","THRESHOLD")));
        var zero = run(0,"p131",table(SCREEN,"a -2 .01"),"--complete","true");
        assertEquals(List.of("0","0"),field(zero,"decisions","TESTS"));
        assertEquals(List.of("NA","NA"),field(zero,"decisions","THRESHOLD"));
    }

    @Test void adjustmentRequiresCompleteInput() throws IOException {
        run(3,"p131",table(SCREEN,"a 10 .01"));
        run(3,"p140",table(FIT,"a x 1 .1"),"--adjustment","bh-computed");
        run(3,"r040",table(TAIL,"a x h2 1 .1 .1 .1"),"--adjustment","bh-reported","--complete","false");
        run(3,"p140",dir.resolve("absent"));
        run(2,"p140",table(FIT,"a x 1 .1"),"--adjustment","reported");
    }

    @Test void ratioScalarAndFamilyDiffer() throws IOException {
        var t = table(FIT,"a A .8 .1","b A 1 .1","c B .8 .1");
        var out = run(0,"p140",t);
        assertEquals(2,first(out,"decisions","Z"),1e-14);
        assertEquals(.0455002638963584,first(out,"decisions","P"),1e-14);
        assertEquals(field(out,"decisions","P"),field(out,"decisions","ADJUSTED"));
        assertEquals(List.of("INCLUDE","EXCLUDE","INCLUDE"),field(out,"decisions","Decision"));
        var bh = run(0,"p140",t,"--adjustment","bh-computed","--complete","true");
        assertEquals(List.of("EXCLUDE","EXCLUDE","INCLUDE"),field(bh,"decisions","Decision"));
        assertEquals(2*first(out,"decisions","P"),first(bh,"decisions","ADJUSTED"),1e-14);
    }

    @Test void ratioUsesSamplingCovariance() throws IOException {
        var out = run(0,"p140-delta",table(DELTA,"a fam .4 .08 .5 .1 .004","b fam .4 .08 .5 .1 0"));
        assertEquals(.8,first(out,"decisions","RATIO"),1e-14);
        assertEquals(.16,first(out,"decisions","SE"),1e-14);
        assertEquals(.16*Math.sqrt(2),Double.parseDouble(field(out,"decisions","SE").get(1)),1e-14);
        assertEquals(1.25,first(out,"decisions","Z"),1e-14);
    }

    @Test void noInventedIndependenceOrSingularTest() throws IOException {
        var out = run(0,"p140-delta",table(DELTA,"a f 1 1 1 1 NA","b f 1 1 0 1 0","c f 1 1 1 1 1"));
        assertEquals(List.of("MISSING_COVARIANCE","ZERO_DENOMINATOR","ZERO_RATIO_SE"),field(out,"decisions","Reason"));
        assertEquals(Set.of("SKIP"),new HashSet<>(field(out,"decisions","Decision")));
        run(2,"p140-delta",table(DELTA,"a f 1 .1 1 .1 .02"));
    }

    @Test void oneSidedNegativeEffectsAndTwoSidedRg() throws IOException {
        var t = table(TAIL,"a g h2 -2 1 .977 .05","b h ratio 2 1 .0228 .04","c s rg -2 1 .0455 .0455");
        var out = run(0,"r040",t);
        var p = field(out,"decisions","P").stream().mapToDouble(Double::parseDouble).toArray();
        assertArrayEquals(new double[]{.977249868051821,.022750131948179,.045500263896358},p,1e-13);
        assertEquals(List.of("EXCLUDE","INCLUDE","INCLUDE"),field(out,"decisions","Decision"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("outside"));
    }

    @Test void reportedValuesKeptAndRoundingConflictVisible() throws IOException {
        var out = run(0,"r040",table(TAIL,"a X rg .500 .100 .150 .900","b X h2 .200 .100 .0228 .040"));
        assertEquals(List.of("CONFLICT","COMPATIBLE"),field(out,"decisions","PRECISION"));
        assertEquals(List.of("EXCLUDE","INCLUDE"),field(out,"decisions","Decision"));
        assertEquals(List.of(".150",".0228"),field(out,"decisions","REPORTED_P"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("CONFLICT"));
    }

    @Test void tiesAndMissingTestsDoNotShrinkBhFamily() throws IOException {
        var t = table(TAIL,"a X h2 1 1 .02 .2","b X h2 1 1 .02 .2","c X h2 1 1 .2 .2",
                "d Y h2 1 1 .001 .2","e Y h2 1 1 NA .2");
        var out = run(0,"r040",t,"--complete","true","--adjustment","bh-reported");
        assertEquals(List.of("0.03","0.03","0.2","NA","NA"),field(out,"decisions","ADJUSTED"));
        assertEquals(List.of("INCLUDE","INCLUDE","EXCLUDE","SKIP","SKIP"),field(out,"decisions","Decision"));
    }

    @Test void keepLogTailAndDistinguishMissingFdr() throws IOException {
        var t = table(TAIL,"a X rg 1 .02 NA NA");
        var out = run(0,"r040",t);
        assertEquals("SKIP",field(out,"decisions","Decision").get(0));
        assertEquals(0,first(out,"decisions","P"));
        assertEquals(544.66530586633,first(out,"decisions","NEG_LOG10_P"),1e-9);
        var computed = run(0,"r040",t,"--adjustment","bh-computed","--complete","true");
        assertEquals("INCLUDE",field(computed,"decisions","Decision").get(0));
    }

    @Test void invalidEstimatesAndHeadersFailAtomically() throws IOException {
        run(2,"r040",table(TAIL,"a X rg .3 .1 .003 .01","b X rg 1 0 .001 .2"));
        run(2,"r040",table(TAIL,"a X rg .2 .1 .1 1.01"));
        run(2,"r040",table(TAIL,"a X missing .2 .1 .1 .2"));
        run(2,"p131",table(SCREEN,"a 9 0","a 7 .1"),"--complete","true");
        run(2,"p140",table("ID FAMILY RATIO SD","a X 3 .1"));
        run(2,"p140",table(FIT,"a X NaN .1"));
    }

    @Test void incompleteWelchSummaryAndConflict() throws IOException {
        var t = table(AUDIT,"s A a .5 .5 1","t A b .5 .75 2","u B a NA .5 1");
        var out = run(0,"p203",t);
        assertEquals(List.of("OK","CONFLICT","SKIP"),field(out,"audit","Status"));
        assertEquals(List.of("MISSING_REPLICATES","MISSING_REPLICATES"),field(out,"welch","Reason"));
        var reps = table(REP,"A a aa 1","A a ab 2","A b ac 1","A b ad 3");
        out = run(0,"p203",t,"--replicates",reps.toString());
        assertEquals("CONFLICT",field(out,"welch","Reason").get(0));
    }

    @Test void welchUnequalVarianceAndRepeatedIds() throws IOException {
        var t = table(AUDIT,"s A a .5 .5 1","t A b .5 1 2");
        var reps = table(REP,"A a u 0","A a v 1","A a w 2","A b x 1","A b y 3");
        var out = run(0,"p203",t,"--replicates",reps.toString());
        assertEquals(-1,first(out,"welch","DIFFERENCE"),1e-14);
        assertEquals(-Math.sqrt(.75),first(out,"welch","T"),1e-14);
        assertEquals(32./19,first(out,"welch","DF"),1e-12);
        assertEquals("OK",field(out,"welch","Status").get(0));
        run(2,"p203",t,"--replicates",table(REP,"A a u 0","A b u 1").toString());
        run(3,"p203",t,"--replicates",dir.resolve("absent").toString());
    }

    @Test void noWelchClaimWithOneObservationOrZeroVariance() throws IOException {
        var t = table(AUDIT,"s A a .5 .5 1","t A b .5 1 2");
        var reps = table(REP,"A a u 1","A a v 1","A b x 2","A b y 2");
        var out = run(0,"p203",t,"--replicates",reps.toString());
        assertEquals("ZERO_VARIANCE",field(out,"welch","Reason").get(0));
        reps = table(REP,"A a u 1","A b v 2");
        out = run(0,"p203",t,"--replicates",reps.toString());
        assertEquals("TOO_FEW_REPLICATES",field(out,"welch","Reason").get(0));
    }
}
