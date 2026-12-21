/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class SmrScreenTest {
    @TempDir Path dir;
    private static final String SUMMARY = "ID FAMILY PROBE GENE P_SMR P_MULTI P_HEIDI NSNP TESTS ADJUSTED P_EMPIRICAL";
    private static final String SINGLE = "probeID ProbeChr Gene Probe_bp topSNP topSNP_chr topSNP_bp A1 A2 Freq "
            + "b_GWAS se_GWAS p_GWAS b_eQTL se_eQTL p_eQTL b_SMR se_SMR p_SMR p_HEIDI nsnp_HEIDI";
    private static final String MULTI = SINGLE.replace(" p_HEIDI"," p_SMR_multi p_HEIDI");
    private static final String DATA = "a 1 g 145 rs2 1 150 A C .25 .07 .01 1E-7 .5 .02 1E-12 .14 .03 ";

    private Path table(String header,String... rows) throws IOException {
        StringJoiner text = new StringJoiner("\n","","\n").add(header);
        for (String row : rows) text.add(row);
        return Files.writeString(Files.createTempFile(dir,"table with spaces ",".tsv"),text.toString().replace(' ','\t'));
    }

    private Path run(int expected,String profile,String kind,Path table,String... extras) throws IOException {
        var output = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("smr-screen","--profile",profile,kind,table.toString(),
                "--out",output.toString(),"--no-config","--no-log"));
        args.addAll(List.of(extras));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected,JLinAlgCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertTrue(Files.exists(output.resolve("WARNINGS.md")));
        assertEquals(expected==0,Files.exists(output.resolve("eligibility.tsv")));
        assertEquals(expected==0,Files.exists(output.resolve("selected.tsv")));
        if (expected!=0) assertTrue(log.toString(UTF_8).contains(expected==3 ? "SKIP3" : "FAIL2"));
        return output;
    }

    private Path summary(String profile,String... rows) throws IOException {
        return run(0,profile,"--summary",table(SUMMARY,rows));
    }

    private List<String> field(Path result,String column) throws IOException {
        List<String> lines = Files.readAllLines(result.resolve("eligibility.tsv"));
        int index = Arrays.asList(lines.get(0).split("\t")).indexOf(column);
        return lines.stream().skip(1).map(line -> line.split("\t",-1)[index]).toList();
    }

    private void decisions(Path out,String... expected) throws IOException {
        assertEquals(List.of(expected),field(out,"Decision"));
        assertEquals(1 + Arrays.stream(expected).filter("INCLUDE"::equals).count(),
                Files.readAllLines(out.resolve("selected.tsv")).size());
    }

    @Test void p107UsesPrintedMultiThresholdAndReportedSnpCount() throws IOException {
        var out = summary("p107",
                "a A t g 1 6.1199999999999999999e-6 .01000000000000001 4 - - -",
                "b B t g 0 6.12e-6 .4 4 - - -",
                "c C t g 0 1e-30 .01 4 - - -",
                "d D t g 0 1e-30 .4 3 - - -",
                "e E t g 0 1e-30 .4 NA - - -");
        decisions(out,"INCLUDE","EXCLUDE","EXCLUDE","EXCLUDE","SKIP");
        assertEquals("HEIDI_AT_CUTOFF",field(out,"Reasons").get(2));
        assertEquals("NSNP_LE_3",field(out,"Reasons").get(3));
    }

    @Test void rawResultsPreserveSourceAndChooseCorrectTest() throws IOException {
        var in = table(MULTI,DATA+"1 1e-33 0.21234 6");
        Path out = run(0,"p107","--input",in);
        decisions(out,"INCLUDE");
        assertEquals(Files.readAllLines(in),Files.readAllLines(out.resolve("selected.tsv")));
        decisions(run(0,"p183-single","--input",in,"--tests","14"),"EXCLUDE");
        decisions(run(0,"p183-multi","--input",in,"--tests","14"),"INCLUDE");
        run(2,"p107","--input",table(SINGLE,DATA+".1 .7 19"));
    }

    @Test void p072UsesReportedFdrAndAllowsHeidiEquality() throws IOException {
        var out = summary("p072","a f p g - .001 .05 4 - .049 -","b f q g - .001 .05 4 - .05 -",
                "c f r g - .001 .051 4 - - -");
        decisions(out,"INCLUDE","EXCLUDE","SKIP");
        assertEquals("REPORTED_FDR",field(out,"Method").get(0));
    }

    @Test void bhRequiresCompleteFamiliesAndPreservesTiesAndOrder() throws IOException {
        var in = table(SUMMARY,"a x z g - .2 .2 10 3 - -","b y t g - .05 .2 10 1 - -",
                "c x y g - .02 .2 10 3 - -","d x x g - .02 .2 10 3 - -");
        Path out = run(0,"p072","--summary",in,"--fdr","bh");
        decisions(out,"EXCLUDE","EXCLUDE","INCLUDE","INCLUDE");
        assertEquals(List.of("0.2","0.05","0.03","0.03"),field(out,"TestedP"));
        assertEquals(List.of("a","b","c","d"),field(out,"ID"));
        run(2,"p072","--summary",table(SUMMARY,"a x y g - .01 .07 4 2 - -"),"--fdr","bh");
        run(2,"p072","--summary",table(SUMMARY,"a x y g - - .07 4 1 - -"),"--fdr","bh");
    }

    @Test void p150UsesCohortDenominatorsAndNeverSubstitutesCountForHeidi() throws IOException {
        var out = summary("p150","a x p g .001 - .12 8 49 - -","b y p g .001 - .12 8 50 - -",
                "c x q g .0002 - NA 20 49 - -","d z r g .0002 - .12 20 - - -");
        decisions(out,"INCLUDE","EXCLUDE","SKIP","SKIP");
        assertEquals("MISSING",field(out,"HEIDI").get(2));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("2 skipped"));
    }

    @Test void p169UsesReportedCorrectionOrLocusCount() throws IOException {
        var out = summary("p169","a x NA g .02 - .5 - - .06 -","b y NA g .02 - .5 - 2 - -",
                "c z NA g NA - NA - - NA -");
        decisions(out,"EXCLUDE","INCLUDE","SKIP");
        assertEquals(List.of("REPORTED_ADJUSTED","BONFERRONI","BONFERRONI"),field(out,"Method"));
        run(2,"p169","--summary",table(SUMMARY,"a x NA g .02 - .5 - 2 .06 -"));
    }

    @Test void rejectMixingCorrectionSourcesWithinFamily() throws IOException {
        run(2,"p169","--summary",table(SUMMARY,"a L A g .001 - .21 5 - .02 -","b L B q .01 - .3 9 15 - -"));
        run(2,"p072","--input",table(MULTI),"--tests","4","--fdr","bh");
    }

    @Test void p189KeepsMissingEvidenceOnKnownFailures() throws IOException {
        var out = summary("p189","a f p g .05 - NA 10 - - -","b f q g nan - .05 - - - -",
                "c f r g .04 - Inf 8 - - -","d f s g 0 - .051 - - - -");
        decisions(out,"EXCLUDE","EXCLUDE","SKIP","INCLUDE");
        assertEquals("SMR_CUTOFF,MISSING_HEIDI",field(out,"Reasons").get(0));
        assertEquals("Inf",field(out,"P_HEIDI").get(2));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("underflow"));
    }

    @Test void p203UsesOnlyEmpiricalPForCorrection() throws IOException {
        var out = summary("p203","a x p g 1e-100 - .15 20 2 - -","b x q g .1 - .15 20 2 - .012",
                "c x r g .01 - .15 20 2 - .025");
        decisions(out,"SKIP","INCLUDE","EXCLUDE");
        assertEquals("MISSING_EMPIRICAL",field(out,"Reasons").get(0));
        run(2,"p203","--input",table(SINGLE,DATA+".1 .7 19"),"--tests","1");
    }

    @Test void bmiStudyFlagsBothDirectionsAndRetainsUnknownDenominator() throws IOException {
        Path table = table(SUMMARY,"a f p g .001 - .051 5 30 - -","b f q g .001 - .049 5 30 - -",
                "c f r g .001 - .05 5 30 - -","d f s g .001 - .22 5 - - -");
        Path reported = run(0,"r030-methods","--summary",table);
        decisions(reported,"EXCLUDE","INCLUDE","EXCLUDE","EXCLUDE");
        decisions(run(0,"r030-sensitivity","--summary",table),"INCLUDE","EXCLUDE","EXCLUDE","SKIP");
        assertTrue(Files.readString(reported.resolve("WARNINGS.md")).contains("opposite direction"));
    }

    @Test void inconsistentCountsAndLateErrorsLeaveNoPartialResults() throws IOException {
        String good = "a f p g .02 - .06 - 2 - -";
        for (String bad : List.of("b f q g .02 - .06 - 3 - -",good,"b f q g .02 - 1.1 - 2 - -",
                "b f q g .02 - .06 1.5 2 - -","b f q g .02 - .06 7 0 - -","b f q g -1 - .06 - 2 - -",
                "b f q g .01 - .06 7 2 -","b f q g .01 - .06 7 2 - .02"))
            run(2,"p150","--summary",table(SUMMARY,good,bad));
    }

    @Test void missingInputsAndIncompatibleOptionsAreActionable() throws IOException {
        run(3,"p107","--input",dir.resolve("absent"));
        Path raw = table(SINGLE,DATA+".01 .21 10");
        run(2,"p150","--input",raw);
        run(2,"p189","--input",raw,"--tests","3");
        run(2,"p189","--summary",raw);
        run(2,"p189","--input",raw,"--summary",raw.toString());
        run(2,"p189","--input",raw,"--fdr","bh");
        run(2,"r030","--input",raw);
    }

    @Test void explicitlyWarnsAboutEmptySourceTables() throws IOException {
        Path out = run(0,"p189","--input",table(SINGLE));
        decisions(out);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Header only"));
    }
}
