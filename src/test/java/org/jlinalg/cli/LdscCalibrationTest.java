/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class LdscCalibrationTest {
    @TempDir Path dir;
    private static final String MODELS = "ANALYSIS POLICY INTERCEPT REFERENCE_VARIANTS BLOCKS TWO_STEP SCALE";
    private static final String INPUT = "ANALYSIS MARKER BETA SE CHI2";
    private static final String PANEL = "ANALYSIS MARKER CHI2 LD WEIGHT_LD N RESIDUAL_BETA REFERENCE_BETA";
    private static final String A = "A as-estimated 1.44 NA NA NA 1";
    private static final String FIT = "A as-estimated fit 2000000 3 NA paired";
    private static final String TARGET = "A m -2 .5 NA";

    private Path table(String header,String... rows) throws IOException {
        StringJoiner text = new StringJoiner("\n","","\n").add(header);
        for (String row : rows) text.add(row);
        return Files.writeString(Files.createTempFile(dir,"table with spaces ",".tsv"),text.toString().replace(' ','\t'));
    }

    private Path run(int expected,Path m,Path table,String... extras) throws IOException {
        var output = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("ldsc-tools","calibrate","--models",m.toString(),"--input",table.toString(),
                "--out",output.toString()));
        args.addAll(List.of(extras));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected,JLinAlgCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertTrue(Files.exists(output.resolve("WARNINGS.md")));
        assertEquals(expected==0,Files.exists(output.resolve("adjusted.tsv")));
        assertEquals(expected==0,Files.exists(output.resolve("models.tsv")));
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

    @Test void keepPolicyLocalAndPreserveExtraColumns() throws IOException {
        var m = table(MODELS,"B inflate-only .64 NA NA NA 1","C as-estimated .64 NA NA NA 1",
                "D report-only 1.6 NA NA NA 1",A);
        var t = table(INPUT+" EA OA",TARGET+" T A","B m NA NA 16 C A","C m NA NA 16 T G","D m NA NA 16 C T");
        var out = run(0,m,t);
        assertEquals(.6,first(out,"adjusted","ADJUSTED_SE"),1e-14);
        assertEquals(16/1.44,first(out,"adjusted","ADJUSTED_CHI2"),1e-13);
        assertEquals(List.of("1.0","0.64","1.0","1.44"),field(out,"models","APPLIED"));
        assertEquals(List.of("16.0","25.0","16.0"),field(out,"adjusted","ADJUSTED_CHI2").subList(1,4));
        assertEquals(List.of("T","C","T","C"),field(out,"adjusted","EA"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("below one"));
    }

    @Test void effectScalingPreservesSignAndTest() throws IOException {
        var m = table(MODELS,A,"B as-estimated 1.44 NA NA NA 1.25");
        var out = run(0,m,table(INPUT,TARGET,"B m -2 .5 NA"));
        for (String col : List.of("ADJUSTED_CHI2","P","NEG_LOG10_P"))
            assertEquals(1,new HashSet<>(field(out,"adjusted",col)).size());
        assertEquals(List.of("-2.0","-2.5"),field(out,"adjusted","ADJUSTED_BETA"));
        assertEquals(List.of("0.6","0.75"),field(out,"adjusted","ADJUSTED_SE"));
    }

    @Test void incompleteRowsStayExplicit() throws IOException {
        var out = run(0,table(MODELS,A,"B as-estimated NA NA NA NA 1","C as-estimated 1.0 NA NA NA NA"),
                table(INPUT,"A m 0 NA NA","B m NA NA 12","C m 12 1 NA",TARGET));
        assertEquals(List.of("MISSING_TEST","MISSING_INTERCEPT","MISSING_SCALE","OK"),field(out,"adjusted","Reason"));
        assertEquals(List.of("SKIP","SKIP","SKIP","OK"),field(out,"adjusted","Status"));
        assertEquals(List.of("NA","NA","NA"),field(out,"adjusted","P").subList(0,3));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIPPED 3"));
    }

    @Test void noValidTestsProminent() throws IOException {
        var out = run(0,table(MODELS,A),table(INPUT,"A m . - NA"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO ELIGIBLE TESTS"));
    }

    @Test void logTailSurvivesProbabilityUnderflow() throws IOException {
        var out = run(0,table(MODELS,A),table(INPUT,"A extreme NA NA 3600","A zero 0 1 NA"));
        assertEquals(List.of("0.0","1.0"),field(out,"adjusted","P"));
        assertEquals(544.6653058663326,first(out,"adjusted","NEG_LOG10_P"),1e-9);
    }

    private String[] panel(double factor) {
        var lines = new String[30];
        for (int i=0;i<30;i++) {
            int ld = 2+i%7;
            lines[i] = "A m"+i+" "+(1.125+ld/32.)+" "+ld+" 1 400000 "+(i-15)+" "+(factor*(i-15));
        }
        return lines;
    }

    @Test void fitAndScaleOnSameCompletePanel() throws IOException {
        var t = table(INPUT,TARGET);
        var out = run(0,table(MODELS,FIT),t,"--panel",table(PANEL,panel(1.25)).toString());
        assertEquals(1.125,first(out,"models","INTERCEPT"),1e-11);
        assertEquals(.15625,first(out,"models","H2"),1e-11);
        assertEquals(1.25,first(out,"models","SCALE"),1e-13);
        assertEquals(30,first(out,"models","PANEL_ROWS"));
        assertEquals(-2.5,first(out,"adjusted","ADJUSTED_BETA"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("sensitivity"));
        String hash = FollowupSupport.hash(t);
        boolean found = false;
        try (var files = Files.list(out)) {
            for (Path file : files.toList())
                if (file.toString().endsWith(".yaml") && Files.readString(file).contains(hash)) found = true;
        }
        assertTrue(found);
    }

    @Test void duplicateIncompleteAndWronglyOrientedPairsFail() throws IOException {
        var m = table(MODELS,FIT);
        var t = table(INPUT,TARGET);
        for (String bad : List.of("A m0 2 2 1 100 5 1","A m1 2 2 1 100 5 NA","A m1 -1 2 1 100 5 1")) {
            var lines = panel(1);
            lines[1] = bad;
            run(2,m,t,"--panel",table(PANEL,lines).toString());
        }
        for (int factor : new int[]{-1,0}) run(2,m,t,"--panel",table(PANEL,panel(factor)).toString());
    }

    @Test void rejectUnderflowInPairedOrAdjustedEffects() throws IOException {
        var t = table(INPUT,TARGET);
        var lines = panel(1);
        lines[0] = "A m0 2 2 1 100 2e-162 3e-162";
        run(2,table(MODELS,FIT),t,"--panel",table(PANEL,lines).toString());
        run(2,table(MODELS,"A as-estimated 1 NA NA NA 5e-324"),t);
        run(2,table(MODELS,"A as-estimated 1 NA NA NA 3e-308"),t);
    }

    @Test void noPanelOrMissingFileSkips() throws IOException {
        var t = table(INPUT,TARGET);
        run(3,table(MODELS,FIT),t);
        run(3,table(MODELS,FIT),t,"--panel",dir.resolve("absent").toString());
        run(3,dir.resolve("missing"),t);
    }

    @Test void noUnexpectedOrOmittedPanelGroup() throws IOException {
        var p = table(PANEL,panel(1));
        var t = table(INPUT,TARGET);
        run(2,table(MODELS,A),t,"--panel",p.toString());
        run(2,table(MODELS,FIT,"B as-estimated fit 100 3 NA 1"),t,"--panel",p.toString());
        run(2,table(MODELS,"B as-estimated fit 100 3 NA 1"),t,"--panel",p.toString());
    }

    @Test void noPartialOutputAfterLateErrors() throws IOException {
        var m = table(MODELS,A);
        for (String bad : List.of("Q m 1 2 NA","A m NA NA -1","A m 2 0 NA","A m 1 1 1","A m 1 NaN NA",
                "A m 1 2e-500 NA","A m 1e280 1 NA","A m .1 1","A m 0x1p0 1 NA"))
            run(2,m,table(INPUT,TARGET,bad));
        run(2,m,table(INPUT+" Status",TARGET+" OK"));
        run(2,table(MODELS,"A inflate-only 1 NA NA NA 2"),table(INPUT,"A m NA NA 2"));
    }

    @Test void rejectAmbiguousOrInvalidModels() throws IOException {
        var t = table(INPUT,TARGET);
        for (String bad : List.of(A,"B unknown 1 NA NA NA 1","B report-only 1 NA NA NA 2",
                "B as-estimated 0 NA NA NA 1","B as-estimated 1 200 22 30 1","B inflate-only .97 NA NA NA paired"))
            run(2,table(MODELS,A,bad),t);
    }
}
