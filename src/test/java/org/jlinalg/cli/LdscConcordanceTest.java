/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class LdscConcordanceTest {
    @TempDir Path dir;
    private static final String PAIR = "FAMILY COMPARISON ID X X_SE Y Y_SE";
    private static final String EST = "ID KIND OBSERVED_H2 LIABILITY_H2";
    private static final String SCORE = "ID R2";
    private static final String X = "COHORT TRAIT FX FX_SE FA FA_SE MX MX_SE MA MA_SE "
            + "F_LDSC F_LDSC_SE M_LDSC M_LDSC_SE";
    private static final String ONE = "C t1 2 1 8 2 4 1 12 2 9 2 10 3";

    private Path table(String header,String... rows) throws IOException {
        StringJoiner text = new StringJoiner("\n","","\n").add(header);
        for (String row : rows) text.add(row);
        return Files.writeString(Files.createTempFile(dir,"table with spaces ",".tsv"),text.toString().replace(' ','\t'));
    }

    private Path run(int expected,String profile,Path table,String... extras) throws IOException {
        var output = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("ldsc-tools","concordance","--profile",profile,"--input",table.toString(),
                "--out",output.toString()));
        args.addAll(List.of(extras));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected,JLinAlgCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertTrue(Files.exists(output.resolve("WARNINGS.md")));
        for (String file : List.of("pairs","capture","traits","summary")) {
            boolean written = switch (profile) {
                case "paired" -> file.equals("pairs") || file.equals("summary");
                case "capture" -> file.equals("capture");
                case "x-autosome" -> file.equals("traits") || file.equals("summary");
                default -> false;
            };
            assertEquals(expected==0 && written,Files.exists(output.resolve(file+".tsv")),file);
        }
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

    @Test void descriptiveAndPearson() throws Exception {
        Path out = run(0,"paired",table(PAIR,"a b 001 0 NA 1 NA","a b 1 1 .1 0 .2","a b 2 2 .2 2 .3","a b 3 NA NA 4 NA"));
        assertEquals(List.of("001","1","2","3"),field(out,"pairs","ID"));
        assertEquals(List.of("ZERO_DENOMINATOR","OK","OK","MISSING_ESTIMATE"),field(out,"pairs","Reason"));
        assertEquals(.5,first(out,"summary","R"),1e-14);
        assertEquals(2./3,first(out,"summary","P"),1e-14);
        assertEquals(-Math.log10(2./3),first(out,"summary","NEG_LOG10_P"),1e-14);
        assertEquals(Math.sqrt(2./3),first(out,"summary","RMSE"),1e-14);
        assertEquals(.5,first(out,"summary","MEDIAN_RATIO"));
        for (String column : List.of("LOWER","HIGHER","EQUAL","SKIPPED")) assertEquals(1,first(out,"summary",column));
        assertEquals(2,first(out,"summary","RATIO_N"));
    }

    @Test void cutoffAndSourceP() throws Exception {
        Path out = run(0,"paired",table(PAIR+" REPORTED_P","a b 1 .4 .1 .3 .1 .05",
                "a b 2 .4 .1 .29999 .1 .049","a b 3 -.3 .5 -.2 .2 NA"));
        assertEquals(List.of("false","true","false"),field(out,"pairs","GAP_GT_0_1"));
        assertEquals(List.of("false","true","NA"),field(out,"pairs","REPORTED_LT_0_05"));
        assertEquals(.05,first(out,"pairs","REPORTED_P"));
    }

    @Test void independentGroups() throws Exception {
        Path out = run(0,"paired",table(PAIR,"a b 1 1 NA 4 NA","a b 2 2 NA 2 NA","a b 3 3 NA 0 NA",
                "a B 1 1 NA 3 NA","A b 1 NA NA 3 NA","c d 1 .1 NA 1 NA","c d 2 .1 NA 2 NA","c d 3 .1 NA 3 NA"));
        assertEquals(List.of("OK","TOO_FEW_PAIRS","TOO_FEW_PAIRS","CONSTANT"),field(out,"summary","Reason"));
        assertEquals(List.of("3","1","0","3"),field(out,"summary","N"));
        assertEquals(-1,first(out,"summary","R"));
        assertEquals(0,first(out,"summary","P"));
    }

    @Test void logProbabilitySurvivesUnderflow() throws Exception {
        String[] rows = new String[600];
        for (int i=0;i<rows.length;i++) rows[i]="a b "+i+" "+i+" NA "+(i+i%3)+" NA";
        Path out = run(0,"paired",table(PAIR,rows));
        assertEquals(0,first(out,"summary","P"));
        double log = first(out,"summary","NEG_LOG10_P");
        assertTrue(Double.isFinite(log) && log>325);
    }

    @Test void duplicatePairIsFatal() throws Exception {
        run(2,"paired",table(PAIR,"a b 1 1 .2 2 .1","a b 1 1 .2 NA NA"));
    }

    @Test void rejectBadValues() throws Exception {
        run(2,"paired",table(PAIR+" REPORTED_P","a b 1 1 .2 2 .1 1.01"));
        run(2,"paired",table(PAIR,"a b 1 1 .2 2 0"));
        run(2,"paired",table(PAIR,"a b 1 Infinity .2 2 .1"));
        run(2,"paired",table(PAIR,"a b NA 1 .2 2 .1"));
    }

    @Test void degreesOfFreedomAndMissingFile() throws Exception {
        run(3,"paired",dir.resolve("missing.tsv"));
        run(2,"paired",table(PAIR));
        run(2,"paired",table(PAIR,"a b 1 1 .1 2 .1"),"--complete","true");
    }

    @Test void exactJoinAndScales() throws Exception {
        Path out = run(0,"capture",table(EST,"01 binary .8 .2","1 quantitative .6 .1","z binary .1 .1"),
                "--scores",table(SCORE,"1 .3","z .3","01 .15").toString());
        assertEquals(List.of("INCLUDE","EXCLUDE","INCLUDE"),field(out,"capture","Decision"));
        assertEquals(List.of("false","false","true"),field(out,"capture","ABOVE_ONE"));
        assertEquals(.75,first(out,"capture","FRACTION"),1e-14);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("above one"));
    }

    @Test void skipsExplainEveryUnusableId() throws Exception {
        Path out = run(0,"capture",table(EST,"a binary .9 NA","b quantitative 0 NA","c binary .8 -.1",
                "d binary NA .4","e quantitative .2 NA"),"--scores",table(SCORE,"a .1","b .1","c .1","d NA","f .1").toString());
        assertEquals(List.of("MISSING_H2","NONPOSITIVE_H2","NONPOSITIVE_H2","MISSING_R2","UNMATCHED_ID","SCORE_ONLY"),
                field(out,"capture","Reason"));
        assertEquals(Collections.nCopies(6,"SKIP"),field(out,"capture","Decision"));
    }

    @Test void requireValidScores() throws Exception {
        Path t = table(EST,"a binary .2 .4");
        run(3,"capture",t);
        run(3,"capture",t,"--scores",dir.resolve("missing").toString());
        run(2,"capture",t,"--scores",t.toString());
        run(2,"capture",t,"--scores",table(SCORE,"a 2").toString());
        run(2,"capture",t,"--scores",table(SCORE,"a NA","a .1").toString());
    }

    @Test void rejectAmbiguousTraits() throws Exception {
        String s = table(SCORE,"a .3").toString();
        run(2,"capture",table(EST,"a binary .1 .2","a quantitative .1 NA"),"--scores",s);
        run(2,"capture",table(EST,"a unknown .1 .2"),"--scores",s);
    }

    @Test void ratiosAndSexContrasts() throws Exception {
        Path out = run(0,"x-autosome",table(X,ONE));
        assertEquals(3,first(out,"traits","X"));
        assertEquals(10,first(out,"traits","A"));
        assertEquals(Math.sqrt(.5),first(out,"traits","X_SE"),1e-14);
        assertEquals(.3,first(out,"traits","XI"));
        assertEquals(Math.sqrt(.5+.18)/10,first(out,"traits","XI_SE"),1e-14);
        assertEquals(2,first(out,"traits","DCR_X"));
        assertEquals(Math.sqrt(5)/2,first(out,"traits","DCR_X_SE"),1e-14);
        assertEquals(4,first(out,"traits","DIFF_A"));
        assertEquals(.157299207050285,first(out,"traits","DIFF_A_P"),1e-12);
        assertEquals(List.of("NA"),field(out,"traits","X_FDR"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--complete true"));
    }

    @Test void separateBhFamiliesWithTies() throws Exception {
        Path out = run(0,"x-autosome",table(X,ONE,ONE.replace("t1","t2"),
                "C t3 0 1 8 2 4 1 12 2 NA NA NA NA",ONE.replace("C ","D ")),"--complete","true");
        var q = field(out,"traits","FX_FDR").stream().map(Double::valueOf).toList();
        double p = .0455002638963584;
        assertEquals(1.5*p,q.get(0),1e-12);
        assertEquals(q.get(0),q.get(1));
        assertEquals(1,q.get(2),1e-12);
        assertEquals(p,q.get(3),1e-12);
        assertEquals("NA",field(out,"traits","DCR_X").get(2));
    }

    @Test void missingSeDisablesOnlyAffectedFamilies() throws Exception {
        Path out = run(0,"x-autosome",table(X,ONE,"C t2 -2 NA 8 2 4 1 12 2 NA NA NA NA"),"--complete","true");
        for (String k : List.of("FX","X","DIFF_X")) assertEquals(List.of("NA","NA"),field(out,"traits",k+"_FDR"));
        assertFalse(field(out,"traits","MX_FDR").contains("NA"));
        assertFalse(field(out,"traits","DIFF_A_FDR").contains("NA"));
        assertEquals(-2,Double.parseDouble(field(out,"traits","DCR_X").get(1)));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("negative"));
    }

    @Test void zeroNumeratorKeepsUncertainty() throws Exception {
        Path out = run(0,"x-autosome",table(X,"C t 0 1 8 2 0 1 12 2 NA NA NA NA"));
        assertEquals(0,first(out,"traits","F_XI"));
        assertEquals(.125,first(out,"traits","F_XI_SE"));
        assertEquals(List.of("NA"),field(out,"traits","DCR_X"));
    }

    @Test void rejectDuplicateAndExtraneousFlags() throws Exception {
        run(2,"x-autosome",table(X,ONE,ONE));
        run(2,"x-autosome",table(X,ONE),"--scores","unused");
        run(2,"x-autosome",table(X,ONE),"--complete","sometimes");
        run(2,"other",table(X,ONE));
    }
}
