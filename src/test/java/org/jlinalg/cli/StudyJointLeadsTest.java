/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.stats.JointLeadSelection.*;

class StudyJointLeadsTest {
    @TempDir Path dir;
    private static final String INPUT = "variant_id\tmarker\tallele0\tallele1\tbeta\tse\tlog10p\n"
            + "a\tZ\tA\tG\t1\t.05\t13\nb\tX\tG\tT\t-1\t.05\t14\nc\tY\tA\tT\t.5\t.1\t8\n";
    private static final String LD = "variant_id\ta\tb\tc\na\t1\t0\t-.5\nb\t0\t1\t.2\nc\t-.5\t.2\t1\n";

    private String save(String name,String text) throws IOException {
        return Files.writeString(dir.resolve(name),text).toString();
    }

    private String fits(boolean empty) {
        var b = new StringBuilder("L\tstate\tvariant_id\tcs\tpip\n");
        for (int l=2;l<=10;l++) {
            if (l==6) {
                b.append("6\tERROR\tNA\tNA\tNA\n");
                continue;
            }
            String first = l + "\t" + (l==5 ? "NONCONVERGED" : "OK") + "\t";
            b.append(first).append("a\t").append(empty ? -1 : 1).append("\t.8\n");
            b.append(first).append("b\t").append(empty || l==9 ? -1 : 2).append("\t.7\n");
            b.append(first).append("c\t").append(empty ? -1 : l==10 ? 3 : 1).append("\t.8\n");
        }
        return b.toString();
    }

    private Path run(int expected, String src, String input, String... more) throws Exception {
        Path out = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("joint-leads","--source",src,"--input",save("input.tsv",input),
                "--out",out.toString()));
        args.addAll(List.of(more));
        var log = new ByteArrayOutputStream();
        var stream = new PrintStream(log);
        assertEquals(expected,StudyStatsCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        if (expected!=0) {
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(expected==3 ? "SKIP3" : "FAIL2"));
            try (var files = Files.list(out)) { assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv"))); }
        }
        return out;
    }

    private Path scan(int expected, String variants, String ld, String f) throws Exception {
        return run(expected,"scan",variants,"--ld",save("ld.tsv",ld),"--fits",save("fits.tsv",f));
    }

    @Test void thresholdsHaveDifferentScalesAndAreStrict() {
        assertTrue(select(1,Math.nextUp(7.3),1,Math.nextDown(5e-8)).keep());
        assertFalse(select(1,7.3,1,0).keep());
        assertFalse(select(1,8,1,5e-8).keep());
        assertFalse(review(1,8,1,7.301).keep());
        assertTrue(review(1,7.301,1,7.302).keep());
        assertFalse(select(-1,8,1,0).direction());
        assertFalse(select(-4,8,-3,0).magnitude());
        assertFalse(select(-4,8,-5,0).magnitude());
        assertTrue(select(-4,8,-3.0000001,0).keep());
        assertFalse(select(0,8,0,0).keep());
        assertTrue(review(-1,Double.POSITIVE_INFINITY,-1,Double.POSITIVE_INFINITY).keep());
        assertThrows(IllegalArgumentException.class,() -> select(1,8,1,-1));
        assertThrows(IllegalArgumentException.class,() -> review(1,8,1,Double.NaN));
    }

    @Test void lastEligibleRatherThanMostSetsAndNoTieExpansion() throws Exception {
        Path out = scan(0,INPUT,LD,fits(false));
        var rows = Files.readAllLines(out.resolve("scans.tsv"));
        assertEquals(10,rows.size());
        assertEquals("8\tOK\t2\t0.0\t1\ttrue",rows.get(7));
        assertEquals("9\tOK\t1\t0.0\t1\ttrue",rows.get(8));
        assertEquals("10\tOK\t3\t0.25\t0\tfalse",rows.get(9));
        var leads = Files.readAllLines(out.resolve("leads.tsv"));
        assertEquals(2,leads.size());
        assertEquals("1\ta\ta@G\t0.8",leads.get(1));
        var warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("NONCONVERGED") && warnings.contains("ERROR"));
    }

    @Test void allErrorsAreNotAnEmptyModel() throws Exception {
        StringBuilder failures = new StringBuilder("L\tstate\tvariant_id\tcs\tpip\n");
        for (int l=2;l<=10;l++) failures.append(l).append("\tERROR\tNA\tNA\tNA\n");
        scan(2,INPUT,LD,failures.toString());
    }

    @Test void noEligibleRunRequiresOriginalFallback() throws Exception {
        var out = scan(0,INPUT,LD,fits(true));
        assertTrue(Files.readString(out.resolve("summary.tsv")).contains("WAKEFIELD_REQUIRED\tNO_ELIGIBLE_FIT"));
        assertFalse(Files.exists(out.resolve("leads.tsv")));
    }

    @Test void checksLdAndSummaryIdentity() throws Exception {
        String f = fits(false);
        scan(2,INPUT,LD.replace("a\tb\tc","a\tc\tb"),f);
        scan(2,INPUT,LD.replaceFirst("-.5",".8"),f);
        scan(2,INPUT,LD,f.replaceFirst("OK\ta","OK\tb"));
        scan(2,INPUT,LD,f.replaceFirst("a\t1\t.8","a\t3\t.8"));
        scan(2,INPUT,LD,f.substring(0,f.lastIndexOf("10\t")));
        scan(2,INPUT.replace("b\tX","b\tZ"),LD,f);
        scan(2,INPUT.replace("A\tG","A\tA"),LD,f);
        scan(2,INPUT.replaceFirst("0?\\.05\t13","0\t13"),LD,f);
    }

    @Test void reportsStudyLdReplacement() throws Exception {
        var out = scan(0,INPUT,LD.replace("-.5","NA").replace("b\t0\t1","b\t0\t.8"),fits(false));
        var warn = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warn.contains("2 missing off-diagonal") && warn.contains("reset 1 diagonal"));
        assertEquals(4,Files.readAllLines(out.resolve("leads.tsv")).size());
    }

    private String people() {
        var r = new Random(393);
        var b = new StringBuilder("sample\tphenotype\tage\tsex");
        for (int i=1;i<=10;i++) b.append("\tpc").append(i);
        b.append("\ta@G\tb@T\tc@T\n");
        for (int i=0;i<300;i++) {
            int a = r.nextInt(3), g = r.nextInt(3);
            double y = (i<90 ? -1 : 1)*a - g + .35*r.nextGaussian();
            b.append("s").append(i).append('\t').append(y).append('\t').append(r.nextInt(40)+30)
                    .append('\t').append(r.nextInt(2));
            for (int j=0;j<10;j++) b.append('\t').append(r.nextGaussian());
            b.append('\t').append(a).append('\t').append(g).append('\t').append(i<90 ? "NA" : r.nextInt(3)).append('\n');
        }
        return b.toString();
    }

    private Path model(int code, String input, String people, String ld, String fits) throws Exception {
        return run(code,"models",input,"--samples",save("data.tsv",people),"--ld",save("ld.tsv",ld),
                "--fits",save("fits.tsv",fits));
    }

    @Test void refitRecomputesCompleteCasesAndDoesNotFilterAgain() throws Exception {
        var out = model(0,INPUT,people(),LD.replace("-.5","0"),fits(false));
        assertEquals("REFIT\t10\t300\t210\t194\t300\t285\t3\t2\t1",Files.readAllLines(out.resolve("summary.tsv")).get(1));
        var rows = Files.readAllLines(out.resolve("variants.tsv"));
        assertTrue(rows.get(1).contains("\t1\t1\t0.8\ta\t1.0\t"));
        assertTrue(rows.get(3).endsWith("\t3\t-1\t0.8\tNA\tNA\tNA\tNA\tNA\tNA"));
    }

    @Test void keptSetsIncludeNonleadsAndPreserveBothTieOrders() throws Exception {
        var complete = String.join("\n",people().lines().filter(s -> !s.endsWith("\tNA")).toList());
        var out = model(0,INPUT,complete,LD,fits(false));
        var variants = Files.readAllLines(out.resolve("variants.tsv"));
        assertTrue(variants.get(1).contains("\t1\t1\t0.8\tc\t0.25\t"));
        assertTrue(variants.get(3).endsWith("\t1\t1\t0.8\tc\t1.0\tNA\tNA\tNA\tNA"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("regression leads differ"));
    }

    @Test void noSurvivorsNeverPublishesRefittedCoefficients() throws Exception {
        var out = model(0,INPUT.replace("\t13\n","\t2\n").replace("\t14\n","\t2\n"),people(),
                LD.replace("-.5","0"),fits(false));
        assertTrue(Files.readString(out.resolve("summary.tsv")).contains("NO_PASSING_LEADS"));
        assertFalse(Files.exists(out.resolve("variants.tsv")));
    }

    @Test void rejectsWrongAlleleDuplicateSamplesOrSingularDesign() throws Exception {
        var people = people();
        model(2,INPUT,people.replace("a@G","a@A"),LD,fits(false));
        model(2,INPUT,people.replace("s1\t","s0\t"),LD,fits(false));
        model(2,INPUT,people.replaceAll("(?m)^([^\\t]+\\t[^\\t]+\\t)[0-9]+\\t","$1NA\t"),LD,fits(false));
    }

    @Test void aliasedCovariateDropsButDosageMustBeEstimable() throws Exception {
        String[] rows = people().split("\n");
        for (int j=1;j<rows.length;j++) {
            String[] v = rows[j].split("\t");
            v[13] = v[12];
            rows[j] = String.join("\t",v);
        }
        String ld = LD.replace("-.5","0");
        var out = model(0,INPUT,String.join("\n",rows),ld,fits(false));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Aliased covariate pc10"));
        assertTrue(Files.readString(out.resolve("summary.tsv")).contains("210\t195\t300\t286"));
        for (int j=1;j<rows.length;j++) {
            String[] v = rows[j].split("\t");
            v[15] = v[14];
            rows[j] = String.join("\t",v);
        }
        model(2,INPUT,String.join("\n",rows),ld,fits(false));
    }

    @Test void refusesUnverifiedWorkbookAndMissingRuntime() throws Exception {
        run(2,"r010",INPUT);
        run(3,"scan",INPUT,"--ld",save("ld.tsv",LD));
        run(3,"models",INPUT,"--ld",save("ld.tsv",LD),"--samples",dir.resolve("absent").toString());
        run(2,"scan",INPUT,"--ld",save("ld.tsv",LD),"--fits",save("fits.tsv",fits(false)),"--rscript","Rscript");
    }
}
