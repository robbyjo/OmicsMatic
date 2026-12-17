/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PerseusCliTest {
    @TempDir Path tmp;
    private static final String DESIGN = "sample\tgroup\na\tA\nb\tA\nc\tB\nd\tB\n";
    private static final String HEADER = "protein_id\ta\tb\tc\td\n";
    private static final String DATA = HEADER + "r1\t0\t1\t4\t5\nr2\t4\t5\t0\t1\n"
            + "r3\t0\t0.01\t0.5\t0.51\nr4\t0\t2\t1\t3\n";
    private static final String MORE = DESIGN + "e\tC\nf\tC\n";
    private static final String THREE = "protein_id\ta\tb\tc\td\te\tf\n"
            + "r1\t0\t1\t4\t5\t-5\t-4\nr2\t2\t8\t6\t5\t1\t3\n";
    private static final String RAW = HEADER + "r1\t1\t2\t4\t8\nr2\t2\t4\t8\t16\nr3\t4\t8\t16\t32\n"
            + "r4\t8\t16\t0\tNA\nr5\t8\t0\t0\t16\n";
    private static final String[] RANDOM = {"--seed","42","--permutations","10"};

    private Path run(int code, String mode, String data, String design, String... flags) throws Exception {
        Path dir = Files.createTempDirectory(tmp,"case"), out = dir.resolve("result");
        Path input = dir.resolve("measurements.tsv"), layout = dir.resolve("design.tsv");
        if (data != null) Files.writeString(input,data);
        if (design != null) Files.writeString(layout,design);
        var args = new ArrayList<>(List.of(mode,"--input",input.toString(),
                "--design",layout.toString(),"--out",out.toString()));
        args.addAll(List.of(flags));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(code,PerseusCli.run(args.toArray(String[]::new),log,log),bytes::toString);
        }
        if (code != 0) {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString().contains(marker),bytes::toString);
            // Invalid command-line options can fail before the output transaction starts.
            if (code == 2 && !Files.exists(out)) return out;
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            try (var files = Files.list(out)) {
                assertTrue(files.noneMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        return out;
    }

    private static String[] row(Path out, String file, String key) throws IOException {
        var matches = Files.readAllLines(out.resolve(file)).stream().skip(1)
                .filter(line -> line.startsWith(key + "\t")).toList();
        assertEquals(1,matches.size(),file + " row " + key);
        return matches.get(0).split("\t",-1);
    }

    @Test void ibaqReportsSignedLog2ContrastsAndTwoSidedPValues() throws Exception {
        var out = run(0,"ibaq",DATA,DESIGN,"--reference","A");
        var table = Files.readAllLines(out.resolve("results.tsv"));
        assertEquals("protein_id\tgroup\treference\tdifference\tse\tdf\tt\tp\tpass",table.get(0));
        assertEquals(5,table.size());
        for (var id : List.of("r1","r2")) {
            var r = row(out,"results.tsv",id);
            assertEquals("B",r[1]);
            assertEquals("A",r[2]);
            double delta = id.equals("r1") ? 4 : -4;
            assertEquals(delta,Double.parseDouble(r[3]),1e-12);
            assertEquals(Math.sqrt(0.5),Double.parseDouble(r[4]),1e-12);
            assertEquals(2,Double.parseDouble(r[5]),1e-12);
            assertEquals(delta / Math.sqrt(0.5),Double.parseDouble(r[6]),1e-12);
            // Closed form for a two-sided t test with two degrees of freedom.
            assertEquals(1 - Math.sqrt(32.0 / 34),Double.parseDouble(r[7]),1e-12);
            assertEquals("true",r[8]);
        }
    }

    @Test void ibaqRequiresBothMagnitudeAndSignificance() throws Exception {
        var out = run(0,"ibaq",DATA,DESIGN,"--reference","B");
        var small = row(out,"results.tsv","r3");
        assertEquals(-0.5,Double.parseDouble(small[3]),1e-12);
        assertTrue(Double.parseDouble(small[7]) < 0.05);
        assertEquals("false",small[8]);
        var noisy = row(out,"results.tsv","r4");
        assertEquals(-1,Double.parseDouble(noisy[3]),1e-12);
        assertTrue(Double.parseDouble(noisy[7]) > 0.05);
        assertEquals("false",noisy[8]);
    }

    @Test void unequalGroupsDistinguishPooledDefaultFromWelch() throws Exception {
        String data = "protein_id\ta\tb\tc\td\te\nx\t0\t2\t2\t4\t6\n";
        String design = DESIGN + "e\tB\n";
        var implicit = run(0,"ibaq",data,design,"--reference","A");
        var pooled = run(0,"ibaq",data,design,"--reference","A","--variance","pooled");
        var welch = run(0,"ibaq",data,design,"--reference","A","--variance","welch");
        assertEquals(-1L,Files.mismatch(implicit.resolve("results.tsv"),pooled.resolve("results.tsv")));
        var a = row(pooled,"results.tsv","x");
        var b = row(welch,"results.tsv","x");
        assertEquals(5.0/3,Double.parseDouble(a[4]),1e-12);
        assertEquals(3,Double.parseDouble(a[5]),1e-12);
        assertEquals(Math.sqrt(7.0/3),Double.parseDouble(b[4]),1e-12);
        assertEquals(49.0/17,Double.parseDouble(b[5]),1e-12);
        assertEquals(3,Double.parseDouble(b[3]),1e-12);
    }

    @Test void threeGroupIbaqComparesEachOtherGroupToTheNamedReference() throws Exception {
        var out = run(0,"ibaq",THREE,MORE,"--reference","B");
        assertEquals(5,Files.readAllLines(out.resolve("results.tsv")).size());
        assertEquals(-4,Double.parseDouble(row(out,"results.tsv","r1\tA\tB")[3]),1e-12);
        assertEquals(-9,Double.parseDouble(row(out,"results.tsv","r1\tC\tB")[3]),1e-12);
    }

    @Test void namedSelectionIsIndependentOfMatrixColumnOrder() throws Exception {
        var a = run(0,"ibaq",HEADER+"x\t0\t1\t4\t5\n",DESIGN,"--reference","A");
        var b = run(0,"ibaq","protein_id\td\tb\tc\ta\nx\t5\t1\t4\t0\n",DESIGN,"--reference","A");
        assertEquals(-1L,Files.mismatch(a.resolve("results.tsv"),b.resolve("results.tsv")));
    }

    @Test void permutationTestsAreSeededAndOmitOnlyIncompleteRows() throws Exception {
        for (var mode : List.of("ttest","anova")) {
            String data = DATA + "omit\tNA\t3\t6\t1\n";
            var a = run(0,mode,data,DESIGN,"--seed","-7","--s0","0.2","--permutations","10");
            var b = run(0,mode,data,DESIGN,"--seed","-7","--s0","0.2","--permutations","10");
            assertEquals(-1L,Files.mismatch(a.resolve("results.tsv"),b.resolve("results.tsv")));
            assertEquals(5,Files.readAllLines(a.resolve("results.tsv")).size());
            for (var id : List.of("r1","r2","r3","r4")) row(a,"results.tsv",id);
            assertEquals(2,Files.readAllLines(a.resolve("excluded.tsv")).size());
            row(a,"excluded.tsv","omit");
            assertTrue(Files.readString(a.resolve("analysis-status.json")).contains("completed-with-warnings"));
            assertFalse(Files.readString(a.resolve("WARNINGS.md")).isBlank());
        }
    }

    @Test void anovaAcceptsThreeGroupsWhileTtestRequiresTwo() throws Exception {
        var out = run(0,"anova",THREE,MORE,RANDOM);
        assertEquals(3,Files.readAllLines(out.resolve("results.tsv")).size());
        run(2,"ttest",THREE,MORE,RANDOM);
    }

    @Test void diaFiltersBeforeLogTransformAndImputesMissingColumns() throws Exception {
        var out = run(0,"dia",RAW,DESIGN,"--seed","7","--permutations","10");
        assertEquals(5,Files.readAllLines(out.resolve("matrix.tsv")).size());
        assertEquals(5,Files.readAllLines(out.resolve("results.tsv")).size());
        assertEquals(3,Files.readAllLines(out.resolve("imputed.tsv")).size());
        assertEquals(5,Files.readAllLines(out.resolve("parameters.tsv")).size());
        assertEquals(2,Files.readAllLines(out.resolve("excluded.tsv")).size());
        row(out,"excluded.tsv","r5");
        var x = row(out,"matrix.tsv","r4");
        assertEquals(3,Double.parseDouble(x[1]),1e-12);
        assertEquals(4,Double.parseDouble(x[2]),1e-12);
        assertEquals(0.6 + 0.3 * 0.9549551944201929,Double.parseDouble(x[3]),1e-12);
        assertEquals(1.6 - 0.3 * 0.3003838719294502,Double.parseDouble(x[4]),1e-12);
    }

    @Test void missingInputOrDesignSkips() throws Exception {
        run(3,"ibaq",null,DESIGN,"--reference","A");
        run(3,"ttest",DATA,null,RANDOM);
    }

    @Test void duplicateIdsAreRejectedEvenIfLaterRowsWouldBeExcluded() throws Exception {
        var out = run(2,"ttest",DATA + "r1\t1\t2\tNA\t3\n",DESIGN,RANDOM);
        assertTrue(Files.exists(out.resolve("WARNINGS.md")));
    }

    @Test void duplicateSampleInDesignIsRejected() throws Exception {
        run(2,"ibaq",DATA,DESIGN+"a\tB\n","--reference","A");
    }

    @Test void missingMatrixColumnsAreRejected() throws Exception {
        run(2,"ibaq",DATA.replace("protein_id","row"),DESIGN,"--reference","A");
        run(2,"anova",DATA.replace("\td\n","\te\n"),DESIGN,RANDOM);
    }

    @Test void singleGroupAndSingletonGroupsAreRejected() throws Exception {
        run(2,"ibaq",DATA,DESIGN.replace("\tB","\tA"),"--reference","A");
        run(2,"anova",DATA,DESIGN.replace("d\tB","d\tC"),RANDOM);
    }

    @Test void rejectsNonnumericAndInfiniteValues() throws Exception {
        for (var s : List.of("oops","Infinity","-Infinity")) {
            var out = run(2,"ibaq",DATA + "bad\t0\t2\t3\t"+s+"\n",DESIGN,"--reference","A");
            assertTrue(Files.exists(out.resolve("WARNINGS.md")));
        }
    }

    @Test void diaRejectsNegativeIntensitiesAndUnestimableMissingSamples() throws Exception {
        run(2,"dia",RAW.replace("r1\t1","r1\t-1"),DESIGN,RANDOM);
        run(2,"dia",HEADER+"x\t1\t2\t4\t0\ny\t2\t4\t8\t4\n",DESIGN,RANDOM);
    }

    @Test void diaRejectsThreeGroups() throws Exception {
        run(2,"dia",THREE.replace("-5\t-4","5\t4"),MORE,RANDOM);
    }

    @Test void ibaqRequiresAnExistingReferenceAndKnownVarianceOption() throws Exception {
        run(2,"ibaq",DATA,DESIGN);
        run(2,"ibaq",DATA,DESIGN,"--reference","absent");
        run(2,"ibaq",DATA,DESIGN,"--reference","A","--variance","paired");
    }

    @Test void stochasticModesRequireAnIntegerSeed() throws Exception {
        for (var mode : List.of("anova","ttest","dia")) {
            String data = mode.equals("dia") ? RAW : DATA;
            run(2,mode,data,DESIGN,"--permutations","10");
            run(2,mode,data,DESIGN,"--permutations","10","--seed","3.5");
        }
    }

    @Test void rejectsInvalidPermutationCountsAndS0() throws Exception {
        for (var n : List.of("-1","0","3.5")) run(2,"ttest",DATA,DESIGN,"--seed","1","--permutations",n);
        for (var s : List.of("-0.1","NaN","Infinity"))
            run(2,"anova",DATA,DESIGN,"--seed","1","--permutations","10","--s0",s);
    }

    @Test void rejectsUnknownOptions() throws Exception {
        run(2,"ibaq",DATA,DESIGN,"--reference","A","--unknown","yes");
    }

    @Test void centersEachLogColumnAndReversesTheRequestedContrast() throws Exception {
        String data=HEADER+"x\t1\t4\t8\t4\ny\t8\t2\t1\t4\n";
        Path out=run(0,"ttest",data,DESIGN,"--transform","log2-median","--seed","7",
                     "--first","B","--second","A","--permutations","5");
        assertEquals(1.5,Double.parseDouble(row(out,"medians.tsv","a")[1]),1e-12);
        assertEquals(1.25,Double.parseDouble(row(out,"results.tsv","x")[1]),1e-12);
    }
    @Test void selectsExplicitGroupsFromLargerDesign() throws Exception {
        var out=run(0,"ttest",THREE,MORE,"--first","C","--second","B","--seed","7");
        assertEquals(-9,Double.parseDouble(row(out,"results.tsv","r1")[1]),1e-12);
        run(2,"ttest",THREE,MORE,"--first","A","--second","A","--seed","7");
        run(2,"ttest",THREE,MORE,"--first","A","--seed","7");
        run(2,"anova",THREE,MORE,"--transform","log2-median","--seed","7");
    }
}
