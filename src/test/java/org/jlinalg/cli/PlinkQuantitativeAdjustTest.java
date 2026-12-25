/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PlinkQuantitativeAdjustTest {
    @TempDir Path root;
    private Path run(int expected, String name, String... flags) throws Exception {
        Path out = root.resolve(name);
        var args = new ArrayList<>(List.of("--task","quantitative","--engine","native","--out",out.toString()));
        args.addAll(Arrays.asList(flags));
        var text = new ByteArrayOutputStream();
        var stream = new PrintStream(text);
        assertEquals(expected, PlinkToolsCli.run(args.toArray(String[]::new), stream, stream), text::toString);
        if (expected != 0) {
            assertTrue(text.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
            assertTrue(Files.exists(out.resolve("WARNINGS.md")));
            for (String file : List.of("results.tsv","adjusted.tsv","transformed.tsv","traits.tsv"))
                assertFalse(Files.exists(out.resolve(file)));
        }
        return out;
    }

    private String write(String rows) throws IOException {
        return Files.writeString(root.resolve("in.tsv"), "trait\tid\tp\n" + rows).toString();
    }

    private double[] q(Path out) throws IOException {
        var rows = Files.readAllLines(out.resolve("adjusted.tsv"));
        assertEquals("trait\tid\tp\tneg_log10_p\tfdr\tneg_log10_fdr",rows.get(0));
        return rows.stream().skip(1).mapToDouble(s -> Double.parseDouble(s.split("\t")[4])).toArray();
    }

    @Test void poolsAcrossTraitsAndPreservesOrderAndTies() throws Exception {
        String in = write("A\ts2\t1\nB\ts1\t0.02\nA\ts1\t.02\nA\ts3\t.001\nB\ts2\t.08\n");
        Path out = run(0,"q","--model","adjust","--associations",in);
        assertArrayEquals(new double[]{1,1./30,1./30,.005,.10},q(out),1e-14);
        assertTrue(Files.readAllLines(out.resolve("adjusted.tsv")).get(2).startsWith("B\ts1\t"));
    }

    @Test void knownFamilySizeIsAnExplicitBound() throws Exception {
        String in = write("A\ta\t0.0001\nB\ta\t0.0003\n");
        Path out = run(0,"subset","--model","adjust","--associations",in,"--total-tests","100");
        assertArrayEquals(new double[]{.01,.015},q(out),1e-14);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Partial family"));
        for (String count : List.of("-1","0","1","1.5"))
            run(2,"bad"+count,"--model","adjust","--associations",in,"--total-tests",count);
    }

    @Test void rejectsMalformedOrMissingAssociationInput() throws Exception {
        int i = 0;
        for (String bad : List.of("","a\tb\t0\n","a\tb\t1e-900\n","a\tb\tNaN\n","a\tb\t1.1\n",
                "a\tb\t0.1\na\tb\t0.2\n","a\t\t0.1\n","a\tb\t0.1\t0.1\n"))
            run(2,"fail"+i++,"--model","adjust","--associations",write(bad));
        run(3,"absent","--model","adjust","--associations",root.resolve("absent").toString());
        run(2,"irrelevant","--model","adjust","--associations",write("x\ty\t.3\n"),"--transform","none");
    }

    @Test void preservesUnderflowedScanTails() throws Exception {
        Files.writeString(root.resolve("results.tsv"),"trait\tround\tchr\tpos\tid\ta1\ta2\tn\tdf\tbeta\tse\tt\tp\tneg_log10_p\n"
                +"A\t1\t1\t3\ts1\tA\tG\t500\t498\t1\t.001\t1000\tNA\t500\n"
                +"B\t1\t1\t3\ts1\tA\tG\t500\t498\t1\t.01\t100\tNA\t399\n");
        var meta = new HashMap<String,Object>();
        meta.put("reportable_tests",2);
        meta.put("withheld_tests",1);
        meta.put("withheld_traits",0);
        List<String> warnings = new ArrayList<>();
        PlinkGlobalBh.scan(root,meta,warnings);
        assertEquals(1,warnings.size());
        var rows = Files.readAllLines(root.resolve("adjusted.tsv"));
        assertEquals("NA",rows.get(1).split("\t")[4]);
        assertEquals(500-Math.log10(2),Double.parseDouble(rows.get(1).split("\t")[5]),1e-12);
        assertEquals(399,Double.parseDouble(rows.get(2).split("\t")[5]),1e-12);
    }

    @Test void malformedCovariateAssignmentsCannotFallBackToTheFullModel() throws Exception {
        var f = PlinkGlmInputsTest.fixture(root.resolve("input"), "linear", null, false);
        var rows = new ArrayList<String>();
        rows.add("fid\tiid\tAGE\tSEX\ta\tb");
        for (String line : Files.readAllLines(f.cohort()).subList(1,129)) {
            String[] r = line.split("\t");
            rows.add(String.join("\t",r[0],r[1],r[3],r[4],r[2],r[2]));
        }
        Files.write(f.cohort(),rows);
        int i = 0;
        for (String groups : List.of("a\tAGE\n","a\tSEX,AGE\nb\tnone\n","a\tunknown\nb\tAGE\n",
                "a\tAGE\na\tSEX\n","z\tnone\nb\tAGE\n","a\tAGE,AGE\nb\tSEX\n")) {
            var map = Files.writeString(root.resolve("map.tsv"),"trait\tcovariates\n"+groups);
            run(2,"badmap"+i++,"--model","scan-all","--transform","trait-int","--rank-method","midpoint",
                    "--bfile",f.prefix().toString(),"--genome-build","GRCh37","--cohort",f.cohort().toString(),
                    "--missing","exclude","--covariates","AGE,SEX","--trait-covariates",map.toString());
        }
    }
}
