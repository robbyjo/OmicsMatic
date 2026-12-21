/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LooCliTest {
    @TempDir Path tmp;
    private int sequence;
    private static final String SUMMARY = "model\telpd_diff\tse_elpd_diff\telpd_loo\tse_elpd_loo"
            + "\tp_loo\tse_p_loo\tlooic\tse_looic";
    private static final String POINTS = "model\tid\telpd_loo\tp_loo\tlooic\tpareto_k\tn_eff\tmcse\tr_eff\ttail_length";
    private static final double EPS = 1e-10;

    private Path run(int expected, String... args) throws Exception {
        Path result = tmp.resolve("result-" + ++sequence);
        var options = new ArrayList<>(List.of(args));
        options.add("--out");
        options.add(result.toString());
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log,true,StandardCharsets.UTF_8)) {
            int status = LooCli.run(options.toArray(String[]::new),stream,stream);
            assertEquals(expected,status,log.toString(StandardCharsets.UTF_8));
        }
        assertFalse(Files.exists(result.resolve("work")));
        if (expected != 0) {
            assertFalse(Files.exists(result.resolve("comparison.tsv")));
            assertFalse(Files.exists(result.resolve("pointwise.tsv")));
            if (expected == 3) {
                assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("SKIP3"));
                assertTrue(log.toString(StandardCharsets.UTF_8).contains("SKIP3"));
            }
        }
        return result;
    }

    private static List<String[]> rows(Path file, String header, int size) throws IOException {
        List<String> lines = Files.readAllLines(file);
        assertEquals(size+1,lines.size());
        assertTrue(lines.get(0).equals(header) || lines.get(0).startsWith(header+"\t"),lines.get(0));
        return lines.stream().skip(1).map(s -> s.split("\t",-1)).toList();
    }

    private static void close(double expected, String actual) {
        assertEquals(expected,Double.parseDouble(actual),EPS);
    }

    private Path likelihood(String file, boolean efficiency, double... base) throws IOException {
        var table = new StringBuilder(efficiency ? "id\tr_eff\tleft\tright\n" : "id\tleft\tright\n");
        for (int i = 0; i < base.length; i++) {
            table.append("rs").append(i+1).append('\t');
            if (efficiency) table.append("0.5\t");
            table.append(base[i]-Math.log(2)).append('\t').append(base[i]).append('\n');
        }
        return Files.writeString(tmp.resolve(file),table);
    }

    @Test void compareUsesPairedDifferencesAndRanksByTotalElpd() throws Exception {
        // loo::relative_eff on two chain blocks of 32 likelihoods, posterior 1.8.1.
        double[] ll = new double[64];
        for (int i=1; i<=64; i++) ll[i-1] = Math.sin(i*.357)+Math.cos(i*.07);
        assertEquals(0.096172696499812776,LooAnalysis.efficiency(ll,2),1e-12);

        Path a = likelihood("first.tsv",false,-2,-8,-3);
        Path b = likelihood("second.tsv",false,-1,-4,-6);
        Path out = run(0,"compare","--files",a+","+b,"--names","A,B");
        var summary = rows(out.resolve("comparison.tsv"),SUMMARY,2);
        // Two likelihoods exp(x)/2 and exp(x) give harmonic mean 2*exp(x)/3.
        double shift = Math.log(2.0/3), p = Math.log(9.0/8);
        String[] best = summary.get(0), other = summary.get(1);
        assertEquals("B",best[0]);
        close(0,best[1]);
        close(0,best[2]);
        close(-11+3*shift,best[3]);
        close(Math.sqrt(19),best[4]);
        close(3*p,best[5]);
        close(0,best[6]);
        close(-2*(-11+3*shift),best[7]);
        close(2*Math.sqrt(19),best[8]);
        assertEquals("A",other[0]);
        // A-B contributions are -1, -4, +3. Three times their sample variance is 37.
        close(-2,other[1]);
        close(Math.sqrt(37),other[2]);
        close(-13+3*shift,other[3]);
        close(Math.sqrt(31),other[4]);
        var points = rows(out.resolve("pointwise.tsv"),POINTS,6);
        String[] first = points.stream().filter(x -> x[0].equals("A") && x[1].equals("rs1"))
                .findFirst().orElseThrow();
        close(-2+shift,first[2]);
        close(p,first[3]);
        close(-2*(-2+shift),first[4]);
        close(1.8,first[6]);
        close(Math.sqrt(Math.log1p(1.0/18)),first[7]);
        close(1,first[8]);
        close(1,first[9]);
        String warning = Files.readString(out.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT);
        assertTrue(warning.contains("independent") || warning.contains("iid") || warning.contains("i.i.d"),warning);
    }

    @Test void suppliedEfficiencyScalesUncertaintyAndExcludesChainEstimation() throws Exception {
        Path a = likelihood("first.tsv",true,-1,-3);
        Path b = likelihood("second.tsv",true,-2,-5);
        Path out = run(0,"compare","--files",a+","+b,"--names","A,B");
        for (var row : rows(out.resolve("pointwise.tsv"),POINTS,4)) {
            close(0.9,row[6]);
            close(Math.sqrt(Math.log1p(1.0/9)),row[7]);
            close(0.5,row[8]);
        }
        run(2,"compare","--files",a+","+b,"--names","A,B","--chains","2");
    }

    @Test void rejectsUnpairedAndInvalidLikelihoodsAndSkipsMissingFiles() throws Exception {
        Path a = likelihood("first.tsv",false,-1,-3);
        Path b = tmp.resolve("second.tsv");
        run(3,"compare","--files",a+","+b,"--names","A,B");
        for (String data : List.of(
                "id\tleft\tright\nrs2\t-1\t-2\nrs1\t-3\t-4\n",
                "id\tleft\tright\nrs1\t-1\t-2\nrs2\tNaN\t-4\n",
                "id\tleft\tright\nrs1\t-1\t-2\n",
                "id\tleft\nrs1\t-1\nrs2\t-3\n")) {
            Files.writeString(b,data);
            run(2,"compare","--files",a+","+b,"--names","A,B");
        }
    }

    @Test void estimatesEfficiencyForChainMajorDraws() throws Exception {
        var a = new StringBuilder("id");
        for (int j = 1; j <= 24; j++) a.append("\tvalue_").append(j);
        a.append('\n');
        for (int i = 0; i < 3; i++) {
            a.append("rs").append(i+1);
            for (int j = 1; j <= 24; j++) a.append('\t').append(-3-i+Math.sin(0.7*j+i));
            a.append('\n');
        }
        Path first = Files.writeString(tmp.resolve("first.tsv"),a);
        Path second = Files.writeString(tmp.resolve("second.tsv"),a.toString().replace("-3.","-4."));
        Path out = run(0,"compare","--files",first+","+second,"--names","A,B","--chains","2");
        for (var row : rows(out.resolve("pointwise.tsv"),POINTS,6)) {
            double efficiency = Double.parseDouble(row[8]);
            assertTrue(efficiency > 0 && Double.isFinite(efficiency));
        }
        run(2,"compare","--files",first+","+second,"--names","A,B","--chains","5");
    }

    private Path height() throws IOException {
        return Files.writeString(tmp.resolve("height.tsv"),"""
                id\tfemale_beta\tfemale_se\tmale_beta\tmale_se
                rs1\t0.011\t0.003\t0.004\t0.003
                rs2\t-0.006\t0.005\t-0.005\t0.004
                rs3\t0.001\t0.003\t0.009\t0.006
                """);
    }

    private static String draws(int priors, int count) {
        var data = new StringBuilder("prior\tchain\tdraw\tpi0\tpi1\tpi2\tpi3\tsigma2\n");
        for (int prior = 1; prior <= priors; prior++) {
            for (int chain = 1; chain <= 2; chain++) {
                for (int j = 1; j <= count; j++) {
                    double delta = (j+chain)*0.001;
                    data.append(prior).append('\t').append(chain).append('\t').append(j)
                            .append('\t').append(0.6-delta).append('\t').append(0.1+delta)
                            .append('\t').append(0.2-delta).append('\t').append(0.1+delta)
                            .append('\t').append(0.0001*prior+delta*0.001).append('\n');
                }
            }
        }
        return data.toString();
    }

    @Test void emitsStandaloneModelAndSkipsAbsentExecutable() throws Exception {
        for (String delta : List.of("0","1","NaN","-0.2","1.1"))
            run(2,"r051","--input",height().toString(),"--executable","missing","--adapt-delta",delta);
        Path model = run(0,"model");
        assertEquals(LooStan.model(),Files.readString(model.resolve("r051.stan")));
        run(3,"r051","--input",height().toString(),"--executable",tmp.resolve("missing-model").toString());
    }

    @Test void r051ProcessesAllPriorsAndPairsEachObservation() throws Exception {
        Path file = Files.writeString(tmp.resolve("draws.tsv"),draws(3,8));
        Path result = run(0,"r051","--input",height().toString(),"--draws",file.toString());
        var models = new HashSet<String>();
        for (var row : rows(result.resolve("comparison.tsv"),SUMMARY,3)) {
            assertTrue(models.add(row[0]));
            assertTrue(Double.isFinite(Double.parseDouble(row[3])));
        }
        var pairs = new HashSet<List<String>>();
        for (var row : rows(result.resolve("pointwise.tsv"),POINTS,9)) {
            assertTrue(models.contains(row[0]));
            assertTrue(Set.of("rs1","rs2","rs3").contains(row[1]));
            assertTrue(pairs.add(List.of(row[0],row[1])));
            assertTrue(Double.isFinite(Double.parseDouble(row[2])));
        }
    }

    @Test void r051RejectsMissingPriorsShortChainsAndBadWeights() throws Exception {
        Path input = height();
        Path file = tmp.resolve("draws.tsv");
        String valid = draws(3,8);
        for (String invalid : List.of(draws(2,8),draws(3,5),
                valid.replaceFirst("1\t1\t1\t","1\t1\t2\t"),
                valid.replaceFirst("1\t1\t1\t[^\t]+","1\t1\t1\t-0.1"))) {
            Files.writeString(file,invalid);
            run(2,"r051","--input",input.toString(),"--draws",file.toString());
        }
        Files.writeString(file,valid);
        Files.writeString(input,Files.readString(input).replaceFirst("0\\.003","0"));
        run(2,"r051","--input",input.toString(),"--draws",file.toString());
    }
}
