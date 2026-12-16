/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class SparseRemlCliTest {
    @TempDir Path tmp;

    private Path file(String leaf) { return tmp.resolve(leaf); }

    /** Numerical expectations use sparseREML_v0.6_toshare.R at 2522816, on the same pairs. */
    private void panel() throws IOException {
        List<String> ids = new ArrayList<>(), grm = new ArrayList<>(), phen = new ArrayList<>(), cov = new ArrayList<>();
        for (int i = 0; i < 500; i++) {
            double g = 0.085+0.01*(i%50);
            double r = 0.48*g + 0.2*g*g;
            double z = Math.sin(589.59*i);
            double w = Math.cos(1184.6*i);
            for (int s = 0; s < 2; s++) {
                int a = 2*i+s;
                String id = "f"+i+" s"+a;
                double x = s == 0 ? i%9-4 : i%7-3;
                double y = 0.45*x + (s == 0 ? z : z*r+w*Math.sqrt(1-r*r));
                ids.add(id);
                cov.add(id+" "+x);
                phen.add(id+" "+y);
                grm.add(a+" "+a+" 1");
            }
            grm.add((i==50 ? "1e+02" : ""+(2*i))+" "+(2*i+1)+" "+g);
        }
        Collections.reverse(phen);
        Collections.rotate(cov,117);
        Files.write(file("panel.grm.id"),ids);
        Files.write(file("panel.grm.sp"),grm);
        Files.write(file("panel.pheno"),phen);
        Files.write(file("panel.cov"),cov);
    }

    private Path run(String name, int code, String model, String... extras) throws Exception {
        Path dest = file(name);
        List<String> args = new ArrayList<>(List.of("--out",dest.toString(),"--grm",file("panel").toString(),
                "--pheno",file("panel.pheno").toString(),"--covar",file("panel.cov").toString(),"--model",model));
        Collections.addAll(args,extras);
        var buf = new ByteArrayOutputStream();
        var stream = new PrintStream(buf);
        assertEquals(code,SparseRemlCli.run(args.toArray(String[]::new),stream,stream),buf::toString);
        if (code != 0) {
            String diagnostic = Files.readString(dest.resolve("WARNINGS.md"));
            assertTrue(diagnostic.contains(code == 3 ? "SKIP3" : "FAIL2"),diagnostic);
            assertFalse(Files.exists(dest.resolve("results.tsv")));
        }
        return dest;
    }

    private static double result(Path folder, String field) throws IOException {
        List<String> data = Files.readAllLines(folder.resolve("results.tsv"));
        assertEquals(2,data.size());
        int col = Arrays.asList(data.get(0).split("\t")).indexOf(field);
        return Double.parseDouble(data.get(1).split("\t")[col]);
    }

    @Test void paperMaximumLikelihoodRetainsNonadditiveVariance() throws Exception {
        panel();
        Path p = run("aae",0,"AAE");
        assertEquals(0.5392434091782512,result(p,"h2"),1e-9);
        assertEquals(0.47879884746167622,result(p,"h2_se"),1e-9);
        assertEquals(0.49946535666467362,result(p,"phenotypic_variance"),1e-9);
        assertEquals(-142.19296778430407,result(p,"log_likelihood"),1e-9);
        assertEquals(5,result(p,"iterations"));
        assertEquals(10,Files.readAllLines(p.resolve("covariance.tsv")).size());
        assertEquals(16,Files.readAllLines(p.resolve("history.tsv")).size());
    }

    @Test void assortativeMatingDoesNotEnterPhenotypicVariance() throws Exception {
        panel();
        Path p = run("ame",0,"AME");
        assertEquals(0.56951797341697075,result(p,"h2"),1e-9);
        assertEquals(0.49947459861517618,result(p,"phenotypic_variance"),1e-9);
        String[] row = Files.readAllLines(p.resolve("components.tsv")).get(2).split("\t");
        assertEquals(-0.0018019429514094091,Double.parseDouble(row[1]),1e-9);
        assertEquals("false",row[3]);
        assertEquals("NA",row[4]);
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("Negative unconstrained"));
    }

    @Test void restrictedLikelihoodMatchesAverageInformation() throws Exception {
        panel();
        Path p = run("reml",0,"AAE","--algorithm","AI-REML");
        assertEquals(0.54571124648197211,result(p,"h2"),1e-9);
        assertEquals(0.47911158034202611,result(p,"h2_se"),1e-9);
        assertEquals(-150.57188608402771,result(p,"log_likelihood"),1e-9);
        assertEquals(6,result(p,"iterations"));
    }

    @Test void exactCutoffIsAnExplicitChoiceAndNaDropsOnlyIncompleteSamples() throws Exception {
        panel();
        Files.writeString(file("panel.grm.sp"),"0 2 0.05\n",StandardOpenOption.APPEND);
        var rows = Files.readAllLines(file("panel.pheno"));
        rows.set(0,"f499 s999 NA");
        Files.write(file("panel.pheno"),rows);
        Path paper = run("paper",0,"AE");
        Path source = run("source",0,"AE","--threshold","source");
        assertEquals(999,result(paper,"n"));
        assertEquals(499,result(paper,"pairs"));
        assertEquals(500,result(source,"pairs"));
        assertTrue(Files.readString(paper.resolve("WARNINGS.md")).contains("exactly 0.05"));
    }

    @Test void neverDoubleAnOffDiagonalOrAcceptAnIncompleteTriangle() throws Exception {
        panel();
        Files.writeString(file("panel.grm.sp"),"1 0 0.085\n",StandardOpenOption.APPEND);
        Path dup = run("dup",2,"ACE");
        assertTrue(Files.readString(dup.resolve("WARNINGS.md")).contains("Repeated GRM pair"));
        panel();
        var rows = Files.readAllLines(file("panel.grm.sp"));
        Files.write(file("panel.grm.sp"),rows.subList(1,rows.size()));
        run("diag",2,"AE");
    }

    @Test void reportMissingDependenciesRankFailureAndIterationExhaustion() throws Exception {
        run("missing",3,"AE");
        panel();
        Path p = run("short",2,"AAE","--max-iterations","2");
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("No likelihood convergence"));
        var rows = Files.readAllLines(file("panel.cov"));
        Files.write(file("panel.cov"),rows.stream().map(x -> x+" 1").toList());
        run("rank",2,"AE");
        Files.writeString(file("panel.cov"),"f0 s0 0 1\n",StandardOpenOption.APPEND);
        run("ids",2,"AE");
    }
}
