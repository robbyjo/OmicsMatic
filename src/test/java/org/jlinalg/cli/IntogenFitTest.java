/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IntogenFitTest {
    @TempDir Path root;

    private static final List<String> HEADERS = List.of(
            "SYMBOL\tP_ANALYTICAL\tQ_ANALYTICAL", "gene_name\tpallsubs_cv\tqallsubs_cv",
            "SYMBOL\tP_VALUE\tQ_VALUE", "GENE\tMin p-value\tq-value",
            "HUGO_SYMBOL\tP_VALUE\tQ_VALUE", "gene\tp_pos\tq_pos", "Name\tSignificance\tFDR");
    private static final String CGC = "Gene Symbol\nA\nB\n";
    private static final String ROWS = "C\t.03\t.04\nB\t.02\t.03\nA\t.01\t.02\nD\t.04\t.05\n";
    private static final List<String> TABLES = List.of("weights.tsv", "method-qc.tsv",
            "ballots.tsv", "pvalues.tsv", "ranking.tsv");

    private Path fit(String label, int exit, String top, String cgc, String rows, int active) throws IOException {
        Path fixture = Files.createDirectory(root.resolve(label));
        Path out = fixture.resolve("out");
        var args = new ArrayList<>(List.of("fit", "--out", out.toString(), "--cgc",
                Files.writeString(fixture.resolve("cgc.tsv"), cgc).toString()));
        if (top != null) args.addAll(List.of("--top", top));
        for (int i = 0; i < HEADERS.size(); i++) {
            String method = IntogenTables.METHODS.get(i);
            Path input = fixture.resolve(method + ".tsv");
            if (rows != null || i != HEADERS.size() - 1) {
                Files.writeString(input, HEADERS.get(i) + "\n" + (i < active ? rows : ""));
            }
            args.addAll(List.of("--" + method, input.toString()));
        }
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(exit, IntogenCli.run(args.toArray(String[]::new), log, log), bytes::toString);
        }
        String status = Files.readString(out.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":" + exit), status);
        String warning = Files.readString(out.resolve("WARNINGS.md"));
        assertFalse(Files.exists(out.resolve("work")));
        assertFalse(Files.exists(out.resolve("products")));
        if (exit == 0) {
            assertTrue(status.contains("\"completed-with-warnings\""), status);
            for (String name : TABLES) assertTrue(Files.isRegularFile(out.resolve(name)), name);
            assertTrue(warning.contains("header only"), warning);
        } else {
            assertTrue(status.contains(exit == 3 ? "\"skipped\"" : "\"failed\""), status);
            String marker = exit == 3 ? "SKIP3" : "FAIL2";
            assertTrue(warning.contains(marker), warning);
            assertTrue(bytes.toString(StandardCharsets.UTF_8).contains(marker));
            try (var files = Files.list(out)) {
                var diagnostics = Set.of("manifest.yaml", "analysis-status.json", "WARNINGS.md");
                files.forEach(p -> assertTrue(diagnostics.contains(p.getFileName().toString()), p.toString()));
            }
        }
        return out;
    }

    @Test void equalActiveMethodsShareWeightAndTheOtherThreeDoNotVote() throws IOException {
        Path out = fit("equal", 0, null, CGC, ROWS, 4);
        double[] weights = IntogenTables.weights(out.resolve("weights.tsv"));
        assertArrayEquals(new double[]{.25, .25, .25, .25, 0, 0, 0}, weights, 1e-9);
        try (var table = IntogenTables.open(out.resolve("weights.tsv"), List.of("Objective_Function"))) {
            var rows = table.getRecords();
            assertEquals(1, rows.size());
            double objective = Double.parseDouble(rows.get(0).get("Objective_Function"));
            assertTrue(Double.isFinite(objective) && objective < 0);
        }
        assertEquals(8, Files.readAllLines(out.resolve("method-qc.tsv")).size());
        assertEquals(17, Files.readAllLines(out.resolve("ballots.tsv")).size());
        try (var table = IntogenTables.open(out.resolve("ranking.tsv"), List.of("SYMBOL", "RANKING", "CGC"))) {
            var rows = table.getRecords();
            assertEquals(List.of("A", "B", "C", "D"), rows.stream().map(r -> r.get("SYMBOL")).toList());
            assertEquals(List.of("1", "2", "3", "4"), rows.stream().map(r -> r.get("RANKING")).toList());
            assertEquals(List.of("True", "True", "False", "False"), rows.stream().map(r -> r.get("CGC")).toList());
            assertTrue(rows.stream().allMatch(r -> r.get("Total_Bidders").equals("4")));
        }
        for (String depth : List.of("40", "100")) {
            Path other = fit("depth" + depth, 0, depth, CGC, ROWS, 4);
            for (String name : List.of("ranking.tsv", "weights.tsv", "ballots.tsv", "pvalues.tsv"))
                assertEquals(-1L, Files.mismatch(out.resolve(name), other.resolve(name)), name);
        }
    }

    @Test void rankTiesDuplicatesAndMinimumPUseDifferentRules() throws IOException {
        String rows = "A\t.04\t.01\nA\t.04\t.01\nA\t.001\t.03\nA\t.001\t.02\n"
                + "B\t.01\t.01\nC\t.02\t.04\nD\t.03\t.05\n";
        Path out = fit("duplicate", 0, "5", CGC, rows, 4);
        List<String> votes = Files.readAllLines(out.resolve("ballots.tsv"));
        // The exact duplicate consumes no slot. A's last dense rank is three.
        assertEquals(13, votes.size());
        for (String method : IntogenTables.METHODS.subList(0, 4)) {
            assertTrue(votes.contains(method + "\tA\t3"));
            assertTrue(votes.contains(method + "\tB\t1"));
            assertTrue(votes.contains(method + "\tC\t4"));
        }
        try (var table = IntogenTables.open(out.resolve("pvalues.tsv"), List.of("SYMBOL"))) {
            var matrix = table.getRecords();
            assertEquals(4, matrix.size());
            var a = matrix.stream().filter(r -> r.get("SYMBOL").equals("A")).findFirst().orElseThrow();
            assertEquals(.001, Double.parseDouble(a.get("PVALUE_oncodriveclustl")));
            assertEquals(.03, Double.parseDouble(a.get("QVALUE_oncodriveclustl")));
            assertEquals("", a.get("PVALUE_mutpanning"));
            assertTrue(matrix.stream().anyMatch(r -> r.get("SYMBOL").equals("D")));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("repeated gene"));
    }

    @Test void missingMethodFileSkipsTheEntireFit() throws IOException {
        Path out = fit("absent", 3, "40", CGC, null, 0);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("mutpanning"));
    }

    @Test void requiresTheCensusSymbolColumn() throws IOException {
        fit("header", 2, null, "SYMBOL\nA\n", ROWS, 4);
    }

    @Test void refusesAnUninformativeCensus() throws IOException {
        fit("zero", 2, null, "Gene Symbol\nOTHER\n", ROWS, 7);
    }

    @Test void tooFewActiveMethodsCannotMeetTheWeightCap() throws IOException {
        for (int n = 0; n < 4; n++) fit("few" + n, 2, "40", CGC, ROWS, n);
    }

    @Test void rejectsDepthOutsideOneToOneHundred() throws IOException {
        for (String top : List.of("0", "101", "1.5")) fit("top" + top, 2, top, CGC, ROWS, 4);
    }

    @Test void mixedCensusMembershipWithinPTieStopsQualityScoring() throws IOException {
        Path out = fit("ptie", 2, null, CGC, ROWS.replace("C\t.03", "C\t.02"), 4);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("P tie"));
    }

    @Test void differentGenesTiedAcrossTheNominationCutoffRequireReview() throws IOException {
        Path out = fit("qtie", 2, "2", CGC, ROWS.replace(".04\nB", ".03\nB"), 4);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Q tie"));
    }

    @Test void closureMatchesWidestPathsAcrossTiesCyclesAndPartialBallots() {
        // Independent dense max-min Floyd-Warshall reference for the grid evaluator.
        var rng = new java.util.Random(71519);
        var names = List.of("oncodrivefml","oncodriveclustl","dndscv","smregions","cbase","mutpanning","hotmaps");
        for (int n : new int[]{5,16,41,68}) {
            var genes = new ArrayList<String>();
            var census = new java.util.HashSet<String>();
            for (int g=0;g<n;g++) {
                String gene="X"+(100+g);
                genes.add(gene);
                if (rng.nextBoolean()) census.add(gene);
            }
            var votes = new java.util.LinkedHashMap<String,java.util.Map<String,Integer>>();
            for (String method:names) {
                var rank = new java.util.LinkedHashMap<String,Integer>();
                for (String gene:genes) if (votes.isEmpty() || rng.nextBoolean()) rank.put(gene,1+rng.nextInt(n/2+1));
                votes.put(method,rank);
            }
            var evaluator = new IntogenGrid(votes,census,new boolean[7]);
            for (int trial=0;trial<25;trial++) {
                double[] w = rng.ints(7,1,6).mapToDouble(t -> t*0.05).toArray();
                double[][] d = new double[n][n];
                votes.forEach((name,ranks)-> {
                    double weight=w[IntogenTables.METHODS.indexOf(name)];
                    for (int i=0;i<n;i++) for (int j=0;j<n;j++) {
                        if (ranks.getOrDefault(genes.get(i),n+1)<ranks.getOrDefault(genes.get(j),n+1))
                            d[i][j]+=weight;
                    }
                });
                double[][] path = new double[n][n];
                for (int i=0;i<n;i++) for (int j=0;j<n;j++)
                    if (d[i][j]>d[j][i]) path[i][j]=d[i][j];
                for (int k=0;k<n;k++) for (int i=0;i<n;i++) for (int j=0;j<n;j++)
                    path[i][j]=Math.max(path[i][j],Math.min(path[i][k],path[k][j]));
                var losses = new java.util.HashMap<String,Integer>();
                for (int i=0;i<n;i++) {
                    int loss=0;
                    for (int j=0;j<n;j++) if (path[i][j]<path[j][i]) loss++;
                    losses.put(genes.get(i),loss);
                }
                var ordered = new ArrayList<>(genes);
                ordered.sort(java.util.Comparator.comparingInt(losses::get));
                int hit=0;
                double area=0;
                for (int i=0;i<Math.min(40,n);i++) {
                    if (census.contains(ordered.get(i))) hit++;
                    area+=hit*Math.log(2)/((i+1)*Math.log(i+2));
                }
                assertEquals(-area,evaluator.objective(w),2e-14);
            }
        }
    }

    @Test void percentileFenceUsesAllSevenScores() {
        assertEquals(0,IntogenFit.lowerFence(new double[]{0,0,1,2,2,4,5}));
        assertEquals(6.5,IntogenFit.lowerFence(new double[]{0,11,11,13,14,14,17}));
    }
}
