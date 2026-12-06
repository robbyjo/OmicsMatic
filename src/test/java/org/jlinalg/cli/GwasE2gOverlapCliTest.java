/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GwasE2gOverlapCliTest {
    @TempDir Path dir;
    private Path file(String name, String contents) throws IOException {
        return Files.writeString(dir.resolve(name), contents);
    }
    private int run(String mode, String... args) {
        var command = new ArrayList<>(List.of(mode));
        command.addAll(List.of(args));
        command.addAll(List.of("--out",dir.resolve("out").toString()));
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return GwasE2gOverlapCli.run(command.toArray(String[]::new),stream,stream);
        }
    }
    private List<Map<String,String>> results() throws IOException {
        var lines = Files.readAllLines(dir.resolve("out/results.tsv"));
        var cols = lines.get(0).split("\t");
        var rows = new ArrayList<Map<String,String>>();
        for (String line : lines.subList(1, lines.size())) {
            var fields = line.split("\t", -1);
            assertEquals(cols.length, fields.length);
            var row = new HashMap<String,String>();
            for (int i = 0; i < cols.length; i++) row.put(cols[i], fields[i]);
            rows.add(row);
        }
        return rows;
    }
    private Path variants() throws IOException {
        return file("variants.tsv", "chr\tstart\tend\ttrait\nc\t0\t1\tT\nc\t0\t1\tT\nc\t2\t3\tT\nc\t4\t5\tT\nc\t5\t6\tU\n");
    }
    @Test void thresholdedDistinctPositionsAndOriginalTail() throws Exception {
        file("hits","varChr\tvarStart\tvarEnd\ttrait\nc\t0\t1\tT\nc\t0\t1\tT\n");
        Path samples = file("samples","biosample\toverlaps\tbpEnhancers\tnCommonVariantsOverlappingEnhancers\tbiosampleGroup\nB\thits\t10\t2\tFALSE\n");
        assertEquals(0,run("overlap","--variants",variants().toString(),"--samples",samples.toString(),"--background-count","10","--method","M","--trait-groups","T"));
        var rows = results();
        assertEquals(1,rows.size());
        var r = rows.get(0);
        assertEquals("1",r.get(GwasE2gMetrics.GWAS));
        assertEquals("3",r.get(GwasE2gMetrics.ALL));
        assertEquals("TRUE",r.get("traitGroup"));
        assertEquals(31.0/286,Double.parseDouble(r.get("p_enr")),1e-13);
        assertEquals(Math.sqrt(2.0/3)+0.4,Double.parseDouble(r.get("SE_log_enr")),1e-14);
        assertEquals(1.0/3 / 0.2,Double.parseDouble(r.get("enrichment")),1e-14);
    }
    @Test void curveUnionUsesMaxScoresInclusiveCutoffsAndRepeatedThresholds() throws Exception {
        String cols = "varChr\tvarStart\tvarEnd\ttrait\tpredScore\n";
        file("a",cols+"c\t0\t1\tT\t0.5\nc\t2\t3\tT\tNA\n");
        file("b",cols+"c\t0\t1\tT\t0.1\nc\t2\t3\tT\t0.5\n");
        file("bg","varChr\tvarStart\tvarEnd\tpredScore\nc\t6\t7\t0.5\nc\t6\t7\t0.6\n");
        Path samples = file("samples","biosample\toverlaps\tbackgroundOverlaps\nA\ta\tbg\nB\tb\tbg\n");
        Path span = file("span","threshold\n0.5\n0.5\n0.7\n");
        assertEquals(0,run("curve","--variants",variants().toString(),"--samples",samples.toString(),"--background-count","10","--method","M","--biosample","AB","--thresholds",span.toString()));
        var rows = results();
        assertEquals(2, rows.size());
        assertEquals(rows.get(0),rows.get(1));
        var r = rows.get(0);
        assertEquals("2",r.get(GwasE2gMetrics.GWAS));
        assertEquals("1",r.get(GwasE2gMetrics.COMMON));
        assertEquals("TRUE",r.get("biosampleGroup"));
        assertEquals(2 * Double.parseDouble(r.get("p_enr")),Double.parseDouble(r.get("p_adjust_enr")),1e-14);
    }
    @Test void curvePoolingPreservesRowsAndAdjustsWithinThreshold() throws Exception {
        String cols = "method\tthreshold\tnVariantsTotal\tnVariantsOverlappingEnhancers\tnCommonVariantsTotal\tnCommonVariantsOverlappingEnhancers\n";
        Path strata = file("strata",cols+"A\t0.1\t3\t1\t10\t2\nA\t0.1\t3\t1\t10\t2\nB\t0.10\t3\t1\t10\t2\nB\t0.2\t3\t1\t10\t2\n");
        assertEquals(0,run("pool","--type","curve","--input",strata.toString()));
        var rows = results();
        assertEquals(3, rows.size());
        assertEquals("6",rows.get(0).get(GwasE2gMetrics.ALL));
        assertEquals(2 * 31.0/286,Double.parseDouble(rows.get(1).get("p_adjust_enr")),1e-13);
        assertEquals(31.0/286,Double.parseDouble(rows.get(2).get("p_adjust_enr")),1e-13);
    }
    @Test void pooledLinkingKeepsUndefinedPrecision() throws Exception {
        Path strata = file("strata","method\tintersectPoPS\tnCredibleSetsTotal\tnCredibleSetsOverlappingEnhancersCorrectGene\tnCredibleSetsOverlappingEnhancersAnyGene\nA\tTRUE\t2\t0\t0\n");
        assertEquals(0,run("pool","--type","link","--input",strata.toString()));
        var r = results().get(0);
        assertEquals("0.0",r.get("recall"));
        assertEquals("NA",r.get("precision"));
        assertEquals("0.5",r.get("precision_adjust"));
    }
    @Test void pooledBaselineRetainsDistinctScoreMultiplicity() throws Exception {
        Path strata = file("strata","method\tnCredibleSetsTotal\tnCredibleSetGenePredictionsCorrect\tnCredibleSetGenePredictions\nPoPS\t2\t2\t1\n");
        assertEquals(0,run("pool","--type","baseline","--input",strata.toString()));
        assertEquals("2.0",results().get(0).get("precision"));
    }
    @Test void emptyIntersectionFilesFollowOriginalJoinFailure() throws Exception {
        file("empty","varChr\tvarStart\tvarEnd\ttrait\n");
        Path samples = file("samples","biosample\toverlaps\tbpEnhancers\tnCommonVariantsOverlappingEnhancers\tbiosampleGroup\nB\tempty\t10\t2\tFALSE\n");
        assertEquals(2,run("overlap","--variants",variants().toString(),"--samples",samples.toString(),"--background-count","10","--method","M"));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("header-only"));
        assertFalse(Files.exists(dir.resolve("out/results.tsv")));
    }
    @Test void missingInputsGiveActionableSkip() throws Exception {
        assertEquals(3,run("pool","--type","curve","--input",dir.resolve("missing.tsv").toString()));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(dir.resolve("out/results.tsv")));
    }
}
