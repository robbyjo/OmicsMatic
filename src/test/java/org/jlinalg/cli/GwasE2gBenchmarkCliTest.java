/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GwasE2gBenchmarkCliTest {
    @TempDir Path dir;
    private String log;
    private static final String GENES = "Disease\tCredibleSet\tTargetGene\ttruth\tPOPS.Score\tPromoterDistanceToBestSNP\n"
            + "T\tc1\tA\tTRUE\t7\t10\nT\tc1\tB\tFALSE\t7\t1\nT\tc1\tC\tTRUE\t6\t1\nT\tc1\tD\tFALSE\tNA\t20\n"
            + "T\tc2\tX\tFALSE\t4\t5\nT\tc3\tZ\tTRUE\t0.01\t2\nU\tc1\tU1\tTRUE\t1\t1\n";
    private static final String HEADER = "trait\tCredibleSet\tTargetGene\tpredScore\n";

    private String file(String name, String text) throws Exception {
        Path path = dir.resolve(name);
        Files.writeString(path,text);
        return path.toString();
    }
    private int run(String... args) {
        List<String> cmd = new ArrayList<>(List.of("gwas-e2g-benchmark"));
        cmd.addAll(Arrays.asList(args));
        var capture = new ByteArrayOutputStream();
        try (var stream = new PrintStream(capture)) {
            int code = JLinAlgCli.run(cmd.toArray(String[]::new),stream,stream);
            log = capture.toString(StandardCharsets.UTF_8);
            return code;
        }
    }
    private String[] link(String genes,String intersections,String output) {
        return new String[]{"link","--genes",genes,"--intersections",intersections,"--method","model",
                "--biosample","blood","--group","true","--out",output};
    }

    @Test void linkUsesMaxPerGeneMinimumTiesMultipleTruthsAndStablePops() throws Exception {
        Path overlaps = dir.resolve("intersections.compressed");
        try (var zip = new GZIPOutputStream(Files.newOutputStream(overlaps))) {
            zip.write((HEADER + "T\tc1\tA\t4\nT\tc1\tA\t1\nT\tc1\tB\t3\nT\tc1\tC\t3\nT\tc1\tD\t2\n"
                    + "T\tc2\tX\t100\nunknown\tc1\tA\t80\n").getBytes(StandardCharsets.UTF_8));
        }
        Path output = dir.resolve("results");
        String[] args = link(file("genes",GENES),overlaps.toString(),output.toString());
        assertEquals(0,run(args),log);
        List<String> rows = Files.readAllLines(output.resolve("results.tsv"));
        assertEquals(3,rows.size());
        assertTrue(rows.get(1).startsWith("T\tblood\tTRUE\tFALSE\t2\t3\t2\t3\t"));
        assertTrue(rows.get(2).startsWith("T\tblood\tTRUE\tTRUE\t2\t2\t1\t3\t"));
        assertEquals(2.0/3.0,Double.parseDouble(rows.get(1).split("\t")[8]),1e-15);
        List<String> ranks = Files.readAllLines(output.resolve("rankings.tsv"));
        assertTrue(ranks.contains("T\tc1\tC\tmodel\t3.0\t2\tTRUE\tTRUE\tFALSE"));
        assertTrue(ranks.contains("T\tc1\tD\tmodel\t2.0\t4\tFALSE\tFALSE\tFALSE"));
        assertEquals(2,run(args));
        assertEquals(rows,Files.readAllLines(output.resolve("results.tsv")));
    }

    @Test void baselineFiltersUniverseAndUsesOriginalTieOrderAndUnmatchedLeftJoin() throws Exception {
        String tss = String.join("",List.of("A","B","C","D","X").stream()
                .map(gene -> "chr1\t0\t1\t" + gene + "\t0\t+\tID\tprotein_coding\n").toList());
        Path out = dir.resolve("baseline");
        assertEquals(0,run("baseline","--genes",file("genes",GENES),"--tss",file("tss",tss),"--out",out.toString()),log);
        List<String> rows = Files.readAllLines(out.resolve("results.tsv"));
        assertEquals(3,rows.size());
        assertTrue(rows.get(1).startsWith("T\tPoPS\t3\t3\t1\t2\t"));
        assertTrue(rows.get(2).startsWith("T\tdistanceToTSS\t3\t3\t1\t2\t"));
        List<String> ranks = Files.readAllLines(out.resolve("rankings.tsv"));
        assertTrue(ranks.contains("T\tc1\tB\tdistanceToTSS\t1.0\t1\tTRUE\tFALSE\tTRUE"));
        assertTrue(ranks.contains("T\tc1\tC\tdistanceToTSS\t1.0\t2\tTRUE\tTRUE\tFALSE"));
        assertTrue(ranks.contains("T\tc1\tD\tPoPS\tNA\t4\tFALSE\tFALSE\tFALSE"));
    }

    @Test void sourceZeroPrecisionBoundsAndNoOverlapTraitOmission() throws Exception {
        Path out = dir.resolve("zeros");
        assertEquals(0,run(link(file("genes",GENES),file("ints",HEADER+"T\tunmatched\tOUT\t0.5\n"),out.toString())),log);
        List<String> rows = Files.readAllLines(out.resolve("results.tsv"));
        assertEquals(3,rows.size());
        List<String> h = Arrays.asList(rows.get(0).split("\t"));
        String[] row = rows.get(1).split("\t");
        assertEquals(0.0,Double.parseDouble(row[h.indexOf("precision")]));
        assertEquals(-0.4899909961350135,Double.parseDouble(row[h.indexOf("CI_precision_low")]),1e-14);
        assertEquals(0.4899909961350135,Double.parseDouble(row[h.indexOf("CI_precision_high")]),1e-14);
        assertEquals(1,Files.readAllLines(out.resolve("rankings.tsv")).size());
    }

    @Test void originalMissingMaxPropagatesWithMissingValuesRankedLastAndSeparately() throws Exception {
        Path out = dir.resolve("missing-scores");
        String ints = HEADER + "T\tc1\tA\t9\nT\tc1\tA\tNA\nT\tc1\tB\t2\nT\tc1\tC\tNA\n";
        assertEquals(0,run(link(file("genes",GENES),file("ints",ints),out.toString())),log);
        var ranks = Files.readAllLines(out.resolve("rankings.tsv"));
        assertTrue(ranks.contains("T\tc1\tA\tmodel\tNA\t2\tTRUE\tTRUE\tTRUE"));
        assertTrue(ranks.contains("T\tc1\tC\tmodel\tNA\t3\tFALSE\tTRUE\tFALSE"));
    }

    @Test void reportsMissingMalformedAndInvalidFlagsWithoutPublishingGeneTables() throws Exception {
        String genes = file("genes",GENES);
        Path skip = dir.resolve("skip");
        assertEquals(3,run(link(genes,dir.resolve("absent").toString(),skip.toString())),log);
        assertTrue(Files.readString(skip.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(skip.resolve("results.tsv")));
        Path unmatched = dir.resolve("unmatched");
        assertEquals(2,run(link(genes,file("no-match",HEADER+"anotherTrait\tc1\tA\t2\n"),unmatched.toString())),log);
        assertTrue(Files.readString(unmatched.resolve("WARNINGS.md")).contains("No intersection trait"));
        assertFalse(Files.exists(unmatched.resolve("results.tsv")));
        Path failed = dir.resolve("failed");
        assertEquals(2,run(link(genes,file("bad","trait\tmissing\n"),failed.toString())),log);
        assertTrue(Files.readString(failed.resolve("WARNINGS.md")).contains("CredibleSet"));
        assertFalse(Files.exists(failed.resolve("rankings.tsv")));
        assertEquals(2,run("baseline","--genes",genes,"--tss",genes,"--out",dir.resolve("bad-alpha").toString(),"--alpha","1"));
    }
}
