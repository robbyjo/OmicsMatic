/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DupRadarNativeTest {
    @TempDir Path dir;

    private int run(String op, String name, String... provided) {
        var args = new ArrayList<>(List.of(provided));
        args.add("--out");
        args.add(dir.resolve(name).toString());
        var sink = new PrintStream(new ByteArrayOutputStream());
        return DupRadarNative.run(op, args.toArray(String[]::new), sink, sink);
    }

    private Map<String,String> result(String output) throws Exception {
        try (var reader = Files.newBufferedReader(dir.resolve(output));
             var records = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader)) {
            return records.iterator().next().toMap();
        }
    }

    private int model(String name, String data) throws Exception {
        Path file = dir.resolve(name + ".tsv");
        Files.writeString(file, "ID\tRPK\tdupRate\n" + data);
        return run("fit", name, "--rates", file.toString());
    }

    @Test void distinctMappedDenominatorsAndZeroCountsKeepAllFourteenColumns() throws Exception {
        Path input = dir.resolve("counts.tsv");
        Files.writeString(input, "ID\tgeneLength\tallCountsMulti\tfilteredCountsMulti\tallCounts\tfilteredCounts\n"
                + "gene1\t500\t12.5\t10.5\t4\t3\n"
                + "gene2\t1000\t0\t0\t0\t0\n");
        assertEquals(0, run("rates", "qc", "--counts", input.toString(), "--mapped-multi","2000","--mapped-unique","1000"));
        var first = result("qc/rates.tsv");
        assertEquals(14, first.size());
        assertEquals(.16, Double.parseDouble(first.get("dupRateMulti")));
        assertEquals(.25, Double.parseDouble(first.get("dupRate")));
        assertEquals(12500, Double.parseDouble(first.get("PKMMulti")));
        assertEquals(8000, Double.parseDouble(first.get("RPKM")));
        assertTrue(Files.readAllLines(dir.resolve("qc/rates.tsv")).get(2).contains("NaN"));
        assertTrue(Files.readString(dir.resolve("qc/WARNINGS.md")).contains("Zero all-count"));
    }

    @Test void unweightedBinomialReferenceAndMissingRateOmission() throws Exception {
        assertEquals(0, model("fractions", "a\t0.1\t0\nb\t1\t0.05\nc\t5\t0.5\nd\t10\t0.2\n"
                + "e\t100\t0.85\nf\t1000\t1\nmissing\t0\tNaN\n"));
        var row = result("fractions/fit.tsv");
        assertEquals("6",row.get("genes_used"));
        assertEquals("6",row.get("iterations"));
        assertEquals(-2.5278885274570206,Double.parseDouble(row.get("log_intercept")),1e-12);
        assertEquals(2.1662444744983942,Double.parseDouble(row.get("log_slope")),1e-12);
        assertEquals(Math.exp(2.1662444744983942),Double.parseDouble(row.get("slope")),1e-11);
        assertEquals(.51319619003855144,Double.parseDouble(row.get("deviance")),1e-12);
        assertEquals(7,Files.readAllLines(dir.resolve("fractions/fitted.tsv")).size());
    }

    @Test void constantExpressionRetainsEstimableInterceptAndMissingSlope() throws Exception {
        assertEquals(0, model("rank1","a\t1\t0\nb\t1\t0.25\nc\t1\t0.5\nd\t1\t1\n"));
        var row = result("rank1/fit.tsv");
        assertEquals("1",row.get("rank"));
        assertEquals("NA",row.get("slope"));
        assertEquals(-.25131442791802477,Double.parseDouble(row.get("log_intercept")),1e-12);
        assertTrue(Files.readString(dir.resolve("rank1/WARNINGS.md")).contains("aliased"));
    }

    @Test void separationRetainsLastIterateWithExplicitNonconvergence() throws Exception {
        var input = new StringBuilder();
        for (double x : new double[]{-2,-1,-.01,.01,1,2})
            input.append("g").append(x).append('\t').append(Math.pow(10,x)).append('\t').append(x > 0 ? 1 : 0).append('\n');
        assertEquals(0, model("separation",input.toString()));
        var row = result("separation/fit.tsv");
        assertEquals("false",row.get("converged"));
        assertEquals("25",row.get("iterations"));
        assertEquals(1922.29563222609,Double.parseDouble(row.get("log_slope")),1e-4);
        assertEquals("Inf",row.get("slope"));
        assertTrue(Files.readString(dir.resolve("separation/WARNINGS.md")).contains("did not converge"));
    }

    @Test void absentMalformedAndUnestimableInputsGiveActionableStatuses() throws Exception {
        assertEquals(3,run("fit","absent","--rates",dir.resolve("absent-file.tsv").toString()));
        assertEquals(2,model("undefined","g\t0\tNaN\n"));
        assertFalse(Files.exists(dir.resolve("undefined/fit.tsv")));
        assertTrue(Files.readString(dir.resolve("undefined/WARNINGS.md")).contains("strandedness"));
        assertEquals(2,model("nonfinite","g\t0\t0.5\n"));
        Path bad = dir.resolve("bad-counts.tsv");
        Files.writeString(bad,"ID\tgeneLength\tallCountsMulti\tfilteredCountsMulti\tallCounts\tfilteredCounts\n"
                + "a\t100\t10\t4\t2\t3\n");
        assertEquals(2,run("rates","invalid","--counts",bad.toString(),"--mapped-unique","20","--mapped-multi","20"));
        assertFalse(Files.exists(dir.resolve("invalid/rates.tsv")));
    }
}
