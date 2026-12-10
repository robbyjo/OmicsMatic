/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;

import static org.junit.jupiter.api.Assertions.*;

class MajiqtlFdrCliTest {
    @TempDir Path root;

    private int run(String... args) {
        var capture = new PrintStream(new ByteArrayOutputStream());
        return MajiqtlFdrCli.run(args, capture, capture);
    }

    private static String record(String gene, String p, String last) {
        String[] values = new String[16];
        Arrays.fill(values, p);
        values[15] = last;
        return gene + " chr22 100 200 + 0.011 J V " + String.join(" ", values) + "\n";
    }

    @Test void keepsComparatorSeparateAndAllTiedOptimalColumns() throws Exception {
        Path input = root.resolve("genes");
        Files.writeString(input, record("A","0.025","NA") + record("B","0.9","nan"));
        Path out = root.resolve("result");
        assertEquals(0,run("--input",input.toString(),"--out",out.toString()));
        List<String> summary = Files.readAllLines(out.resolve("summary.tsv"));
        assertEquals(17,summary.size());
        assertEquals("unweighted\t2\t0\t1\t1\tfalse",summary.get(1));
        assertEquals("lambda_0\t2\t0\t1\t1\ttrue",summary.get(2));
        assertEquals("lambda_10\t0\t2\t0\t0\tfalse",summary.get(16));
        assertEquals(14, summary.stream().filter(line -> line.endsWith("\ttrue")).count());
        List<String> rows = Files.readAllLines(out.resolve("adjusted.tsv"));
        assertEquals(33,rows.size());
        assertTrue(rows.get(1).endsWith("\tunweighted\t0.025\t0.05\ttrue"));
        assertTrue(rows.get(31).endsWith("\tlambda_10\tNA\tNA\tNA"));
    }

    @Test void repeatedGenesRequireExplicitRowLevelFamily() throws Exception {
        Path input = root.resolve("shards");
        Files.writeString(input,record("A","0.001","0") + record("A","0.002","0") + record("B","0.5","0"));
        Path error = root.resolve("error");
        assertEquals(2,run("--input",input.toString(),"--out",error.toString()));
        assertTrue(Files.readString(error.resolve("WARNINGS.md")).contains("--duplicate-genes rows"));
        assertFalse(Files.exists(error.resolve("adjusted.tsv")));
        Path out = root.resolve("each");
        assertEquals(0,run("--input",input.toString(),"--duplicate-genes","rows","--out",out.toString()));
        List<String> summary = Files.readAllLines(out.resolve("summary.tsv"));
        assertEquals("lambda_0\t3\t0\t2\t1\tfalse",summary.get(2));
        assertEquals("lambda_10\t3\t0\t3\t2\ttrue",summary.get(16));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("separate hypotheses"));
    }

    @Test void invalidProbabilityProducesNoScientificOutput() throws Exception {
        Path input = root.resolve("bad");
        Files.writeString(input,record("A","0.2","Infinity"));
        Path out = root.resolve("error");
        assertEquals(2,run("--input",input.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("line 1 lambda_10"));
        assertFalse(Files.exists(out.resolve("summary.tsv")));
    }
    @Test void acceptsNativeGeneTablesAndCustomWeightGrids() throws Exception {
        Path input = root.resolve("native"), out = root.resolve("fdr");
        String header = "gene\tlambda\tvariants\tjunctions\tnull_draws\tlead_variant\tlead_junction"
                + "\tlead_nominal_p\tmaxT_quantile\tscale\tcalibration_volume\tobserved_max_margin"
                + "\texceedances\tsgene_p\tstatus\n";
        String first = "B\t2.50\t2\t1\t100\tS1\tJ1\t0.01\t2\t1\t0.9\t3\t1\t0.01\tOK\n";
        String second = "A\t0\t1\t1\t100\tS2\tJ2\t0.8\tNA\tNA\tNA\tNA\tNA\tNA\tMISSING_NULL\n";
        Files.writeString(input,header + first + second);
        assertEquals(0,run("--input",input.toString(),"--format","weighted-test","--out",out.toString()));
        var summary = Files.readAllLines(out.resolve("summary.tsv"));
        assertEquals("lambda_0\t0\t2\t0\t0\tfalse",summary.get(1));
        assertEquals("lambda_2.5\t1\t1\t1\t1\ttrue",summary.get(2));
        assertTrue(Files.readString(out.resolve("adjusted.tsv")).contains("B\tNA\tNA\tNA\tNA\t0.01\tJ1\tS1"));
        Files.writeString(input,header + first + first);
        Path error = root.resolve("duplicate");
        assertEquals(2,run("--input",input.toString(),"--format","weighted-test","--out",error.toString()));
        assertTrue(Files.readString(error.resolve("WARNINGS.md")).contains("Repeated gene/lambda pair"));
    }
    @Test void readsTheCombinedUpstreamHeader() throws Exception {
        Path input=root.resolve("genes.tsv"),out=root.resolve("adjusted");
        String header = "gene chrom start end strand lead_p junction_id variant_id unweighted_p "
                + "lambda_0 lambda_0.25 lambda_0.5 lambda_0.75 lambda_1 lambda_1.5 lambda_2 lambda_2.5 "
                + "lambda_3 lambda_3.5 lambda_4 lambda_4.5 lambda_5 lambda_7.5 lambda_10";
        Files.writeString(input,header.replace(' ','\t')+"\n"+record("G","0.02","0.6"));
        assertEquals(0,run("--input",input.toString(),"--out",out.toString()));
        assertEquals("unweighted\t1\t0\t1\t1\tfalse",Files.readAllLines(out.resolve("summary.tsv")).get(1));
    }
}
