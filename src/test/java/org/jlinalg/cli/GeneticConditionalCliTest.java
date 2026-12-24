/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GeneticConditionalCliTest {
    @TempDir Path dir;

    private static final String S = "id\tA\tB\tC\nA\t1\t0.5\t0.6\nB\t0.5\t1\t0.3\nC\t0.6\t0.3\t1\n";
    private static final List<String> PAIRS = List.of("A:A","A:B","A:C","B:B","B:C","C:C");

    private static String sampling(List<String> labels, double cross) {
        // Only A:C and B:C vary. Their correlation is +1 when cross = 0.0006.
        var table = new StringBuilder("id\t" + String.join("\t",labels) + "\n");
        for (String row : labels) {
            table.append(row);
            for (String col : labels) {
                double value = switch (row + "," + col) {
                    case "A:C,A:C" -> 0.0009;
                    case "B:C,B:C" -> 0.0004;
                    case "A:C,B:C", "B:C,A:C" -> cross;
                    default -> 0;
                };
                table.append('\t').append(value);
            }
            table.append('\n');
        }
        return table.toString();
    }

    private Path run(int code, String covariance, String sampling, String first, String second) throws IOException {
        Path root = Files.createTempDirectory(dir,"input");
        Path s = root.resolve("S.tsv"), v = root.resolve("V.tsv"), dest = root.resolve("out");
        if (covariance != null) Files.writeString(s,covariance);
        var args = new ArrayList<>(List.of("conditional","--covariance",s.toString(),
                "--first",first,"--second",second,"--out",dest.toString()));
        if (sampling == null) args.addAll(List.of("--point-only","true"));
        else {
            if (!sampling.isEmpty()) Files.writeString(v,sampling);
            args.addAll(List.of("--sampling",v.toString()));
        }
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code,GenomicsemToolsCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        if (code != 0) {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(marker));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
            try (var products = Files.list(dest)) {
                assertFalse(products.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return dest;
    }

    private static String[] beta(Path dest, String trait, String other, String target) throws IOException {
        String prefix = String.join("\t","beta",trait,other,target) + "\t";
        var lines = Files.readAllLines(dest.resolve("estimates.tsv"));
        assertEquals("statistic\ttrait\tother\ttarget\testimate\tse\tz\tp\tlower\tupper",lines.get(0));
        var matches = lines.stream().filter(x -> x.startsWith(prefix)).toList();
        assertEquals(1,matches.size(),prefix);
        return matches.get(0).split("\t",-1);
    }

    @Test void helpExplainsBothInputModes() {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(0,GenomicsemToolsCli.run(new String[]{"conditional","--help"},stream,stream));
        }
        for (String option : List.of("--covariance","--sampling","--point-only","--first","--second","--out"))
            assertTrue(log.toString().contains(option),option);
    }

    @Test void pointOnlyEstimatesBothSlopesWithoutInventingInference() throws IOException {
        var dest = run(0,S,null,"A","B");
        assertEquals(.6,Double.parseDouble(beta(dest,"A","B","C")[4]),1e-12);
        assertEquals(0,Double.parseDouble(beta(dest,"B","A","C")[4]),1e-12);
        var rows = Files.readAllLines(dest.resolve("estimates.tsv"));
        for (String line : rows.subList(1,rows.size())) {
            String[] fields = line.split("\t",-1);
            assertEquals(10,fields.length);
            for (int j=5; j<10; j++) assertEquals("NA",fields[j],line);
        }
    }

    @Test void singularSamplingCovarianceContributesItsCrossTerms() throws IOException {
        assertEquals(PAIRS,GenomicsemData.pairs(List.of("A","B","C")));
        var dest = run(0,S,sampling(PAIRS,.0006),"A","B");
        String[] a = beta(dest,"A","B","C"), b = beta(dest,"B","A","C");
        // With fixed predictor correlation r, beta_A = (r_AC - r*r_BC)/(1-r*r).
        assertEquals((.03 - .5*.02)/.75,Double.parseDouble(a[5]),1e-12);
        assertEquals((.02 - .5*.03)/.75,Double.parseDouble(b[5]),1e-12);
        assertEquals(22.5,Double.parseDouble(a[6]),1e-9);
        assertEquals(1,Double.parseDouble(b[7]),1e-10);
        assertTrue(Double.parseDouble(a[8]) < .6 && Double.parseDouble(a[9]) > .6);
        var independent = run(0,S,sampling(PAIRS,0),"A","B");
        assertEquals(Math.sqrt(.0009 + .25*.0004)/.75,
                Double.parseDouble(beta(independent,"A","B","C")[5]),1e-12);
    }

    @Test void labelsSelectPredictorsAndAllOtherTraitsBecomeTargets() throws IOException {
        String reordered = "id\tD\tB\tC\tA\nD\t1\t-0.4\t-0.12\t-0.2\nB\t-0.4\t1\t0.3\t0.5\n"
                + "C\t-0.12\t0.3\t1\t0.6\nA\t-0.2\t0.5\t0.6\t1\n";
        Path dest = run(0,reordered,null,"B","A");
        assertEquals(.6,Double.parseDouble(beta(dest,"A","B","C")[4]),1e-12);
        assertEquals(-.4,Double.parseDouble(beta(dest,"B","A","D")[4]),1e-12);
        assertEquals(0,Double.parseDouble(beta(dest,"A","B","D")[4]),1e-12);
    }

    @Test void twoTraitInputSupportsDecompositionWithoutExternalTarget() throws IOException {
        var dest = run(0,"id\tA\tB\nA\t0.5\t0.2\nB\t0.2\t0.4\n",null,"A","B");
        assertTrue(Files.readAllLines(dest.resolve("estimates.tsv")).size()>1);
    }

    @Test void missingFilesSkipOnlyTheRequestedRun() throws IOException {
        run(3,null,null,"A","B");
        run(3,S,"","A","B");
    }

    @Test void inconsistentLabelsAndPredictorsFailClosed() throws IOException {
        run(2,S,null,"A","A");
        run(2,S,null,"A","unknown");
        run(2,S.replace("id\tA\tB\tC","id\tB\tA\tC"),null,"A","B");
        run(2,S.replace("id\tA\tB\tC","id\tA\tA\tC"),null,"A","B");
        run(2,S,sampling(List.of("A:A","A:C","A:B","B:B","B:C","C:C"),0),"A","B");
        run(2,S,sampling(PAIRS,0).replace("A:B","B:A"),"A","B");
    }

    @Test void invalidTraitOrSamplingCovarianceLeavesNoTables() throws IOException {
        run(2,S.replace("0.6","NaN"),null,"A","B");
        run(2,S.replace("A\t1\t0.5","A\t1\t0.1"),null,"A","B");
        run(2,"id\tA\tB\tC\nA\t1\t0.9\t0.9\nB\t0.9\t1\t-0.9\nC\t0.9\t-0.9\t1\n",null,"A","B");
        run(2,"id\tA\tB\nA\t1\t1\nB\t1\t1\n",null,"A","B");
        run(2,S,sampling(PAIRS,.0007),"A","B");
        run(2,S,sampling(PAIRS,0).replace(Double.toString(.0009),Double.toString(-.0009)),"A","B");
    }

    @Test void nearSingularPredictorsMustNotHideImpossiblePartialCorrelation() throws IOException {
        run(2,"id\tA\tB\tC\nA\t1\t0.999999999999\t1e-6\nB\t0.999999999999\t1\t-1e-6\n"
                + "C\t1e-6\t-1e-6\t1\n",null,"A","B");
    }

    @Test void panelFailureDiscardsEarlierEstimates() throws IOException {
        Files.writeString(dir.resolve("S.tsv"),S);
        Path list = dir.resolve("panels.tsv");
        Files.writeString(list,"panel\tcovariance\tsampling\none\tS.tsv\tNA\ntwo\tmissing.tsv\tNA\n");
        Path dest = dir.resolve("out");
        try (var log = new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(3,GenomicsemToolsCli.run(new String[]{"conditional","--panels",list.toString(),
                    "--point-only","true","--first","A","--second","B","--out",dest.toString()},log,log));
        }
        assertFalse(Files.exists(dest.resolve("estimates.tsv")));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("missing.tsv"));
    }
}
