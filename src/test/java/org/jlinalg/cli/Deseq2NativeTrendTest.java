/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Deseq2NativeTrendTest {
    @TempDir Path tmp;
    private int serial;
    private static final String HEADER = "gene\ta\tb\tc\td\te\tf\n";
    // Normalized means in input order are 100, 0, 5, 20 and 10.
    private static final String COUNTS = HEADER + "high\t55\t200\t145\t110\t100\t290\n"
            + "zero\t0\t0\t0\t0\t0\t0\nboundary\t1\t10\t9\t2\t5\t18\n"
            + "mid\t7\t40\t33\t14\t20\t66\nlow\t2\t20\t18\t4\t10\t36\n";

    private Path run(int expected, String counts, String... options) throws IOException {
        Path dest = tmp.resolve("run"+(++serial));
        Path input = Files.writeString(tmp.resolve("counts.tsv"),counts);
        Path factors = Files.writeString(tmp.resolve("factors.tsv"),
                "sample\tsize_factor\na\t1\nb\t2\nc\t1\nd\t2\ne\t1\nf\t2\n");
        var args = new ArrayList<>(List.of("deseq2-normalize","vst","--counts",input.toString(),
                "--factors",factors.toString(),"--out",dest.toString(),"--no-log","--no-config"));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes)) {
            assertEquals(expected,JLinAlgCli.run(args.toArray(String[]::new),stream,stream),bytes::toString);
        }
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        if (expected != 0) {
            String label = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString().contains(label),bytes::toString);
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(label));
            try (var files = Files.list(dest)) {
                assertTrue(files.noneMatch(p -> Files.isDirectory(p) || p.toString().endsWith(".tsv")));
            }
        }
        return dest;
    }

    @Test void groupedMeanRecordsZeroRowsAndReplaysExactly() throws IOException {
        Path groups = Files.writeString(tmp.resolve("groups.tsv"),"sample\tgroup\na\tA\nb\tA\nc\tA\nd\tB\ne\tB\nf\tB\n");
        Path fit = run(0,COUNTS,"--fit","mean","--engine","native","--groups",groups.toString());
        var rows = Files.readAllLines(fit.resolve("gene-dispersions.tsv"));
        assertEquals("gene\tbaseMean\tdispGeneEst\tdispGeneIter",rows.get(0));
        assertEquals(List.of("gene","high","zero","boundary","mid","low"),Files.readAllLines(fit.resolve("fit-rows.tsv")));
        assertEquals(6,rows.size());
        double sum = 0;
        for (int i = 1; i < rows.size(); i++) {
            String[] fields = rows.get(i).split("\t");
            if (i == 2) {
                assertEquals("zero",fields[0]);
                assertEquals(0,Double.parseDouble(fields[1]));
                assertEquals("NA",fields[2]);
                assertEquals("NA",fields[3]);
            } else {
                double dispersion = Double.parseDouble(fields[2]);
                assertTrue(dispersion > 1e-6 && Double.isFinite(dispersion));
                sum += dispersion;
            }
        }
        Path trend = fit.resolve("trend.tsv");
        var parameters = Files.readAllLines(trend);
        assertEquals(2,parameters.size());
        assertTrue(parameters.get(1).startsWith("mean\tmean\t"));
        assertEquals(sum/4,Double.parseDouble(parameters.get(1).split("\t")[2]),1e-12);
        Path replay = run(0,COUNTS,"--trend",trend.toString());
        assertEquals(-1,Files.mismatch(fit.resolve("vst.tsv"),replay.resolve("vst.tsv")));
    }

    @Test void fastFitUsesNormalizedMeansAboveFiveAndTransformsAllRows() throws IOException {
        Path fit = run(0,COUNTS,"--engine","native","--fit","mean","--nsub","2");
        assertEquals(List.of("gene","low","high"),Files.readAllLines(fit.resolve("fit-rows.tsv")));
        var result = Files.readAllLines(fit.resolve("vst.tsv"));
        assertEquals(List.of("gene","high","zero","boundary","mid","low"),
                result.stream().map(line -> line.split("\t")[0]).toList());
        for (String row : result.subList(1,result.size())) {
            String[] values = row.split("\t");
            assertEquals(7,values.length);
            for (int i = 1; i < values.length; i++) assertTrue(Double.isFinite(Double.parseDouble(values[i])));
        }
        run(2,COUNTS,"--engine","native","--fit","mean","--nsub","4");
    }

    @Test void nativeParametricTrendCanBeFrozen() throws IOException {
        Path fit = run(0,COUNTS,"--engine","native","--fit","parametric");
        Path trend = fit.resolve("trend.tsv");
        var rows = Files.readAllLines(trend);
        assertEquals(3,rows.size());
        assertTrue(rows.stream().anyMatch(s -> s.startsWith("parametric\tasymptDisp\t")));
        assertTrue(rows.stream().anyMatch(s -> s.startsWith("parametric\textraPois\t")));
        Path replay = run(0,COUNTS,"--trend",trend.toString());
        assertEquals(-1,Files.mismatch(fit.resolve("vst.tsv"),replay.resolve("vst.tsv")));
    }

    @Test void rejectsMixedOrUnknownEnginesAndInvalidFitData() throws IOException {
        for (String option : List.of("--rscript","--libraries","--timeout"))
            run(2,COUNTS,"--engine","native","--fit","mean",option,"10");
        run(2,COUNTS,"--engine","other","--fit","mean");
        Path trend = Files.writeString(tmp.resolve("frozen.tsv"),"fit\tparameter\tvalue\nmean\tmean\t0.5\n");
        run(2,COUNTS,"--engine","native","--trend",trend.toString());
        run(2,HEADER+"a1\t5\t10\t5\t10\t5\t10\na2\t10\t20\t10\t20\t10\t20\n","--engine","native","--fit","mean");
    }

    @Test void unsupportedLocalFitExplainsHowToProceed() throws IOException {
        Path singular = run(3,COUNTS,"--engine","native","--fit","parametric","--nsub","1");
        assertTrue(Files.readString(singular.resolve("WARNINGS.md")).contains("--engine original"));
        Path skipped = run(3,COUNTS,"--engine","native","--fit","local");
        String warning = Files.readString(skipped.resolve("WARNINGS.md"));
        assertTrue(warning.contains("--rscript") || warning.contains("--trend") || warning.contains("--engine original"),warning);
    }
}
