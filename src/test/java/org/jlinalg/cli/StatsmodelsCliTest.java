/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.jlinalg.stats.StatsmodelsOls;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class StatsmodelsCliTest {
    @TempDir Path tmp;

    @Test void olsMatchesUnweightedInferenceAndMinimumNormCoefficients() {
        double[] y = {2,3,5,4};
        var fit = StatsmodelsOls.fit(new double[][]{{1,1},{1,2},{1,3},{1,4}},y);
        assertEquals(2,fit.rank());
        assertEquals(1,fit.dfModel());
        assertEquals(2,fit.dfResidual());
        assertEquals(1.5,fit.coefficients()[0].estimate(),1e-14);
        assertEquals(.8,fit.coefficients()[1].estimate(),1e-14);
        assertEquals(Math.sqrt(.18),fit.coefficients()[1].standardError(),1e-14);
        assertEquals(.64,fit.rSquared(),1e-14);
        var singular = StatsmodelsOls.fit(new double[][]{{1,1,2},{1,2,4},{1,3,6},{1,4,8}},y);
        assertEquals(2,singular.rank());
        assertEquals(.16,singular.coefficients()[1].estimate(),1e-13);
        assertEquals(.32,singular.coefficients()[2].estimate(),1e-13);
        assertEquals(1.8,singular.sumSquaredResiduals(),1e-13);
    }

    @Test void implicitConstantAndAbsentConstantChangeModelDfAndR2() {
        var implicit = StatsmodelsOls.fit(new double[][]{{0,1},{1,0},{0,1},{1,0}},new double[]{1,2,3,4});
        assertEquals(1,implicit.dfModel());
        assertEquals(.2,implicit.rSquared(),1e-14);
        var origin = StatsmodelsOls.fit(new double[][]{{0},{1},{0},{1}},new double[]{1,2,3,4});
        assertEquals(1,origin.dfModel());
        assertEquals(.6,origin.rSquared(),1e-14);
    }

    @Test void publicSummaryUsesSeparateNormalAndStudentTReferences() throws Exception {
        var f=tmp.resolve("paper.tsv");
        Files.writeString(f,"model\tterm\tstatistic\tdistribution\tdf_resid\testimate\tstd_error\n"
                +"a\tx\t1\tt\t1\t2\t2\nb\ty\t1\tnormal\t\t\t\nc\ty\tNA\tt\t0\t\t\n");
        var out=tmp.resolve("summary");
        assertEquals(0,run("summary","--input",f.toString(),"--out",out.toString()));
        var lines=Files.readAllLines(out.resolve("inference.tsv"));
        assertEquals(.5,Double.parseDouble(lines.get(1).split("\t")[5]),1e-14);
        assertEquals(.317310507862914,Double.parseDouble(lines.get(2).split("\t")[5]),1e-14);
        assertTrue(lines.get(2).endsWith("\t\t\t\t"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Undefined p-values for 1"));
    }

    @Test void groupedCliPreservesTermsAndReportsMissingInputs() throws Exception {
        Path file=tmp.resolve("fit.tsv"),out=tmp.resolve("by");
        Files.writeString(file,"model\tx\ty\nA\t1\t2\nB\t1\t3\nA\t2\t2\nB\t2\t5\nA\t3\t4\nB\t3\t8\n");
        assertEquals(0,run("fit","--method","ols","--response","y","--predictors","x","--by","model",
                "--input",file.toString(),"--out",out.toString()));
        var rows=Files.readAllLines(out.resolve("coefficients.tsv"));
        assertEquals(5,rows.size());
        assertTrue(rows.get(1).startsWith("A\tconst\t"));
        assertTrue(rows.get(4).startsWith("B\tx\t"));
        assertEquals(3,run("fit","--method","ols","--response","y","--input",tmp.resolve("missing.tsv").toString(),
                "--out",tmp.resolve("skip").toString()));
        assertEquals(2,run("fit","--method","ols","--response","y","--input",file.toString(),
                "--freq-weights","x","--out",tmp.resolve("bad").toString()));
    }
    private int run(String... options) {
        var args=new java.util.ArrayList<String>();
        args.add("statsmodels");args.addAll(java.util.List.of(options));args.add("--no-config");args.add("--no-log");
        try(var stream=new PrintStream(new ByteArrayOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new),stream,stream);
        }
    }
}
