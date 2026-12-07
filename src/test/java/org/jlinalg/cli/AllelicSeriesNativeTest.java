/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class AllelicSeriesNativeTest {
    @TempDir Path temp;
    private int run(String... args) {
        var sink=new PrintStream(new ByteArrayOutputStream());
        return AllelicSeriesCli.run(args,sink,sink);
    }
    @Test void reproducesOriginalMouseSummaryUsingTheSourceIdentityAndNoMafDefaults() throws Exception {
        // Six measured QTL markers, grouped technically by chromosome. Original outputs
        // are from COASTSS 0.1.1.2/0.1.1.5 on the R/qtl hyper phenotype.
        Path input=Files.writeString(temp.resolve("effects.tsv"),"""
                id	anno	beta	se
                D1Mit156	1	-2.9553911477095727	1.0538749812815245
                D1Mit7	1	-3.9816692268303733	1.0373418769456855
                D4Mit41	2	-5.1779722079257251	1.0187056040996292
                D4Mit214	2	-5.7995512820510671	1.0030623198427711
                D15Mit11	3	-2.5682286665384124	1.0552854180720161
                D15Mit53	3	-1.9639999999997539	1.0603668068933927
                """);
        Path out=temp.resolve("mouse");
        assertEquals(0,run("summary","--input",input.toString(),"--out",out.toString()));
        List<String> p=Files.readAllLines(out.resolve("pvalues.tsv"));
        double[] expected={1.8133403219972678e-19,3.0542600457779806e-15,1.8889738086294616e-18,6.0847718522830202e-19};
        for (int i=0;i<4;i++) {
            double value=Double.parseDouble(p.get(i+1).split("\t")[2]);
            assertEquals(Math.log10(expected[i]),Math.log10(value),2e-5,p.get(i+1));
        }
        var effect=Files.readAllLines(out.resolve("betas.tsv")).get(4).split("\t");
        assertEquals(-1.5547122381491374,Double.parseDouble(effect[1]),1e-12);
        assertEquals(.19708168832731998,Double.parseDouble(effect[2]),1e-12);
        assertEquals(8,Files.readAllLines(out.resolve("skat-rho.tsv")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("identity"));
    }
    @Test void ldLookupUsesIdentifiersForBothAxes() throws Exception {
        Path input=Files.writeString(temp.resolve("effects"),"id\tanno\tbeta\tse\nA\t1\t1\t1\nB\t2\t-1\t1\n");
        Path matrix=Files.writeString(temp.resolve("LD"),"id\tB\tA\nA\t0.3\t1\nB\t1\t0.3\n");
        var opts=Map.of("input",input.toString(),"ld",matrix.toString());
        var data=AllelicSeriesInput.read(opts);
        assertArrayEquals(new double[]{1,.3},data.ld()[0]);
        Files.writeString(matrix,"id\tA\tB\nA\t1\t.3\nA\t.3\t1\n");
        assertThrows(IOException.class,()->AllelicSeriesInput.read(opts));
    }
    @Test void rankDeficientLdUsesTheSourceDiagonalAdjustmentForEachComponent() {
        int[] categories={1,2,2,3};
        double[] beta={.4,-.2,.3,.5}, se={.1,.3,.15,.4};
        double[][] ld=new double[4][4];
        for(double[] row:ld) Arrays.fill(row,1);
        var fit=AllelicSeriesSkat.test(categories,beta,se,new double[]{.001,.01,.005,.015},ld,new double[]{1,2,3},1);
        assertTrue(fit.adjustedCovariance());
        assertEquals(.00020354718530302129,fit.p(),3e-10);
        assertArrayEquals(new double[]{1,1,1,1},ld[0]);
        assertFalse(org.jlinalg.genetics.AllelicSeries0112.isPositiveDefinite(ld,false,1e-8));
    }
    @Test void singletonPreservesBurdenAndWarnsWhenSkatIsUnavailable() throws Exception {
        Path in=Files.writeString(temp.resolve("s"),"id\tanno\tbeta\tse\nSNP\t0\t1.2\t1\n");
        Path out=temp.resolve("one");
        assertEquals(0,run("summary","--input",in.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("pvalues.tsv")).contains("allelic_skat\tskat\tNA"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("available burden tests"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("zero-based"));
        assertFalse(Files.exists(out.resolve("skat-rho.tsv")));
    }
    @Test void omnibusMatchesSourceLimitsAndRenormalizesSurvivingWeights() {
        assertEquals(1,AllelicSeriesNative.omnibus(new double[]{.7,1,Double.NaN},new double[]{1,2,3}));
        assertEquals(0,AllelicSeriesNative.omnibus(new double[]{.1,0},new double[]{1,1}));
        assertThrows(IllegalArgumentException.class,()->AllelicSeriesNative.omnibus(new double[]{0,1},new double[]{1,1}));
        assertEquals(.25,AllelicSeriesNative.omnibus(new double[]{.25,Double.NaN,.25},new double[]{1,1,2}),1e-14);
    }
    @Test void missingAndMalformedFilesLeaveActionableStatusWithoutResults() throws Exception {
        Path missing=temp.resolve("missing");
        assertEquals(3,run("summary","--input",temp.resolve("none").toString(),"--out",missing.toString()));
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("Restore"));
        Path input=Files.writeString(temp.resolve("bad"),"id\tanno\tbeta\tse\nX\t1\t1\t0\n");
        Path failed=temp.resolve("failed");
        assertEquals(2,run("summary","--input",input.toString(),"--out",failed.toString()));
        assertFalse(Files.exists(failed.resolve("pvalues.tsv")));
        assertTrue(Files.readString(failed.resolve("analysis-status.json")).contains("failed"));
    }
}
