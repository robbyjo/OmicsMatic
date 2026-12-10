/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FameNativeCliTest {
    @TempDir Path dir;
    private static final int[][] CALLS = {
        {0,2,1,2,1,0,0,1}, {1,0,2,2,1,0,1,2}, {2,1,0,1,2,0,1,0},
        {1,1,0,0,2,2,0,1}, {2,0,0,2,2,1,0,2}, {0,1,1,2,1,1,0,2}
    };
    private static final double[] Y = {-1.2,.4,2.4,-.6,-1.4,.6,-1.3,1.1};

    private void fixture() throws Exception {
        StringBuilder fam = new StringBuilder(), ph = new StringBuilder("FID IID trait\n");
        for (int i=0; i<Y.length; i++) {
            fam.append(i+1).append(" id 0 0 0 -9\n");
            ph.append(i+1).append(".0 id ").append(Y[i]).append('\n');
        }
        Files.writeString(dir.resolve("p.fam"),fam);
        Files.writeString(dir.resolve("ph"),ph);
        var bim = new StringBuilder();
        var bed = new ByteArrayOutputStream();
        bed.write(new byte[]{0x6c,0x1b,1});
        int[] bits = {0,2,3};
        for (int j=0; j<CALLS.length; j++) {
            bim.append("1\tv").append(j+1).append("\t0\t").append(j+1).append("\tA\tC\n");
            for (int start=0; start<Y.length; start+=4) {
                int packed = 0;
                for (int k=0; k<4; k++) packed |= bits[CALLS[j][start+k]] << (2*k);
                bed.write(packed);
            }
        }
        Files.writeString(dir.resolve("p.bim"),bim);
        Files.write(dir.resolve("p.bed"),bed.toByteArray());
        Files.writeString(dir.resolve("ann"),"1 0\n0 1\n".repeat(3));
    }

    private int cli(String variant, String dest, String... extra) {
        var args = new java.util.ArrayList<>(java.util.List.of("--bfile",dir.resolve("p").toString(),
                "--phenotypes",dir.resolve("ph").toString(),"--sample-key","fid","--annotation",
                dir.resolve("ann").toString(),"--gxg-bin","0","--variant",variant,"--out",dir.resolve(dest).toString()));
        args.addAll(Arrays.asList(extra));
        var sink = new PrintStream(new ByteArrayOutputStream());
        return FameNativeCli.run(args.toArray(String[]::new),sink,sink);
    }

    @Test void originalFocalCenteringAndAnalyticSeMatchIndependentDenseMatrix() throws Exception {
        fixture();
        assertEquals(0,cli("v1","inside"));
        var values = Files.readAllLines(dir.resolve("inside/components.tsv"));
        assertEquals(5,values.size());
        var gxg = values.get(3).split("\t");
        assertArrayEquals(new String[]{"v1","1","1","1","gxg"},Arrays.copyOf(gxg,5));
        assertEquals(.0336308051887558,Double.parseDouble(gxg[5]),1e-12);
        assertEquals(.0849292948445465,Double.parseDouble(gxg[6]),1e-12);
        assertEquals(-.23302426986501,Double.parseDouble(values.get(2).split("\t")[5]),1e-12);
        assertTrue(Files.readString(dir.resolve("inside/WARNINGS.md")).contains("Exact trace"));
        assertEquals(0,cli("v2","outside"));
        var outside = Files.readAllLines(dir.resolve("outside/components.tsv")).get(3).split("\t");
        assertEquals(-.299624040666558,Double.parseDouble(outside[5]),1e-12);
        assertEquals(.313362976970638,Double.parseDouble(outside[6]),1e-12);
    }

    @Test void orthogonalProbesReproduceExactTraces() throws Exception {
        fixture();
        var panel = SmeInputs.read(dir.resolve("p"),dir.resolve("ph"),"trait","fid");
        var operator = new FameMoments(panel.x(),new int[]{0,1,0,1,0,1},2,0,0,
                FameInputs.focalMeanOverSd(dir.resolve("p"),"v1"));
        int n = panel.y().length;
        double[][] z = new double[n][n];
        for (int i=0; i<n; i++) z[i][i]=Math.sqrt(n);
        var exact = operator.fit(panel.y(),null);
        var matched = operator.fit(panel.y(),z);
        assertArrayEquals(exact.vc(),matched.vc(),1e-12);
        assertArrayEquals(exact.se(),matched.se(),1e-12);
        assertArrayEquals(new int[]{3,3,2},exact.sizes());
    }

    @Test void invalidAnnotationAndRandomlyImputedVariantsAreDiagnosed() throws Exception {
        fixture();
        Path ann = dir.resolve("ann");
        Files.writeString(ann,"1 1\n1 0\n".repeat(3));
        assertEquals(2,cli("v1","bad-annotation"));
        assertTrue(Files.readString(dir.resolve("bad-annotation/WARNINGS.md")).contains("exactly one 1"));
        Files.writeString(ann,"1 0\n0 1\n".repeat(3));
        byte[] bed = Files.readAllBytes(dir.resolve("p.bed"));
        bed[4] = (byte)((bed[4] & ~3) | 1);
        Files.write(dir.resolve("p.bed"),bed);
        assertEquals(2,cli("v1","missing"));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("missing BED genotype"));
        assertFalse(Files.exists(dir.resolve("missing/components.tsv")));
    }

    @Test void missingPartnersAndRankDeficientCovariatesExplainFailure() throws Exception {
        fixture();
        Files.writeString(dir.resolve("ann"),"1 0\n"+"0 1\n".repeat(5));
        assertEquals(2,cli("v1","empty"));
        var cov = new StringBuilder("FID IID sex duplicate\n");
        for (int i=0; i<8; i++) cov.append(i+1).append(" id ").append(i%2).append(' ').append(i%2).append('\n');
        Path path = dir.resolve("cov");
        Files.writeString(path,cov);
        Files.writeString(dir.resolve("ann"),"1 0\n0 1\n".repeat(3));
        assertEquals(2,cli("v1","singular","--covariates",path.toString()));
        assertTrue(Files.readString(dir.resolve("singular/WARNINGS.md")).contains("Rank-deficient"));
    }
}
