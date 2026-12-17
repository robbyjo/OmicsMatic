/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PcaProjectCliTest {
    @TempDir Path tmp;
    private static final double EPS = 1e-11;
    private static final String REFERENCE = "id\tx\ty\tz\n"
            + "r1\t-2\t0\t1\nr2\t-1\t-1\t0\nr3\t0\t1\t2\n"
            + "r4\t0\t-1\t4\nr5\t1\t0\t0\nr6\t2\t1\t5\n";
    private static final String TARGETS = "id\tx\ty\tz\nt1\t0.3\t0.5\t3\nt2\t-0.4\t-0.2\t1.5\n";
    private static final String LOADINGS = "feature\tcenter\tscale\tPC1\tPC2\n"
            + "x\t0\t1\t1\t0\ny\t0\t1\t0\t1\nz\t0\t1\t0\t0\n";
    private static final String SPECTRUM = "component\tsingular\tproportion\nPC1\t4\t0.64\nPC2\t3\t0.36\n";
    private static final String SCORES = "id\tnorm2\tPC1\tPC2\nt1\t6\t1\t2\n";

    private String file(String data) throws IOException {
        return Files.writeString(Files.createTempFile(tmp,"data",".tsv"), data).toString();
    }

    private Path run(int code, String mode, String input, String... options) throws IOException {
        Path dest = Files.createTempDirectory(tmp,"call").resolve("new");
        var args = new ArrayList<>(List.of(mode, "--input", input, "--out", dest.toString()));
        args.addAll(List.of(options));
        var buffer = new ByteArrayOutputStream();
        try (var log = new PrintStream(buffer)) {
            assertEquals(code, PcaProjectCli.run(args.toArray(String[]::new), log, log), buffer::toString);
        }
        if (code != 0) {
            String tag = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(buffer.toString().contains(tag), buffer::toString);
            if (Files.exists(dest)) {
                assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(tag));
                try (var paths = Files.list(dest)) {
                    assertTrue(paths.noneMatch(p -> p.toString().endsWith(".tsv")));
                }
            }
        }
        return dest;
    }

    private static List<List<String>> read(Path dir, String name, String... columns) throws IOException {
        try (var table = AnalysisFileSupport.open(dir.resolve(name + ".tsv"), columns)) {
            assertEquals(List.of(columns), table.getHeaderNames());
            return table.stream().map(r -> r.toList()).toList();
        }
    }

    private static double at(List<String> row, int col) {
        return Double.parseDouble(row.get(col));
    }

    @Test void fittedTablesRetainAxesAndTotalVariance() throws Exception {
        String input = file(REFERENCE);
        Path model = run(0,"fit",input,"--components","2","--scaling","standard");
        Path defaults = run(0,"fit",input,"--components","2");
        for (String name : List.of("loadings.tsv","reference.tsv","spectrum.tsv"))
            assertArrayEquals(Files.readAllBytes(model.resolve(name)), Files.readAllBytes(defaults.resolve(name)));

        var loadings = read(model,"loadings","feature","center","scale","PC1","PC2");
        assertEquals(List.of("x","y","z"), loadings.stream().map(r -> r.get(0)).toList());
        double[] centers = {0, 0, 2}, scales = {Math.sqrt(2), Math.sqrt(0.8), Math.sqrt(4.4)};
        for (int j = 0; j < 3; j++) {
            assertEquals(centers[j], at(loadings.get(j),1), EPS);
            assertEquals(scales[j], at(loadings.get(j),2), EPS);
        }
        var spectrum = read(model,"spectrum","component","singular","proportion");
        assertEquals(List.of("PC1","PC2"), spectrum.stream().map(r -> r.get(0)).toList());
        var scores = read(model,"reference","id","PC1","PC2");
        assertEquals(6, scores.size());
        for (int k = 0; k < 2; k++) {
            double ss = 0;
            for (int i = 0; i < scores.size(); i++) {
                var row = scores.get(i);
                assertEquals("r"+(i+1), row.get(0));
                ss += at(row,k+1)*at(row,k+1);
            }
            assertEquals(Math.sqrt(ss), at(spectrum.get(k),1), EPS);
            assertEquals(ss / 15.0, at(spectrum.get(k),2), EPS);
        }
        assertTrue(at(spectrum.get(0),2) + at(spectrum.get(1),2) < 1);
    }

    @Test void fitProjectAdjustRoundTripIsExactEvenAfterFeatureReordering() throws Exception {
        var fit = run(0,"fit",file(REFERENCE),"--components","2");
        String spectrum = fit.resolve("spectrum.tsv").toString();
        String[] flags = {"--loadings",fit.resolve("loadings.tsv").toString(),"--spectrum",spectrum};
        var projected = run(0,"project",file(TARGETS),flags);
        var reordered = run(0,"project",file("id\tz\tx\ty\nt1\t3\t0.3\t0.5\nt2\t1.5\t-0.4\t-0.2\n"),flags);
        String warning = Files.readString(reordered.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT);
        assertTrue(warning.contains("order"), warning);
        for (String name : List.of("scores.tsv","oadp.tsv","diagnostics.tsv"))
            assertArrayEquals(Files.readAllBytes(projected.resolve(name)), Files.readAllBytes(reordered.resolve(name)));

        var scores = read(projected,"scores","id","norm2","PC1","PC2");
        var loadings = read(fit,"loadings","feature","center","scale","PC1","PC2");
        var adjusted = read(projected,"oadp","id","PC1","PC2");
        var diagnostics = read(projected,"diagnostics","id","rho","gap","condition_ratio");
        double[][] targets = {{0.3,0.5,3},{-0.4,-0.2,1.5}};
        for (var table : List.of(scores,adjusted,diagnostics))
            assertEquals(List.of("t1","t2"), table.stream().map(r -> r.get(0)).toList());
        for (int i = 0; i < targets.length; i++) {
            double norm2 = 0;
            double[] expected = new double[2];
            for (int j = 0; j < 3; j++) {
                var axis = loadings.get(j);
                double z = (targets[i][j] - at(axis,1)) / at(axis,2);
                norm2 += z*z;
                for (int k = 0; k < 2; k++) expected[k] += z*at(axis,k+3);
            }
            assertEquals(norm2, at(scores.get(i),1), EPS);
            for (int k = 0; k < 2; k++) {
                assertEquals(expected[k], at(scores.get(i),k+2), EPS);
                assertTrue(Double.isFinite(at(adjusted.get(i),k+1)));
            }
            for (int j = 1; j <= 3; j++) assertTrue(at(diagnostics.get(i),j) > 0);
        }
        var replay = run(0,"adjust",projected.resolve("scores.tsv").toString(),"--spectrum",spectrum);
        for (String name : List.of("oadp.tsv","diagnostics.tsv"))
            assertArrayEquals(Files.readAllBytes(projected.resolve(name)), Files.readAllBytes(replay.resolve(name)));
    }

    @Test void productAcceptsNonorthogonalCoefficientsWithArbitraryNames() throws Exception {
        var weights = file("feature\tcenter\tscale\ttrend\ttotal\nx\t1\t2\t2\t3\ny\t3\t4\t1\t-1\n");
        var product = run(0,"product",file("id\tx\ty\na\t5\t-1\n"),"--loadings",weights);
        var result = read(product,"scores","id","norm2","trend","total");
        assertEquals(1, result.size());
        var row = result.get(0);
        assertEquals("a", row.get(0));
        // Standardized input (2,-1), full squared norm 5.
        assertEquals(5, at(row,1), EPS);
        assertEquals(3, at(row,2), EPS);
        assertEquals(7, at(row,3), EPS);
        assertFalse(Files.exists(product.resolve("oadp.tsv")));
        assertFalse(Files.exists(product.resolve("diagnostics.tsv")));
    }

    @Test void missingDependenciesAreSkipped() throws Exception {
        String absent = tmp.resolve("absent.tsv").toString();
        run(3,"fit",absent,"--components","2");
        run(3,"product",file(TARGETS),"--loadings",absent);
        run(3,"project",file(TARGETS),"--loadings",absent,"--spectrum",file(SPECTRUM));
        run(3,"project",file(TARGETS),"--loadings",file(LOADINGS),"--spectrum",absent);
        run(3,"adjust",file(SCORES),"--spectrum",absent);
    }

    @Test void fitRejectsBadOptionsAndMalformedData() throws Exception {
        String ref = file(REFERENCE);
        run(2,"fit",ref);
        run(2,"fit",ref,"--components","4");
        run(2,"fit",ref,"--components","2","--scaling","unknown");
        run(2,"fit",file("id\tx\ny\t1\nz\t1\n"),"--components","1");
        run(2,"fit",file(REFERENCE.replace("-2","NaN")),"--components","2");
        run(2,"fit",file(REFERENCE.replace("r6\t2\t1\t5","r6\t2\t1")),"--components","2");
        run(2,"unknown",ref);
    }

    @Test void projectionChecksFeaturesScaleAndOrthonormality() throws Exception {
        String target = file(TARGETS);
        String d = file(SPECTRUM);
        String v = file(LOADINGS);
        run(2,"project",file(TARGETS.replace("\tz\n","\tw\n")),"--loadings",v,"--spectrum",d);
        run(2,"project",target,"--loadings",file(LOADINGS.replace("1\t1\t0\n","1\t2\t0\n")),"--spectrum",d);
        run(2,"project",target,"--loadings",file(LOADINGS.replace("y\t0\t1\t0\t1","y\t0\t1\t0\t0").replace("x\t0\t1\t1\t0","x\t0\t1\t1\t1")),"--spectrum",d);
        run(2,"product",target,"--loadings",file(LOADINGS.replace("z\t0\t1","z\t0\t0")));
        run(2,"product",target,"--loadings",file(LOADINGS.replace("z\t0\t1","x\t0\t1")));
    }

    @Test void adjustmentRejectsImpossibleNormAndInvalidSpectrum() throws Exception {
        String scores = file(SCORES);
        String spectrum = file(SPECTRUM);
        run(2,"adjust",file(SCORES.replace("\t6\t","\t1\t")),"--spectrum",spectrum);
        run(2,"adjust",file(SCORES.replace("\t6\t","\t-1\t")),"--spectrum",spectrum);
        for (String value : List.of("0","5","Infinity"))
            run(2,"adjust",scores,"--spectrum",file(SPECTRUM.replace("PC2\t3","PC2\t"+value)));
    }
}
