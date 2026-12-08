/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SeabornNativeTest {
    @TempDir Path tmp;
    private int run(String... args) { return SeabornCli.run(args,System.out,System.err); }
    private Path input(String name,String s) throws IOException { Path p=tmp.resolve(name); Files.writeString(p,s); return p; }

    @Test void numpyBootstrapMatchesReferenceIntegers() {
        long[] seeds={0,42,123456789012L};int[] bounds={7,17,257};
        int[][] expected={{5,4,3,1,2,0,0,0,1,5},{1,13,11,7,7,14,1,11,3,1},{244,145,173,21,45,71,72,122,67,127}};
        for (int k=0;k<seeds.length;k++) {
            SeabornBootstrap rng=new SeabornBootstrap(seeds[k]);int[] actual=new int[10];
            for (int i=0;i<actual.length;i++) actual[i]=rng.index(bounds[k]);
            assertArrayEquals(expected[k],actual);
        }
    }
    @Test void drawsRegressionBandAndOmittedRowsAreVisible() throws IOException {
        Path source=input("measurements.tsv","age\tscore\tcell\n1\t2\tT\n2\t7\tT\n3\t4\tT\n4\t10\tT\nNA\t3\tT\n");
        Path out=tmp.resolve("fit");
        assertEquals(0,run("regplot","--input",source.toString(),"--x","age","--y","score","--hue","cell","--n-boot","50","--out",out.toString()));
        assertEquals(5,Files.readAllLines(out.resolve("points.tsv")).size());
        assertEquals(101,Files.readAllLines(out.resolve("band.tsv")).size());
        assertEquals(2.6,Double.parseDouble(Files.readAllLines(out.resolve("curve.tsv")).get(1).split("\t")[2]),1e-12);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Omitted 1 rows"));
        assertEquals(960,ImageIO.read(out.resolve("figure.png").toFile()).getWidth());
    }
    @Test void weightedKdeUsesUnweightedSupportAndSourceNormalization() throws IOException {
        Path src=input("weighted.tsv","x\tw\tg\n0\t1\tA\n1\t10\tA\n2\t1\tA\n3\t1\tB\n4\t1\tB\n5\t1\tB\n");
        Path out=tmp.resolve("density");
        assertEquals(0,run("kdeplot","--input",src.toString(),"--x","x","--weights","w","--hue","g","--gridsize","11","--out",out.toString()));
        var lines=Files.readAllLines(out.resolve("curve.tsv"));
        assertEquals(23,lines.size());
        assertEquals(-3*Math.pow(3,-.2),Double.parseDouble(lines.get(1).split("\t")[1]),1e-12);
        assertTrue(Files.size(out.resolve("figure.png"))>1000);
    }
    @Test void singularGroupsRetainWarningsAndScatterData() throws IOException {
        Path src=input("constant.tsv","x\ty\n1\t0\n1\t2\n"); Path density=tmp.resolve("kde");
        assertEquals(0,run("kdeplot","--input",src.toString(),"--x","x","--out",density.toString()));
        assertEquals(1,Files.readAllLines(density.resolve("curve.tsv")).size());
        assertTrue(Files.readString(density.resolve("WARNINGS.md")).contains("variation"));
        Path fit=tmp.resolve("fit");
        assertEquals(0,run("regplot","--input",src.toString(),"--x","x","--y","y","--out",fit.toString()));
        assertTrue(Files.exists(fit.resolve("points.tsv"))); assertFalse(Files.exists(fit.resolve("band.tsv")));
    }
    @Test void facetedDensityPreservesLabelsAndGroupsWithIndependentAxes() throws IOException {
        Path src=input("facets.tsv","age\tcohort\tcell\n1\tyoung\tA/B\n2\tyoung\tA/B\n3\told\tA/B\n5\told\tA/B\n40\told\tB\n50\told\tB\n");
        Path out=tmp.resolve("facets");
        assertEquals(0,run("kdeplot","--input",src.toString(),"--x","age","--hue","cohort","--facet","cell","--col-wrap","2","--common-norm","false","--gridsize","20","--out",out.toString()));
        assertEquals("panel-0001\tA/B\t4",Files.readAllLines(out.resolve("panels.tsv")).get(1));
        assertEquals(41,Files.readAllLines(out.resolve("panel-0001/curve.tsv")).size());
        assertEquals(21,Files.readAllLines(out.resolve("panel-0002/curve.tsv")).size());
        assertEquals(960,ImageIO.read(out.resolve("figure.png").toFile()).getWidth());
    }
    @Test void missingInvalidAndExistingOutputsAreHandled() throws IOException {
        Path m=tmp.resolve("missing");
        assertEquals(3,run("scatterplot","--input",tmp.resolve("absent").toString(),"--x","x","--y","y","--out",m.toString()));
        assertTrue(Files.readString(m.resolve("WARNINGS.md")).contains("SKIP3"));
        Path src=input("negative.tsv","x\tw\n1\t-2\n2\t3\n"); Path bad=tmp.resolve("bad");
        assertEquals(2,run("kdeplot","--input",src.toString(),"--x","x","--weights","w","--out",bad.toString()));
        assertFalse(Files.exists(bad.resolve("figure.png")));
        assertEquals(2,run("kdeplot","--input",src.toString(),"--x","x","--out",bad.toString()));
        assertTrue(Files.readString(bad.resolve("WARNINGS.md")).contains("Negative"));
    }
}
