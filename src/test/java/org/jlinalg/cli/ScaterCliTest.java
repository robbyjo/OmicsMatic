/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ScaterCliTest {
    @TempDir Path tmp;

    private Path file(String name,String text) throws Exception {return Files.writeString(tmp.resolve(name),text);}
    private String header() {return "%%MatrixMarket matrix coordinate real general\n";}
    private int fit(String output,String entries,String geneIds,String cellIds,String... options) throws Exception {
        var args=new ArrayList<>(List.of("pca","--input",file(output+".mtx",header()+entries).toString(),
                "--genes",file(output+".genes",geneIds).toString(),"--cells",file(output+".cells",cellIds).toString(),
                "--out",tmp.resolve(output).toString()));
        args.addAll(Arrays.asList(options));
        try (var silent=new PrintStream(OutputStream.nullOutputStream())) {
            return ScaterCli.run(args.toArray(String[]::new),silent,silent);
        }
    }

    private List<String[]> rows(String name) throws Exception {
        return Files.readAllLines(tmp.resolve(name)).stream().skip(1).map(s->s.split("\t")).toList();
    }

    @Test void duplicateCoordinatesImplicitZerosAndSampleVariance() throws Exception {
        // Gene g1 is (0, 1, 2) and g2 is (0, 2, 4). Centered rank is one.
        String matrix="2 3 6\n2 3 5\n1 2 1\n2 3 -1\n2 2 2\n1 3 2\n1 1 0\n";
        for (String solver:List.of("dense","sparse")) {
            assertEquals(0,fit(solver,matrix,"g1\ng2\n","a\nb\nc\n","--components","2","--solver",solver));
            var var=rows(solver+"/variance.tsv");
            assertEquals(5,Double.parseDouble(var.get(0)[1]),1e-12);
            assertEquals(100,Double.parseDouble(var.get(0)[2]),1e-12);
            assertEquals(0,Double.parseDouble(var.get(1)[1]),1e-12);
            var scores=rows(solver+"/embedding.tsv");
            assertEquals(-Math.sqrt(5),Double.parseDouble(scores.get(0)[1]),1e-12);
            assertEquals(0,Double.parseDouble(scores.get(1)[1]),1e-12);
            assertEquals(Math.sqrt(5),Double.parseDouble(scores.get(2)[1]),1e-12);
            assertEquals(List.of("g2","g1"),rows(solver+"/loadings.tsv").stream().map(r->r[0]).toList());
        }
    }

    @Test void selectedFeatureOrderRepeatsAndScaleCutoff() throws Exception {
        String matrix="3 3 4\n1 3 3\n2 2 1e-8\n3 2 6\n3 3 3\n";
        Path subset=file("subset","g3\ng1\ng2\ng1\n");
        assertEquals(0,fit("scaled",matrix,"g1\ng2\ng3\n","a\nb\nc\n","--features",subset.toString(),
                "--ntop","1","--scale","true","--components","8"));
        var load=rows("scaled/loadings.tsv");
        assertEquals(List.of("g3","g1","g1"),load.stream().map(r->r[0]).toList());
        assertEquals(3,rows("scaled/variance.tsv").stream().mapToDouble(r->Double.parseDouble(r[1])).sum(),1e-12);
        String warnings=Files.readString(tmp.resolve("scaled/WARNINGS.md"));
        assertTrue(warnings.contains("1e-8")); assertTrue(warnings.contains("Only 3"));
        assertTrue(warnings.contains("overrides"));
    }

    @Test void tiesRetainAssayOrderAndPartialAxesUseAllSelectedVariance() throws Exception {
        // Equal-variance and orthogonal centered contrasts.
        String m="3 4 6\n1 1 1\n1 2 -1\n2 3 1\n2 4 -1\n3 1 1\n3 2 -1\n";
        assertEquals(0,fit("tied",m,"z\na\nunused\n","a\nb\nc\nd\n","--components","1","--ntop","2"));
        assertEquals(List.of("z","a"),rows("tied/loadings.tsv").stream().map(r->r[0]).toList());
        assertEquals(50,Double.parseDouble(rows("tied/variance.tsv").get(0)[2]),1e-10);
    }

    @Test void centeredLargeOffsetsAndConstantAssay() throws Exception {
        String m="1 3 3\n1 1 10000000000\n1 2 10000000001\n1 3 10000000002\n";
        assertEquals(0,fit("large",m,"gene\n","a\nb\nc\n","--solver","sparse"));
        assertEquals(1,Double.parseDouble(rows("large/variance.tsv").get(0)[1]),1e-13);
        assertEquals(0,fit("zero","2 3 0\n","x\ny\n","a\nb\nc\n","--components","1"));
        assertEquals("NaN",rows("zero/variance.tsv").get(0)[2]);
        assertTrue(Files.readString(tmp.resolve("zero/WARNINGS.md")).contains("constant"));
    }

    @Test void rejectedFilesSuppressPartialCoordinates() throws Exception {
        String m="2 3 1\n1 2 1\n";
        assertEquals(2,fit("unknown",m,"x\ny\n","a\nb\nc\n","--features",file("bad","ghost\n").toString()));
        assertEquals(2,fit("badindex","2 3 1\n3 1 2\n","x\ny\n","a\nb\nc\n"));
        assertEquals(2,fit("short","2 3 2\n1 1 2\n","x\ny\n","a\nb\nc\n"));
        assertEquals(2,fit("dupname",m,"x\ny\n","a\nb\na\n"));
        assertEquals(3,fit("missing",m,"x\ny\n","a\nb\nc\n","--features",tmp.resolve("absent").toString()));
        for (String out:List.of("unknown","badindex","short","dupname","missing"))
            assertFalse(Files.exists(tmp.resolve(out+"/embedding.tsv")));
    }
}
