/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class XenaCompareTest {
    @TempDir Path tmp;
    private Path put(String name,String content) throws Exception {
        Path file=tmp.resolve(name);
        Files.writeString(file,content);
        return file;
    }
    private int run(String out,String... options) {
        var args=new ArrayList<>(List.of("compare","--expression",tmp.resolve("x").toString(),
            "--phenotype",tmp.resolve("p").toString(),"--out",tmp.resolve(out).toString()));
        args.addAll(Arrays.asList(options));
        try (var stream=new PrintStream(new ByteArrayOutputStream())) {
            return XenaCompare.run(args.toArray(String[]::new),stream,stream);
        }
    }
    private List<String> rows(String out,String name) throws Exception {
        return Files.readAllLines(tmp.resolve(out).resolve(name+".tsv"));
    }

    @Test void literalSpecimenJoinAndSourceUnits() throws Exception {
        put("x","sample\tTCGA-AA-0001-01\tTCGA-AA-0001-06\tB\tC\nG\t0\t2\tNA\t4\n");
        put("p","sampleID\ttissue\nTCGA-AA-0001-06\tLN\nB\tLN\nTCGA-AA-0001-01\tPrimary\nD\tOther\n");
        Path meta=put("meta","{\"unit\":\"log2(norm_count+1)\",\"version\":\"2017-10-13\"}");
        assertEquals(0,run("out","--gene","G","--group-column","tissue","--expression-metadata",meta.toString()));
        assertEquals(Files.readString(meta),Files.readString(tmp.resolve("out/expression-metadata.json")));
        assertEquals(List.of("G\tTCGA-AA-0001-01\t0.0\tPrimary\tincluded","G\tTCGA-AA-0001-06\t2.0\tLN\tincluded",
            "G\tB\tNA\tLN\texpression-missing","G\tC\t4.0\tNA\tphenotype-absent"),rows("out","joined").subList(1,5));
        assertEquals("G\ttrue\t4\t3\t3\t2",rows("out","features").get(1));
        assertEquals(3,rows("out","unmatched").size());
    }

    @Test void selectsRequestedFeaturesInOrderAndFirstDuplicate() throws Exception {
        try (var zip=new GZIPOutputStream(Files.newOutputStream(tmp.resolve("x")))) {
            zip.write("x\tB\tA\tB\nG\t3\t4\t55\nG\t8\t8\t8\nH\t1\t5\t2\n".getBytes(StandardCharsets.UTF_8));
        }
        put("p","x\tA\tB\tA\nsite\tTwo\tOne\tMissing\nsite\tBad\tBad\tBad\n");
        Path genes=put("features","H\nUNKNOWN\nG\n");
        assertEquals(0,run("out","--genes",genes.toString(),"--group-column","site","--phenotype-layout","fields-by-samples"));
        var joined=rows("out","joined");
        assertEquals("H\tB\t1.0\tOne\tincluded",joined.get(1));
        assertEquals("UNKNOWN\tB\tNA\tOne\tfeature-absent",joined.get(3));
        assertEquals("G\tB\t3.0\tOne\tincluded",joined.get(5));
        assertEquals("G\tA\t4.0\tTwo\tincluded",joined.get(6));
    }

    @Test void explicitRosterRequiresPhenotypeAndRetainsMissingGroups() throws Exception {
        put("x","x\tA\tB\tC\tD\nG\t1\t2\t3\t4\n");
        put("p","sample\tother\nA\t1\nB\t2\nC\t3\n");
        Path groups=put("g","sample\tgroup\nA\tSelected\nB\tNA\nD\tWrong\nE\tAbsent\n");
        assertEquals(0,run("res","--gene","G","--groups",groups.toString()));
        assertEquals(List.of("G\tA\t1.0\tSelected\tincluded","G\tB\t2.0\tNA\tgroup-missing",
            "G\tC\t3.0\tNA\tgroup-map-absent","G\tD\t4.0\tWrong\tphenotype-absent"),rows("res","joined").subList(1,5));
        assertEquals(1,rows("res","comparisons").size());
        assertEquals(5,rows("res","unmatched").size());
    }

    @Test void invalidMatricesAndConflictingDefinitionsFail() throws Exception {
        put("p","id\tfield\nA\tx\n");
        put("x","id\tA\tB\nG\t1\n");
        assertEquals(2,run("wrong-width","--gene","G","--group-column","field"));
        put("x","id\tA\nG\tInfinity\n");
        assertEquals(2,run("nonfinite","--gene","G","--group-column","field"));
        put("x","id\tA\nG\t1\n");
        assertEquals(2,run("bad-field","--gene","G","--group-column","other"));
        Path g=put("roster","sample\tgroup\nA\tx\nA\ty\n");
        assertEquals(2,run("duplicate","--gene","G","--groups",g.toString()));
        assertEquals(2,run("conflict","--gene","G","--groups",g.toString(),"--group-column","field"));
    }

    @Test void testStatisticsAndSmallSampleBoundary() {
        var exact=XenaRanks.compare(new double[]{1,2},new double[]{3,4});
        assertEquals(0,exact.u());assertEquals(1.0/3,exact.p(),1e-12);assertEquals("exact",exact.method());
        double[] first=new double[50];
        Arrays.setAll(first,i->i-49);
        var normal=XenaRanks.compare(first,new double[]{10});
        assertEquals(0,normal.u());assertEquals("normal-tie-corrected-continuity",normal.method());
        assertEquals("zero-rank-variance",XenaRanks.compare(new double[]{4,4},new double[]{4}).method());
        assertTrue(Double.isNaN(XenaRanks.compare(new double[]{4,4},new double[]{4}).p()));
        assertTrue(Double.isNaN(XenaRanks.compare(new double[0],new double[]{4}).u()));
        assertEquals(2.5,XenaRanks.quantile(new double[]{0,10},.25));
    }

    @Test void tiedTwoSidedResultsAreSymmetric() {
        double[] a={0,1,1,3},b={1,2,4,6};
        var forward=XenaRanks.compare(a,b);var reverse=XenaRanks.compare(b,a);
        assertEquals(3,forward.u());
        assertEquals(16,forward.u()+reverse.u());
        assertEquals(forward.p(),reverse.p(),1e-14);
        assertEquals("normal-tie-corrected-continuity",forward.method());
    }
}
