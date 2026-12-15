/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CellrankCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream messages=new ByteArrayOutputStream();

    private int run(String op, Path input, String output, String... arguments) {
        var args=new ArrayList<>(List.of("cellrank",op,"--no-config","--no-log","--input",input.toString(),
                "--out",dir.resolve(output).toString()));
        args.addAll(Arrays.asList(arguments));
        var log=new PrintStream(messages);
        return JLinAlgCli.run(args.toArray(String[]::new),log,log);
    }

    private Path fixture() throws Exception {
        Path input=dir.resolve("cells.h5ad");
        try (var file=HdfFile.write(input)) {
            file.putGroup("obs").putDataset("_index",new String[]{"c0","c1","c2","c3","c4","c5"});
            file.putGroup("var").putDataset("_index",new String[]{"g0","g1","g2","g3"});
            double[][] x={{1,0,0,0},{2,1,0,0},{0,2,1,0},{1,1,0,1},{0,0,2,2},{3,0,1,1}};
            file.putDataset("X",x);
            var layers=file.putGroup("layers");
            layers.putDataset("Ms",x);
            layers.putDataset("velocity",new double[][]{{0,0,0,0},{1,-1,0,0},{0,0,1,0},
                    {-1,2,1,0},{1,0,-1,0},{1,0,0,1}});
            var graph=file.putGroup("obsp").putGroup("connectivities");
            graph.putAttribute("encoding-type","csr_matrix");
            graph.putAttribute("shape",new int[]{6,6});
            graph.putDataset("indptr",new int[]{0,2,4,6,8,10,12});
            graph.putDataset("indices",new int[]{1,2,2,3,3,4,4,5,0,5,0,1});
            graph.putDataset("data",new double[]{1,0,1,1,1,1,1,1,1,1,1,1});
            var raw=file.putGroup("raw");
            raw.putGroup("var").putDataset("_index",new String[]{"g3","g2","g0","g1"});
            var csc=raw.putGroup("X");
            csc.putAttribute("encoding-type","csc_matrix");
            csc.putAttribute("shape",new int[]{6,4});
            csc.putDataset("indptr",new int[]{0,3,6,11,14});
            csc.putDataset("indices",new int[]{3,4,5,2,4,5,5,0,1,3,5,1,2,3});
            csc.putDataset("data",new double[]{1,2,1,1,2,1,2,1,2,1,1,1,2,1});
        }
        return input;
    }

    @Test void nativeVelocityWritesStochasticGraphAndRetainsStoredZeroNeighbor() throws Exception {
        assertEquals(0,run("velocity",fixture(),"v","--similarity","cosine"),messages.toString());
        var m=Files.readAllLines(dir.resolve("v/transition.mtx"));
        assertEquals("%%MatrixMarket matrix coordinate real general",m.get(0));
        assertEquals("6 6 12",m.get(1));
        double[] rowSums=new double[6];
        for (String line:m.subList(2,m.size())) {
            var t=line.split(" ");
            rowSums[Integer.parseInt(t[0])-1]+=Double.parseDouble(t[2]);
        }
        for (double sum:rowSums) assertEquals(1,sum,1e-12);
        assertEquals("1 2 0.5",m.get(2)); assertEquals("1 3 0.5",m.get(3));
        assertEquals(7,Files.readAllLines(dir.resolve("v/cells.tsv")).size());
    }

    @Test void rawReorderedCscWithDuplicateEntriesMatchesDenseGeneDetection() throws Exception {
        Path input=fixture();
        for (String aggregation:List.of("mean","median","gmean","hmean")) {
            assertEquals(0,run("cytotrace",input,aggregation,"--aggregation",aggregation,"--n-genes","2"),messages.toString());
            assertEquals(0,run("cytotrace",input,aggregation+"raw","--aggregation",aggregation,"--n-genes","2",
                    "--use-raw","true"),messages.toString());
            for (String table:List.of("genes.tsv","cells.tsv"))
                assertEquals(Files.readString(dir.resolve(aggregation+"/"+table)),Files.readString(dir.resolve(aggregation+"raw/"+table)));
        }
    }

    @Test void booleanEnumsAndStringGeneNamesRemainDistinct() throws Exception {
        var genes=new String[]{"g0","FALSE","g2"};
        var labels=new String[]{"TRUE","FALSE","TRUE"};
        assertArrayEquals(new boolean[]{true,false,true},CellrankVelocity.selectedFeatures(genes,labels,true));
        assertArrayEquals(new boolean[]{false,true,false},CellrankVelocity.selectedFeatures(genes,labels,false));
    }

    @Test void cosineMasksZeroDisplacementAndDotIncludesIt() throws Exception {
        double[][] x={{1,1},{1,1},{2,1}},v={{1,0},{0,0},{0,0}};
        int[][] neighbors={{1,2},{0},{0}}; int[] dims={0,1};
        var cosine=CellrankVelocity.fit(x,v,dims,neighbors,"cosine",1.0);
        assertArrayEquals(new double[]{0,1},cosine.probabilities()[0],1e-12);
        var dot=CellrankVelocity.fit(x,v,dims,neighbors,"dot_product",null);
        assertEquals(1,dot.scale(),1e-12);
        assertEquals(1/(1+Math.E),dot.probabilities()[0][0],1e-12);
    }

    @Test void correlationWithConstantVelocityProducesActionableFailure() {
        assertThrows(IOException.class,()->CellrankVelocity.fit(new double[][]{{0,1},{1,0}},
                new double[][]{{2,2},{0,0}},new int[]{0,1},new int[][]{{1},{0}},"correlation",1.0));
    }

    @Test void missingFilesAndGraphDoNotPublishPartialResults() throws Exception {
        assertEquals(3,run("cytotrace",dir.resolve("missing.h5ad"),"absent"),messages.toString());
        assertTrue(Files.readString(dir.resolve("absent/WARNINGS.md")).contains("SKIP3"));
        assertEquals(3,run("velocity",fixture(),"bad","--graph","missing"),messages.toString());
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("obsp/missing"));
        assertFalse(Files.exists(dir.resolve("bad/transition.mtx")));
    }

    @Test void nativeAcceptsOnlyItsOwnMethodOptions() throws Exception {
        assertEquals(2,run("velocity",fixture(),"bad","--model","stochastic"));
        assertFalse(Files.exists(dir.resolve("bad")));
    }
    @Test void packagedPseudotimeFitsSoftAndHardAndFailsForZeroRows() throws Exception {
        Path input=fixture();
        for (String scheme:List.of("soft","hard")) {
            var flags=new ArrayList<>(List.of("--n-genes","2","--transition","true","--threshold-scheme",scheme));
            if (scheme.equals("hard")) flags.addAll(List.of("--frac-to-keep","1"));
            assertEquals(0,run("cytotrace",input,scheme,flags.toArray(String[]::new)),messages.toString());
            var lines=Files.readAllLines(dir.resolve(scheme+"/transition.mtx"));
            assertEquals("6 6 11",lines.get(1));
            double[] sums=new double[6];
            for (String line:lines.subList(2,lines.size())) {
                var fields=line.split(" ");
                double weight=Double.parseDouble(fields[2]);
                assertTrue(weight>0);
                sums[Integer.parseInt(fields[0])-1]+=weight;
            }
            for (double sum:sums) assertEquals(1,sum,1e-12);
        }
        assertEquals(2,run("cytotrace",input,"empty","--n-genes","2","--transition","true",
                "--threshold-scheme","hard","--frac-to-keep","0"),messages.toString());
        assertTrue(Files.readString(dir.resolve("empty/WARNINGS.md")).contains("outgoing mass"));
        assertFalse(Files.exists(dir.resolve("empty/cells.tsv")));
        assertFalse(Files.exists(dir.resolve("empty/transition.mtx")));
    }

    @Test void pinnedHardCutoffHandlesNumpyTiesAndThirtyNeighborCap() {
        int[] ids=new int[32];
        Arrays.setAll(ids,i->i+1);
        double[] time=new double[33]; time[0]=1;
        double[] weights=new double[32]; Arrays.fill(weights,1);
        new CellrankPseudotime.Scheme("hard",0.25,10,0.5).apply(0,ids,weights,time);
        assertArrayEquals(new int[]{1,2,3,4,5,6,30,31},java.util.stream.IntStream.range(0,32)
                .filter(i->weights[i]>0).toArray());
        Arrays.fill(weights,1);
        new CellrankPseudotime.Scheme("hard",1,10,0.5).apply(0,ids,weights,time);
        assertEquals(30,Arrays.stream(weights).sum());
    }

    @Test void pandasDescendingMatchesPinnedUnstableTiesAndNanPlacement() {
        int[] indices=new int[33]; Arrays.setAll(indices,i->i);
        double[] values=new double[33]; values[32]=Double.NaN;
        assertArrayEquals(new int[]{0,1,30,29,28,27,26,25,24,23,22,21,20,19,18,17,16,15,14,13,
                12,11,10,9,8,7,6,5,4,3,2,31,32},CellrankCytotrace.descending(values,indices));
    }

    @Test void softBiasOnlyChangesStrictlyEarlierCells() {
        double[] weights={1,1,1};
        new CellrankPseudotime.Scheme("soft",0.3,10,0.5).apply(1,new int[]{0,1,2},weights,new double[]{0,0.5,1});
        assertArrayEquals(new double[]{2/Math.pow(1+Math.exp(5),2),1,1},weights,1e-15);
    }

    @Test void missingOriginalRuntimeWritesActionableStatusWithoutDataProducts() throws Exception {
        assertEquals(3,run("cytotrace-original",fixture(),"runtime","--python",dir.resolve("absent-python").toString(),
                "--expected-version","2.0.1"),messages.toString());
        assertTrue(Files.readString(dir.resolve("runtime/WARNINGS.md")).contains("CellRank 2.0.1"));
        assertFalse(Files.exists(dir.resolve("runtime/genes.tsv")));
    }
    @Test void scipyFloat32CsrMeanRetainsDistinctLastBitsAtEqualIntegerSums() throws Exception {
        Path file=dir.resolve("compressed.h5");
        try (var hdf=HdfFile.write(file)) {
            var group=hdf.putGroup("X");
            group.putAttribute("encoding-type","csr_matrix");
            group.putAttribute("shape",new int[]{4,200});
            group.putDataset("indptr",new int[]{0,3,6,9,12});
            group.putDataset("indices",new int[]{0,1,2,0,1,2,0,1,2,0,1,2});
            group.putDataset("data",new float[]{1,1,4,4,1,1,5,5,5,1,1,1});
        }
        try (var hdf=new HdfFile(file)) {
            var matrix=new CellrankData.Matrix(hdf.getChild("X"));
            int[] selected=new int[200]; Arrays.setAll(selected,i->i);
            double[] means=matrix.selectedMeans(selected,200);
            int[] observed=Arrays.stream(means).mapToInt(v->Float.floatToRawIntBits((float)v)).toArray();
            assertArrayEquals(new int[]{0x3cf5c28e,0x3cf5c28f,0x3d999999,0x3c75c28f},observed);
        }
    }
}
