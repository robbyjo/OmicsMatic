/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MagmaCelltypingNativeTest {
    @TempDir Path dir;
    private static final String HEADER = "stage\tdataset\tregion\tcell_class\tcell_type\tfactor\tfdr\n";
    private static final String A = "fetal\tPoliodakis\tCortex\tExNeu\tExcNeu Maturing\tSB\t";
    private static final String B = "adult\tOther\tCortex\tExNeu\tExcNeu Maturing\tSB\t";

    private int run(String operation, String destination, String... args) {
        List<String> command = new ArrayList<>(List.of(operation,"--out",dir.resolve(destination).toString()));
        command.addAll(List.of(args));
        try (var quiet = new PrintStream(OutputStream.nullOutputStream())) {
            return MagmaCelltypingNative.run(command.toArray(String[]::new),quiet,quiet);
        }
    }

    private Path write(String name, String contents) throws Exception {
        return Files.writeString(dir.resolve(name),contents);
    }

    @Test void rightClosedTypeSevenQuantilesCollapseTiesAndUseMiddleForConstantColumns() {
        var raw = new MagmaSpecificityMatrix(List.of("variable","constant","zero"),Map.of(),
                new double[][]{{0,0,0},{1,2,0},{2,2,0},{3,2,0},{4,2,0},{5,2,0}});
        var actual = raw.binned(4).data();
        assertArrayEquals(new double[]{0,1,1,2,3,4},Arrays.stream(actual).mapToDouble(x->x[0]).toArray());
        assertArrayEquals(new double[]{0,2,2,2,2,2},Arrays.stream(actual).mapToDouble(x->x[1]).toArray());
        assertTrue(Arrays.stream(actual).allMatch(x->x[2]==0));
        var ties = new MagmaSpecificityMatrix(List.of("t"),Map.of(),new double[][]{{1},{1},{1},{2},{3}});
        assertArrayEquals(new double[]{1,1,1,1,2},Arrays.stream(ties.binned(4).data()).mapToDouble(x->x[0]).toArray());
    }

    @Test void genesFollowMappingOrderAndDuplicatesAreHandledSeparatelyForSetsAndCovariates() throws Exception {
        var values = new StringBuilder("hgnc_symbol\tGlia-X\tglia-x\tGlia X\n");
        var mapping = new StringBuilder("hgnc_symbol\tentrez\ng0\t81\ng0\t99\ng100\t81\n");
        for (int i=0; i<101; i++) values.append("g"+i+"\t"+(i==0?1:0)+"\t2\t"+i+"\n");
        for (int i=99; i>=1; i--) mapping.append("g"+i+"\t"+(1000+i)+"\n");
        Path mat = write("genes.tsv",values.toString()), map = write("map.tsv",mapping.toString());
        assertEquals(0,run("prepare-covariates","o","--specificity",mat.toString(),"--gene-map",map.toString()));
        var linear = Files.readAllLines(dir.resolve("o/gene-covariates.tsv"));
        assertEquals(101,linear.size());
        assertEquals("entrez\tGlia-X\tGlia X",linear.get(0));
        assertEquals("81\t20\t0",linear.get(1));
        assertTrue(linear.get(2).startsWith("1099\t0\t"));
        var sets = Files.readAllLines(dir.resolve("o/top-decile.sets"));
        assertEquals("Glia_X",sets.get(0));
        assertEquals("glia_x",sets.get(1));
        assertTrue(sets.get(2).startsWith("Glia_X.1 1099 1098"));
        assertTrue(Files.readString(dir.resolve("o/WARNINGS.md")).contains("duplicate Entrez"));
    }

    @Test void rejectsUnderOneHundredMappedGenesAndSkipsMissingInputs() throws Exception {
        Path mat = write("small.tsv","hgnc_symbol\ta\tb\ngene\t1\t0\n");
        Path map = write("map.tsv","hgnc_symbol\tentrez\ngene\t7\n");
        assertEquals(2,run("prepare-covariates","small","--specificity",mat.toString(),"--gene-map",map.toString()));
        assertFalse(Files.exists(dir.resolve("small/gene-covariates.tsv")));
        assertEquals(3,run("prepare-covariates","missing","--specificity",dir.resolve("absent").toString(),"--gene-map",map.toString()));
    }

    @Test void reindexesPrecomputedDecileRowsWithoutRebinning() throws Exception {
        var quantiles = new StringBuilder("hgnc_symbol\tOne\tTwo\n");
        var deciles = new StringBuilder("hgnc_symbol\tOne\tTwo\n");
        var map = new StringBuilder("hgnc_symbol\tentrez\n");
        for (int i=1; i<=100; i++) {
            quantiles.append("g"+i+"\t20\t0\n");
            deciles.append("g"+(101-i)+"\t"+(i<=2?10:4)+"\t5\n");
            map.append("g"+i+"\t"+i+"\n");
        }
        assertEquals(0,run("prepare-covariates","ready","--quantiles",write("q",quantiles.toString()).toString(),
                "--deciles",write("d",deciles.toString()).toString(),"--gene-map",write("m",map.toString()).toString()));
        assertEquals("One 99 100\nTwo\n",Files.readString(dir.resolve("ready/top-decile.sets")));
    }

    @Test void averagesAlreadyAdjustedPValuesByBiologicalKeyAndRetainsUnmatchedCells() throws Exception {
        Path m = write("m.tsv",HEADER+A+"2.73e-10\n"+B+"0.4\n");
        Path e = write("e.tsv",HEADER+B+"NA\n"+A+"0.000160\n");
        assertEquals(0,run("combine-results","both","--magma",m.toString(),"--ewce",e.toString()));
        var lines = Files.readAllLines(dir.resolve("both/combined.tsv"));
        assertEquals(.0000800001365,Double.parseDouble(lines.get(1).split("\t")[8]),1e-18);
        assertTrue(lines.get(2).endsWith("\t0.4\tNA\tNA"));
        assertTrue(Files.readString(dir.resolve("both/WARNINGS.md")).contains("lack a paired FDR"));
    }

    @Test void duplicateOrOutOfRangeProbabilitiesCannotProduceACombinedTable() throws Exception {
        Path e = write("e",HEADER+A+"0.1\n");
        for (String input : List.of(A+"0.9\n"+A+"0.1\n",A+"1.1\n",B+"1\n")) {
            Path m = Files.createTempFile(dir,"invalid",".tsv");
            Files.writeString(m,HEADER+input);
            String output = m.getFileName().toString()+"-output";
            assertEquals(2,run("combine-results",output,"--magma",m.toString(),"--ewce",e.toString()));
            assertFalse(Files.exists(dir.resolve(output+"/combined.tsv")));
        }
    }
}
