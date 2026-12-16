/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class EmmaxKinshipTest {
    @TempDir Path root;
    private static final String FAMILIES = """
            fam b 0 0 0 -9
            fam a 0 0 0 -9
            other a 0 0 0 -9
            other c 0 0 0 -9
            """;
    // Executed with Michigan's beta-07Mar2010 emmax-kin, SHA-256
    // 52b62135a0a1662fbda36d0a29bc38da4188f9a312404745260eae4f86b7b96f.
    private static final String MIXED = """
            1 m1 0 10 1 1 1 2 2 2 0 0
            2 m2 0 11 2 2 1 1 1 1 2 2
            1 mono 0 12 1 1 1 1 0 0 1 1
            3 m3 0 13 1 1 0 0 2 1 1 1
            X mX 0 1 2 2 1 1 2 2 2 2
            """;

    private Path input(String name, String value) throws Exception {
        Path path = root.resolve(name);
        if (name.endsWith(".gz")) {
            try (var stream = new GZIPOutputStream(Files.newOutputStream(path))) {
                stream.write(value.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(path, value);
        return path;
    }

    private int command(Path tped, Path tfam, String destination, String... options) {
        var args = new ArrayList<>(List.of("kinship","--tped",tped.toString(),"--tfam",tfam.toString(),
                "--out",root.resolve(destination).toString()));
        args.addAll(List.of(options));
        try (var log = new PrintStream(new ByteArrayOutputStream())) {
            return EmmaxCli.run(args.toArray(String[]::new), log, log);
        }
    }

    private void expect(String output, double[][] expected) throws Exception {
        var rows = Files.readAllLines(root.resolve(output).resolve("kinship.tsv"));
        assertEquals(expected.length, rows.size());
        for (int i = 0; i < rows.size(); i++) {
            String[] cells = rows.get(i).split("\t");
            assertEquals(expected[i].length, cells.length);
            for (int j = 0; j < cells.length; j++) {
                String text = cells[j];
                double value = text.equals("nan") ? Double.NaN : Double.parseDouble(text);
                assertEquals(expected[i][j],value,1e-10,"matrix row " + i + ", col " + j);
            }
        }
    }

    @Test void betaBaldingNicholsContainsMonomorphicSitesInBothDenominators() throws Exception {
        Path tped = input("mixed.tped.gz",MIXED), tfam = input("mixed.tfam.gz",FAMILIES);
        assertEquals(0,command(tped,tfam,"bn"));
        expect("bn",new double[][]{{.55,-.25,-.60,.30},{-.25,.25,.25,-.25},
                {-.60,.25,.70,-.35},{.30,-.25,-.35,.30}});
        assertEquals(List.of("FID\tIID","fam\tb","fam\ta","other\ta","other\tc"),
                Files.readAllLines(root.resolve("bn/samples.tsv")));
        assertEquals(0,command(tped,tfam,"pair","--missing","pairwise"));
        expect("pair",new double[][]{{.55,-.3333333333,-.60,.40},{-.3333333333,.3333333333,.3333333333,-.50},
                {-.60,.3333333333,.70,-.4666666667},{.40,-.50,-.4666666667,.40}});
        assertEquals(0,command(tped,tfam,"all","--chromosomes","all"));
        expect("all",new double[][]{{.5066666667,-.40,-.4133333333,.3066666667},{-.40,.80,0,-.40},
                {-.4133333333,0,.6266666667,-.2133333333},{.3066666667,-.40,-.2133333333,.3066666667}});
    }

    @Test void betaIbsUsesMissingExpectationsEvenForDiagonal() throws Exception {
        Path tped = input("mixed.tped",MIXED), tfam = input("mixed.tfam",FAMILIES);
        assertEquals(0,command(tped,tfam,"ibs","--method","ibs"));
        expect("ibs",new double[][]{{1,.5833333333,.375,.875},{.5833333333,.9402006173,.7847222222,.6458333333},
                {.375,.7847222222,1,.50},{.875,.6458333333,.50,.90625}});
        assertEquals(0,command(tped,tfam,"h","--method","ibs","--missing","pairwise"));
        expect("h",new double[][]{{1,.50,.1666666667,1},{.50,1,.75,.50},{.1666666667,.75,1,.25},{1,.50,.25,1}});
    }

    @Test void exposesUpstreamUndefinedCellsAndPreservesGenuineZeroes() throws Exception {
        Path tfam = input("f.tfam","F a 0 0 0 -9\nF b 0 0 0 -9\n");
        Path tped = input("f.tped","1 no 0 1 0 0 0 0\n1 yes 0 2 1 1 2 2\n");
        assertEquals(0,command(tped,tfam,"bn"));
        expect("bn",new double[][]{{.5,-.5},{-.5,.5}});
        assertEquals(0,command(tped,tfam,"ibs","--method","ibs"));
        double nan = Double.NaN;
        expect("ibs",new double[][]{{nan,nan},{nan,nan}});
        assertTrue(Files.readString(root.resolve("ibs/WARNINGS.md")).contains("4 matrix cells"));
        assertEquals(0,command(tped,tfam,"h","--method","ibs","--missing","pairwise"));
        expect("h",new double[][]{{1,0},{0,1}});
        Path one = input("partial-overlap.tped","1 h 0 4 1 2 0 0\n");
        assertEquals(0,command(one,tfam,"no-overlap","--missing","pairwise"));
        expect("no-overlap",new double[][]{{0,nan},{nan,nan}});
        assertTrue(Files.readString(root.resolve("no-overlap/WARNINGS.md")).contains("overlap"));
    }

    @Test void rejectsMisalignedInputsAndPublishesActionableMissingInputSkip() throws Exception {
        Path tfam = input("f.tfam",FAMILIES);
        int caseNo = 0;
        for (String row : List.of(MIXED.replaceFirst("1 1 1 2","0 1 1 2"),
                MIXED.replaceFirst("1 1 1 2","A A 1 2"), MIXED.replaceFirst("1 1 1 2","11 1 1 2"),
                "1 short 0 22 1 1\n", "1 long 0 22 1 1 1 2 2 2 0 0 2 2\n",
                "Chr1 plant 0 22 1 1 1 2 2 2 0 0\n")) {
            String name = "bad-" + (++caseNo);
            assertEquals(2,command(input(name + ".tped",row),tfam,name));
            assertFalse(Files.exists(root.resolve(name).resolve("kinship.tsv")));
            assertTrue(Files.exists(root.resolve(name).resolve("WARNINGS.md")));
        }
        Path duplicate = input("dup.tfam",FAMILIES.replace("fam b","fam a"));
        assertEquals(2,command(input("good.tped",MIXED),duplicate,"duplicate"));
        assertEquals(3,command(root.resolve("missing.tped"),tfam,"absent"));
        assertTrue(Files.readString(root.resolve("absent/WARNINGS.md")).contains("missing.tped"));
        assertFalse(Files.exists(root.resolve("absent/kinship.tsv")));
    }

    @Test void commonAssociationReaderPreservesFiniteQuantitativeValuesAndLiteralMissingCodes() throws Exception {
        Path qtped = input("quantitative.tped.gz","Chr1 expression 0 100 +.5 -2E-1 0 NA\n"
                + "ChrX second 0 200 N ? -1.25 2.\n");
        try (var markers = EmmaxTped.quantitativeMarkers(qtped,4)) {
            assertTrue(markers.next());
            assertEquals("expression",markers.markerId());
            assertArrayEquals(new double[]{.5,-.2,0,Double.NaN},markers.values());
            assertTrue(markers.next());
            assertArrayEquals(new double[]{Double.NaN,Double.NaN,-1.25,2},markers.values());
            assertFalse(markers.next());
        }
        try (var hard = EmmaxTped.markers(input("hard.tped",MIXED),4)) {
            assertTrue(hard.next());
            assertArrayEquals(new double[]{0,1,2,Double.NaN},hard.values());
        }
        for (String fields : List.of("1 2","1 2 3 4 5","0 1 NaN 2","1 2 3 0.2f",
                "1 2 3 1e400","1 2 3 -1e99","1 2 3 1e")) {
            try (var invalid = EmmaxTped.quantitativeMarkers(input("invalid.tped","1 exp 0 0 " + fields + "\n"),4)) {
                assertThrows(java.io.IOException.class,invalid::next);
            }
        }
    }

    @Test void chromosomeSelectionUsesOriginalNumericPrefix() {
        for (String kept : List.of("1","01","22","2H","-1","+07"))
            assertTrue(EmmaxKinship.sourceAutosome(kept),kept);
        for (String skipped : List.of("0","00","23","X","Chr1","+0A","MT"))
            assertFalse(EmmaxKinship.sourceAutosome(skipped),skipped);
    }
}
