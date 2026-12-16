/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class EmmaxAssociationTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();
    private static final double[] Y = {2.1,1.52,3.2,0.8,-1.4,-0.2,-1.7,-1,1.8,3.2,1.9,2.2,-0.2,-0.5,1.3,0.2};
    private static final int[] A = {0,1,1,2,0,2,0,1,1,2,0,1,2,2,1,0};

    private void inputs(boolean missing) throws Exception {
        List<String> fam = new ArrayList<>(), pheno = new ArrayList<>(), design = new ArrayList<>(), kinship = new ArrayList<>();
        StringBuilder marker = new StringBuilder("1 markerA 0 100");
        StringBuilder zero = new StringBuilder("1 zero 0 120");
        for (int i = 0; i < Y.length; i++) {
            String id = (i / 4) + " " + i;
            fam.add(id + " 0 0 0 -9");
            pheno.add(id + " " + (missing && i == 3 ? "NA" : Double.toString(Y[i])));
            design.add(id + " 1 " + (i % 4));
            List<String> row = new ArrayList<>();
            for (int j = 0; j < Y.length; j++)
                row.add(Double.toString((i / 4 == j / 4 ? 0.82 : 0) + (i == j ? 0.18 : 0) + (i % 4 == j % 4 ? 0.03 : 0)));
            kinship.add(String.join(" ", row));
            marker.append(missing && (i == 3 || i == 7) ? " 0 0" : List.of(" 1 1", " 1 2", " 2 2").get(A[i]));
            zero.append(" 1 1");
        }
        Files.write(dir.resolve("fam"), fam);
        Files.write(dir.resolve("pheno"), pheno);
        Files.write(dir.resolve("x"), design);
        Files.write(dir.resolve("k"), kinship);
        Files.write(dir.resolve("ped"), List.of(marker.toString(), zero.toString()));
    }

    private int run(String output, boolean covariates, String... extra) {
        List<String> args = new ArrayList<>(List.of("assoc", "--tped", dir.resolve("ped").toString(),
                "--tfam", dir.resolve("fam").toString(), "--pheno", dir.resolve("pheno").toString(),
                "--kinship", dir.resolve("k").toString(), "--out", dir.resolve(output).toString()));
        if (covariates) args.addAll(List.of("--covariates", dir.resolve("x").toString()));
        args.addAll(List.of(extra));
        var stream = new PrintStream(messages);
        return EmmaxCli.run(args.toArray(String[]::new), stream, stream);
    }

    @Test void covariateAdjustedInteriorOptimumMatchesOriginalBetaRelease() throws Exception {
        inputs(false);
        assertEquals(0, run("fit", true), messages::toString);
        String[] marker = Files.readAllLines(dir.resolve("fit/association.tsv")).get(1).split("\t");
        assertEquals(0.094909579671727, Double.parseDouble(marker[1]), 1e-8);
        assertEquals(0.74810891503413, Double.parseDouble(marker[3]), 1e-8);
        String[] fit = Files.readAllLines(dir.resolve("fit/variance-components.tsv")).get(1).split("\t");
        double[] oracle = {-21.225171333157,-26.575909372373,0.081932833686407,2.5143268415014,0.206005922938,0.91301626745821};
        for (int i = 0; i < oracle.length; i++) assertEquals(oracle[i], Double.parseDouble(fit[i]), 2e-8);
        assertTrue(Files.readAllLines(dir.resolve("fit/association.tsv")).get(2).endsWith("\tsingular"));
    }

    @Test void missingGenotypeUsesMeanOfPhenotypedSamples() throws Exception {
        inputs(true);
        assertEquals(0, run("fit", false), messages::toString);
        String[] marker = Files.readAllLines(dir.resolve("fit/association.tsv")).get(1).split("\t");
        assertEquals("14", marker[4]);
        assertEquals(0.31293154204888, Double.parseDouble(marker[1]), 1e-8);
        assertEquals(0.28244694013481, Double.parseDouble(marker[3]), 1e-8);
    }

    @Test void numericalExpressionPreservesNegativeValuesZerosAndMissingness() throws Exception {
        inputs(false);
        Files.writeString(dir.resolve("ped"), "1 exprA 0 1 -2.75 0 1.2 3.4 -0.7 2.4 NA -1.5 3.2 0.5 4.7 0.3 1.4 -1.55 0 3\n");
        assertEquals(0, run("fit", true, "--predictor-format", "quantitative"), messages::toString);
        String[] row = Files.readAllLines(dir.resolve("fit/association.tsv")).get(1).split("\t");
        assertEquals(15, Integer.parseInt(row[4]));
        assertEquals(-0.059147349070648, Double.parseDouble(row[1]), 1e-8);
        assertEquals(0.62472096501653, Double.parseDouble(row[3]), 1e-8);
    }

    @Test void mismatchedSampleOrderAndMissingRuntimeInputHaveActionableStatuses() throws Exception {
        inputs(false);
        var rows = Files.readAllLines(dir.resolve("pheno"));
        java.util.Collections.swap(rows, 0, 1);
        Files.write(dir.resolve("pheno"), rows);
        assertEquals(2, run("invalid", false));
        assertFalse(Files.exists(dir.resolve("invalid/association.tsv")));
        assertTrue(Files.readString(dir.resolve("invalid/WARNINGS.md")).contains("TFAM order"));
        Files.delete(dir.resolve("pheno"));
        assertEquals(3, run("skipped", false));
        assertFalse(Files.exists(dir.resolve("skipped/association.tsv")));
    }
}
