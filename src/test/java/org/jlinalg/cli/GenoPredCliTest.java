/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class GenoPredCliTest {
    @TempDir Path dir;
    private static final String PCS = "\tPC1\tPC2\tPC3\tPC4\n";

    private void inputs(double first, double others) throws IOException {
        StringBuilder ref = new StringBuilder("FID\tIID\tPOP" + PCS);
        StringBuilder coef = new StringBuilder("POP\tintercept" + PCS);
        for (int i=0; i<5; i++) {
            char group = (char)('A' + i);
            ref.append("F\t").append(i).append('\t').append(group)
                    .append(("\t" + (i - 2)).repeat(4)).append('\n');
            coef.append(group).append('\t').append(i == 0 ? first : others).append("\t0".repeat(4)).append('\n');
        }
        Files.writeString(dir.resolve("r"), ref);
        Files.writeString(dir.resolve("c"), coef);
        Files.writeString(dir.resolve("t"), "FID\tIID" + PCS + "X\t1\t2\t-1\t0\t3\n");
    }

    private String run(int expected, String folder, String... extra) throws IOException {
        var args = new ArrayList<>(List.of("project", "--reference", dir.resolve("r").toString(),
                "--target", dir.resolve("t").toString(), "--pcs", "4",
                "--coefficients", dir.resolve("c").toString(), "--out", dir.resolve(folder).toString()));
        args.addAll(List.of(extra));
        var stderr = new ByteArrayOutputStream();
        int status = GenoPredCli.run(args.toArray(String[]::new),
                new PrintStream(OutputStream.nullOutputStream()), new PrintStream(stderr));
        assertEquals(expected, status, stderr.toString());
        if (expected != 0) {
            assertFalse(Files.exists(dir.resolve(folder + "/keep.tsv")));
            assertTrue(stderr.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
        }
        return stderr.toString();
    }

    @Test void roundedProbabilityMustStrictlyExceedThreshold() throws Exception {
        inputs(Math.log(4 * .9504 / .0496), 0);
        assertTrue(run(0, "strict").contains("did not exceed"));
        assertEquals(1, Files.readAllLines(dir.resolve("strict/keep.tsv")).size());
        assertEquals("X\t1\t1.265\t-0.632\t0.0\t1.897", Files.readAllLines(dir.resolve("strict/scaled.tsv")).get(1));
        run(0, "lower", "--threshold", "0.949");
        assertEquals("X\t1\tA", Files.readAllLines(dir.resolve("lower/keep.tsv")).get(1));
    }

    @Test void stableSoftmaxRetainsAllTiedMaxima() throws Exception {
        inputs(1000, 1000);
        assertTrue(run(0, "all", "--threshold", "off").contains("tied maxima"));
        assertEquals(6, Files.readAllLines(dir.resolve("all/keep.tsv")).size());
        assertTrue(Files.readString(dir.resolve("all/probabilities.tsv")).contains("A\t0.2\ttrue"));
    }

    @Test void missingAndInvalidInputsLeaveNoScientificProducts() throws Exception {
        inputs(1, 0);
        Files.writeString(dir.resolve("t"), "X\t1\t1\t1\t1\t1\n", StandardOpenOption.APPEND);
        assertTrue(run(2, "dupe").contains("Duplicate FID/IID"));
        inputs(1, 0);
        Files.writeString(dir.resolve("c"), "E\tNaN\t0\t0\t0\t0\n", StandardOpenOption.APPEND);
        assertTrue(run(2, "invalid").contains("finite"));
        Files.delete(dir.resolve("c"));
        assertTrue(run(3, "missing").contains("Restore"));
    }

    @Test void mcsAppliesFlagsAndStrictMissingnessBeforeOutliers() throws Exception {
        inputs(1000, 0);
        StringBuilder target = new StringBuilder("FID\tIID\tSEX_MISMATCH\tEXCESS_HET\tMISSING" + PCS);
        for (int i=0; i<20; i++) target.append("X\t").append(i).append("\t0\t0\t0.02\t")
                .append(i % 2).append("\t0\t0\t0\n");
        target.append("X\tout\t0\t0\t0.01\t100\t0\t0\t0\n")
                .append("X\tbad\t1\t1\t0.020001\t900\t0\t0\t0\n");
        Files.writeString(dir.resolve("t"), target);
        run(0, "mcs", "--mcs-group", "A");
        var rows = Files.readAllLines(dir.resolve("mcs/mcs.tsv"));
        assertEquals(20, rows.stream().filter(x -> x.endsWith("\ttrue\tPASS")).count());
        assertTrue(rows.get(21).endsWith("\tfalse\tPC1_OUTLIER"));
        assertEquals("X\tbad\tNA\tfalse\tSEX_MISMATCH,EXCESS_HET,MISSING", rows.get(22));
        assertEquals(22, Files.readAllLines(dir.resolve("mcs/keep.tsv")).size());
        assertTrue(run(2, "bad", "--mcs-group", "A", "--threshold", "0").contains("Remove --threshold"));
    }

    @Test void refusesDegenerateScalesAndOverflow() {
        var row = new GenoPredCli.Row(new GenoPredCli.Key("f","i"), "A", new double[]{1}, "");
        assertThrows(IOException.class, () -> GenoPredCli.scale(List.of(row, row), 0, "PC1"));
        var fit = new GenoPredCli.Fit(0, new double[]{Double.MAX_VALUE});
        assertThrows(IOException.class, () -> GenoPredCli.probabilities(new double[]{2}, List.of(fit)));
    }
}
