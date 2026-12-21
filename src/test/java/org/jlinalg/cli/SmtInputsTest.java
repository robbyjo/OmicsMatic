/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class SmtInputsTest {
    private static final String BETA = "SNP A1 A2 b\n";
    private static final String SCORE = "  FID  IID  PHENO CNT CNT2 SCORE\n";
    private static final String SUM = "FID\tIID\tPHENO\tCNT\tCNT2\tSCORESUM\n";
    private static final String NATIVE = "fid\tiid\tscore_sum\tscore_average\tinput_variants\tobserved_variants"
            + "\timputed_variants\tobserved_alleles\tdenominator_alleles\tstatus\n";
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();

    private SmtInputs.Data read(boolean profiles, String... inputs) throws IOException {
        var files = new ArrayList<Path>();
        for (int i = 0; i < inputs.length; i++) {
            if (i == 1) {
                var path = dir.resolve("second.gz");
                try (var out = new GZIPOutputStream(Files.newOutputStream(path))) {
                    out.write(inputs[i].getBytes(StandardCharsets.UTF_8));
                }
                files.add(path);
            } else files.add(Files.writeString(dir.resolve("trait" + i), inputs[i]));
        }
        return SmtInputs.read(files, profiles, warnings);
    }

    @Test void betaIntersectionKeepsFirstOrderAndRequiresBothAllelesWithoutFlips() throws IOException {
        var d = read(false,
                BETA + "rs9 A C .7\nrs2 T A -.5\nrs7 A G .4\nrs1 T C 1\nrs3 C A 2\n",
                "rsid a1 a2 beta\nrs1 T C 9\nrs7 G A .2\nrs9 A C -8E-2\nrs2 T G .8\nrs3 C A 4\n",
                "SNPID A1 A2 BETA\nrs2 T A .6\nrs7 A G .1\nrs1 T C 3.\nrs9 A C +5\n");
        assertEquals(List.of("rs9\tA", "rs1\tT"), d.ids());
        assertArrayEquals(new double[]{.7, 1}, d.values()[0]);
        assertArrayEquals(new double[]{-.08, 9}, d.values()[1]);
        assertArrayEquals(new double[]{5, 3}, d.values()[2]);
        assertEquals(3, warnings.size());
        assertTrue(warnings.get(0).contains("3 of 5"));
        assertTrue(warnings.get(2).contains("2 of 4"));
    }

    @Test void optionalA2AndNamedColumns() throws IOException {
        var d = read(false, "p BETA rs A1\n.4 .2 rs1 G\n.3 .7 rs2 A\n",
                "p B rsID a1\n.6 .4 rs2 A\n.2 .3 rs1 G\n");
        assertEquals(List.of("rs1\tG", "rs2\tA"), d.ids());
        assertArrayEquals(new double[]{.3, .4}, d.values()[1]);
        assertTrue(warnings.stream().anyMatch(w -> w.contains("A2")));
    }

    @Test void profileOrderIsCheckedOnlyAfterAllTraitsIntersect() throws IOException {
        var d = read(true,
                SCORE + "0 001 1 4 2 .1\nx 2 1 2 1 3\nf 001 1 2 1 .6\n",
                SUM + "x 2 2 3 2 4\n0 001 2 1 1 .5\nf 001 2 3 2 .9\n",
                SUM + "0 001 1 1 1 7\n\nf 001 1 1 1 -2\n");
        assertEquals(List.of("0\t001", "f\t001"), d.ids());
        assertArrayEquals(new double[]{.1, .6}, d.values()[0]);
        assertArrayEquals(new double[]{.5, .9}, d.values()[1]);
        assertArrayEquals(new double[]{7, -2}, d.values()[2]);
        assertEquals(2, warnings.stream().filter(w -> w.contains("1 of 3")).count());
        assertTrue(warnings.stream().anyMatch(w -> w.contains("SCORESUM")));
    }

    @Test void refusesOrderMismatchEvenWhenTheSetsAreEqual() {
        var e = assertThrows(IOException.class, () -> read(true,
                SCORE + "f i1 -9 3 1 .1\nf i2 -9 3 1 .2\n",
                SCORE + "f i2 -9 3 1 .5\nf i1 -9 3 1 .7\n"));
        assertTrue(e.getMessage().contains("order"));
    }

    @Test void genotypeScoreUsesSumRatherThanAverage() throws IOException {
        var d = read(true, NATIVE + "f\ti1\t4\t.2\t10\t10\t0\t20\t20\tCOMPLETE\n"
                        + "f\ti2\t8\t.4\t10\t10\t0\t20\t20\tCOMPLETE\n",
                "fid iid score_sum\nf i1 .9\nf i2 -1.1\n");
        assertEquals(List.of("f\ti1", "f\ti2"), d.ids());
        assertArrayEquals(new double[]{4, 8}, d.values()[0]);
        assertArrayEquals(new double[]{.9, -1.1}, d.values()[1]);
    }

    @Test void blankUnreportableScoreDoesNotShiftTheVariantCountIntoTheScore() {
        assertThrows(IOException.class, () -> read(true,
                NATIVE + "f\ti1\t\t\t10\t0\t0\t0\t0\tNO_OBSERVED_DOSAGES\n"));
    }

    @Test void noSharedRows() {
        assertThrows(IOException.class, () -> read(true,
                SCORE + "a 1 2 4 1 .1\n", SCORE + "b 1 2 4 1 .2\n"));
        assertThrows(IOException.class, () -> read(false,
                BETA + "rs1 G T .2\n", BETA + "rs1 T G .3\n"));
    }

    @Test void duplicatesRejectedEvenForOmittedRowsOrDifferentA2() {
        assertThrows(IOException.class, () -> read(false, BETA + "rs1 C T .5\nrs1 C A -.3\n"));
        assertThrows(IOException.class, () -> read(false, BETA + "rs1 C T .5\n",
                BETA + "rs2 C T .2\nrs1 C T .6\nrs2 C T .3\n"));
        assertThrows(IOException.class, () -> read(true,
                SCORE + "f i 2 2 1 3\n", SCORE + "f i 2 1 1 1\nf i 1 2 1 2\n"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"SNP A1 b\nrs1 T .3\n", "SNP A2 A1 b\nrs1 C T .3\n",
            "SNP A1 A2 b beta\nrs1 T C .3 .6\n", "SNP A1 A2 b RS\nrs1 T C .3 rs1\n",
            "SNP A1 A2 p\nrs1 T C .3\n", "SNP A1 A2 b\n", ""})
    void rejectsIncompatibleOrAmbiguousBetaHeaders(String input) {
        assertThrows(IOException.class, () -> read(false, BETA + "rs1 T C .2\n", input));
    }

    @ParameterizedTest
    @ValueSource(strings = {"rs1 T C NaN", "rs1 T C Inf", "rs1 T C 1e400", "rs1 T C 2f",
            "rs1 T C", "rs1 T C 1 extra", "rs1 0 C .4", "rs1 T . .4", "rs1 T T .4", "NA T C .4"})
    void rejectsMalformedRows(String row) {
        assertThrows(IOException.class, () -> read(false, BETA + row + "\n"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"#FID IID PHENO1 X X SCORE1_SUM\nf i 1 2 1 .4\n",
            "FID IID score\nf i .4\n", "fid iid score_average\nf i .5\n", SCORE + "f i 1 2 1 NA\n"})
    void requiresExplicitProfileFormatAndFiniteScore(String input) {
        assertThrows(IOException.class, () -> read(true, input));
    }
}
