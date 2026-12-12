/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SprinterCloneProliferationTest {
    @TempDir Path dir;

    private SprinterCloneProliferation.Summary summarize(Path annotations, Path output) throws IOException {
        return SprinterCloneProliferation.summarize(annotations, output, null, null, null, null);
    }

    @Test void publishedNsclcColumnsKeepIndependentSampleDenominators() throws Exception {
        Path input = dir.resolve("sprinter_inf.tsv.gz");
        String data = "SAMPLE\tCELL\tSPRINTER_PHASE\tSPRINTER_CLONE\n"
                + "tumourB\tcell1\tG2\t01\n"
                + "tumourA\tcell1\tS\t01\n"
                + "tumourA\tcell2\tG2\t01\n"
                + "tumourA\tcell3\tG1\t01\n"
                + "tumourA\tcell4\tG1\t01\n"
                + "tumourA\tcell5\tS\t\n"
                + "tumourA\tcell6\tG1_G2\t\n"
                + "tumourA\tcell7\tG1_G2\t01\n"
                + "tumourA\tcell8\tG1\t02\n";
        try (var out = new GZIPOutputStream(Files.newOutputStream(input))) {
            out.write(data.getBytes(StandardCharsets.UTF_8));
        }
        Path output = dir.resolve("counts.tsv.gz");
        assertEquals(new SprinterCloneProliferation.Summary(9, 6, 2, 1, 3), summarize(input, output));
        try (var in = new GZIPInputStream(Files.newInputStream(output))) {
            var rows = new String(in.readAllBytes(), StandardCharsets.UTF_8).lines().toList();
            assertEquals(4, rows.size());
            assertEquals("tumourA\t01\t4\t2\t1\t1\t0.25\t0.25\t0.5\t1.0", rows.get(1));
            assertEquals("tumourA\t02\t1\t1\t0\t0\t0.0\t0.0\t0.0\tNaN", rows.get(2));
            assertEquals("tumourB\t01\t1\t0\t0\t1\t0.0\t1.0\t1.0\tInfinity", rows.get(3));
        }
    }

    @Test void poolsPerLibraryClonesOnlyWithinTheirPublishedMergedTumourClone() throws Exception {
        Path input = dir.resolve("tnbc.tsv");
        Files.writeString(input, "TUMOUR\tCELL\tSPRINTER_PERLIB_CLONE\tMERGED_CLONE\tSPRINTER_PHASE\n"
                + "SAx\tB\t2\tC07\tG1\nSAx\tA\t1\tC07\tS\n");
        Path output = dir.resolve("counts.tsv");
        assertEquals(1, summarize(input, output).groups());
        assertEquals("SAx\tC07\t2\t1\t1\t0\t0.5\t0.0\t0.5\t0.0", Files.readAllLines(output).get(1));
    }

    @Test void handlesNativeSingleSampleAndBlankCloneWithUnresolvedPhase() throws Exception {
        Path input = dir.resolve("native.tsv");
        Files.writeString(input, "\uFEFFCELL\tPREDICTED_CLONE\tPREDICTED_PHASE\nA\tNaN\tG1_G2\nB\t3.0\tS\n");
        Path output = dir.resolve("counts.tsv");
        assertEquals(new SprinterCloneProliferation.Summary(2, 1, 1, 0, 1), summarize(input, output));
        assertEquals("\t3.0\t1\t0\t1\t0\t1.0\t0.0\t1.0\t0.0", Files.readAllLines(output).get(1));
        Files.writeString(input, "CELL\tPREDICTED_CLONE\tPREDICTED_PHASE\nA\t\tG1_G2\n");
        assertEquals(0, summarize(input, output).groups());
        assertEquals(1, Files.readAllLines(output).size());
    }

    @Test void explicitOverridesResolveAmbiguousColumnsAndPreserveCellIdentity() throws Exception {
        Path input = dir.resolve("mapped.tsv");
        Files.writeString(input, "SAMPLE\tTUMOUR\tbarcode\tclone\tstage\nlib\tT\t012\t3\tS\n");
        Path output = dir.resolve("counts.tsv");
        assertThrows(IOException.class, () -> summarize(input, output));
        var report = SprinterCloneProliferation.summarize(input, output, "TUMOUR", "barcode", "clone", "stage");
        assertEquals(1, report.includedCells());
        assertTrue(Files.readAllLines(output).get(1).startsWith("T\t3\t"));
    }

    @Test void malformedInputsRetainPriorOutputAndPreventInPlaceModification() throws Exception {
        Path input = dir.resolve("cells.tsv");
        Path output = dir.resolve("counts.tsv");
        Files.writeString(output, "previous");
        String head = "SAMPLE\tCELL\tPREDICTED_PHASE\tPREDICTED_CLONE\n";
        for (String rows : new String[] {"", "S1\tA\tG3\t1\n", "S1\tA\tS\t1\nS1\tA\tG2\t2\n",
                "S1\t\tG1\t1\n", "\tA\tG1\t1\n", "S1\tA\tG1\n"}) {
            String source = head + rows;
            Files.writeString(input, source);
            assertThrows(IOException.class, () -> summarize(input, output));
            assertEquals("previous", Files.readString(output));
            assertThrows(IOException.class, () -> summarize(input, input));
            assertEquals(source, Files.readString(input));
        }
    }
}
