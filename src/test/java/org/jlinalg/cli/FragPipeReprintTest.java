/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FragPipeReprintTest {
    @TempDir Path dir;
    private final PrintStream log = new PrintStream(OutputStream.nullOutputStream());
    private static final String HEADER = "Protein ID\tGene\tProtein Length\tA Spectral Count\tB Spectral Count\tB Intensity\tA Intensity\n";

    private int run(String input, String annotation, String dest) throws Exception {
        Path report = Files.writeString(dir.resolve("proteins.tsv"), input);
        Path groups = Files.writeString(dir.resolve("groups.tsv"), annotation);
        return FragPipeReprint.run(new String[]{"--input", report.toString(), "--annotation", groups.toString(),
                "--sample-column", "experiment", "--out", dir.resolve(dest).toString()}, log, log);
    }

    @Test void pairsConditionsBySampleAndRemovesOnlyAllZeroIntensities() throws Exception {
        String input = HEADER + "p\tG\t18\t5\t1\t0.0\t1.2300E6\nq\t\t12\t1\t0\t0\t0.00\n";
        String labels = "experiment\tcondition\nB\tcontrol\nA\tsample\nA\tsample\n";
        assertEquals(0, run(input, labels, "out"));
        assertEquals("PROTID\tGENEID\tPROTLEN\tA_SPC\tB_SPC\nna\tna\tna\tsample\tcontrol\n"
                + "p\tG\t18\t5\t1\nq\t\t12\t1\t0\n", Files.readString(dir.resolve("out/reprint.spc.tsv")));
        assertEquals("PROTID\tGENEID\tA_INT\tB_INT\nna\tna\tsample\tcontrol\np\tG\t1.2300E6\t0\n",
                Files.readString(dir.resolve("out/reprint.int.tsv")));
    }

    @Test void conflictingConditionsAndUnknownExperimentsFailWithoutReports() throws Exception {
        for (String labels : new String[]{"A\tone\nA\ttwo\nB\tthree\n","A\tone\nC\tthree\n"}) {
            String dest = "invalid" + labels.hashCode();
            assertEquals(2, run(HEADER, "experiment\tcondition\n" + labels, dest));
            assertTrue(Files.exists(dir.resolve(dest).resolve("WARNINGS.md")));
            assertFalse(Files.exists(dir.resolve(dest).resolve("reprint.spc.tsv")));
        }
    }

    @Test void refusesToTurnUnmeasuredIntensityIntoZero() throws Exception {
        assertEquals(2, run(HEADER + "p\tG\t17\t0\t1\tNA\t0\n", "experiment\tcondition\nA\tc\nB\ts\n", "missing"));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("protein-matrix"));
        assertFalse(Files.exists(dir.resolve("missing/reprint.int.tsv")));
    }
}
