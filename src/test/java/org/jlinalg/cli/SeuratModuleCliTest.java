/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.stats.SeuratModuleScore;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SeuratModuleCliTest {
    @TempDir Path dir;
    private static final String SETS = "module\tgene\nB\tg1\nA\tg10\nB\tg3\nA\tg1\n";
    private static final String HEADER = "gene\tC2\tC1\n";
    private static String data() {
        StringBuilder s = new StringBuilder(HEADER);
        for (int i = 0; i < 12; i++) s.append("g").append(i).append('\t').append(i).append("\t0\n");
        return s.toString();
    }

    private String read(String name) throws IOException {
        return Files.readString(dir.resolve("out").resolve(name));
    }

    private String run(int code, String data, String modules, int ctrl) throws IOException {
        Path matrix = dir.resolve("data.tsv.gz");
        if (data != null) try (var gz = new GZIPOutputStream(Files.newOutputStream(matrix))) {
            gz.write(data.getBytes(StandardCharsets.UTF_8));
        }
        Path sets = Files.writeString(dir.resolve("modules.tsv"), modules);
        var output = new ByteArrayOutputStream();
        try (var stream = new PrintStream(output, true, StandardCharsets.UTF_8)) {
            String[] options = {"--expression", matrix.toString(), "--modules", sets.toString(),
                    "--nbin", "3", "--ctrl", String.valueOf(ctrl), "--out", dir.resolve("out").toString()};
            assertEquals(code, SeuratModuleCli.run(options, stream, stream), output.toString());
        }
        String text = output.toString(StandardCharsets.UTF_8);
        assertTrue(read("analysis-status.json").contains("\"exit_code\":" + code));
        if (code != 0) {
            assertTrue(text.contains(code == 3 ? "SKIP3" : "FAIL2"));
            assertTrue(read("WARNINGS.md").contains(code == 3 ? "SKIP3" : "FAIL2"));
            for (String f : List.of("scores.tsv", "controls.tsv", "bins.tsv", "work"))
                assertFalse(Files.exists(dir.resolve("out").resolve(f)));
        }
        return text;
    }

    @Test void preservesModuleFeatureAndCellOrderWithStreamingGzip() throws IOException {
        run(0, data(), SETS, 2);
        double[][] x = new double[12][2];
        for (int i = 0; i < 12; i++) x[i][0] = i;
        var result = SeuratModuleScore.score(x, new int[][]{{1,3},{10,1}}, 3, 2, 1);
        var rows = read("scores.tsv").lines().toList();
        assertEquals("cell\tB\tA", rows.get(0));
        for (int i = 0; i < 2; i++) {
            String[] v = rows.get(i + 1).split("\t");
            assertEquals("C" + (2 - i), v[0]);
            for (int j = 0; j < 2; j++)
                assertEquals(result.scores()[j][i], Double.parseDouble(v[j + 1]), 1e-15);
        }
        var genes = new ArrayList<String>();
        for (int[] c : result.controls()) for (int i : c) genes.add("g" + i);
        assertEquals(genes, read("controls.tsv").lines().skip(1).map(s -> s.split("\t")[2]).toList());
        assertEquals(13, read("bins.tsv").lines().count());
        assertTrue(read("manifest.yaml").contains(FollowupSupport.hash(dir.resolve("data.tsv.gz"))));
    }

    @Test void overlapRemainsVisible() throws IOException {
        assertTrue(run(0, data(), SETS, 4).contains("WARNING"));
        assertTrue(read("controls.tsv").contains("\ttrue\n"));
        assertTrue(read("manifest.yaml").contains("module_control_overlaps: 4"));
    }

    @Test void missingMatrixSkips() throws IOException {
        assertTrue(run(3, null, SETS, 2).contains("data.tsv.gz"));
    }

    @Test void missingFeatureFailsWithoutChangingTheSignature() throws IOException {
        assertTrue(run(2, data(), SETS.replace("g10", "G10"), 2).contains("G10"));
    }

    @Test void repeatedMembershipFails() throws IOException {
        assertTrue(run(2, data(), SETS + "B\tg1\n", 2).contains("repeated gene"));
    }

    @Test void rejectsAmbiguousFeature() throws IOException {
        assertTrue(run(2, data() + "g0\t10\t10\n", SETS, 2).contains("Duplicate expression"));
    }

    @Test void noSilentMissingValueRemovalEvenOutsideSignature() throws IOException {
        assertTrue(run(2, data() + "unknown\t0\tNaN\n", SETS, 2).contains("unknown in C1"));
    }

    @Test void failsOnDuplicateCell() throws IOException {
        run(2, data().replace("C2", "C1"), SETS, 2);
    }

    @Test void failsIfControlBinTooSmall() throws IOException {
        run(2, data(), SETS, 5);
    }
}
