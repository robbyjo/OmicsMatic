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

class RctdCliTest {
    @TempDir Path dir;
    private int run(String name, String... options) {
        var args = new ArrayList<>(List.of("rctd", "--out", dir.resolve(name).toString(), "--rscript",
                dir.resolve("absent-rscript").toString()));
        args.addAll(List.of(options));
        try (var sink = new PrintStream(new ByteArrayOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new), sink, sink);
        }
    }

    @Test void dispatchesBothOriginalModes() {
        var text = new ByteArrayOutputStream();
        try (var out = new PrintStream(text)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"rctd", "--help"}, out, out));
        }
        assertTrue(text.toString().contains("full|doublet"));
        assertTrue(text.toString().contains("two-type-weights.tsv"));
    }

    @Test void skipsUnavailableVersionedRuntimeAndProtectsTheDestination() throws Exception {
        Path ref = Files.writeString(dir.resolve("ref.rds"), "reference");
        Path spat = Files.writeString(dir.resolve("spat.rds"), "spatial");
        String[] inputs = {"--mode", "full", "--spatial-rds", spat.toString(), "--reference-rds", ref.toString()};
        assertEquals(3, run("run", inputs));
        String notice = Files.readString(dir.resolve("run/WARNINGS.md"));
        assertTrue(notice.contains("SKIPPED.") && notice.contains("spacexr 2.2.1"));
        String manifest = Files.readString(dir.resolve("run/manifest.yaml"));
        assertTrue(manifest.contains(FollowupSupport.hash(ref)));
        assertTrue(manifest.contains(FollowupSupport.hash(spat)));
        assertFalse(Files.exists(dir.resolve("run/results")));
        assertEquals(2, run("run", inputs));
        assertEquals(notice, Files.readString(dir.resolve("run/WARNINGS.md")));
    }

    @Test void rejectsMixedInputsOnSameSideAndMissingSparseAxes() throws Exception {
        assertEquals(2, run("ambiguous", "--spatial-rds", "a", "--coordinates", "b", "--reference-rds", "c"));
        assertTrue(Files.readString(dir.resolve("ambiguous/WARNINGS.md")).contains("--coordinates"));
        Path tab = Files.writeString(dir.resolve("measurements.tsv"), "q");
        assertEquals(2, run("axes", "--spatial-counts", tab.toString(), "--spatial-format", "mtx",
                "--coordinates", tab.toString(), "--reference-rds", tab.toString()));
        assertTrue(Files.readString(dir.resolve("axes/WARNINGS.md")).contains("--spatial-features"));
        assertEquals(2, run("mislabel", "--reference-counts", "c", "--spatial-rds", "s", "--reference-barcodes", "b"));
    }

    @Test void validatesVersionThresholdsAndRawAndRdsCombination() throws Exception {
        Path raw = Files.writeString(dir.resolve("counts.tsv"), "g\ta\nq\t1\n");
        Path xy = Files.writeString(dir.resolve("xy.tsv"), "spot_id\tx\ty\na\t1\t2\n");
        assertEquals(3, run("mixed", "--spatial-counts", raw.toString(), "--coordinates", xy.toString(),
                "--reference-rds", raw.toString(), "--mode", "doublet", "--seed", "117", "--cores", "1"));
        assertEquals(2, run("mode", "--mode", "multi"));
        assertEquals(2, run("edition", "--edition", "latest"));
        assertEquals(2, run("minmax", "--umi-min", "200", "--umi-max", "100"));
    }
}
