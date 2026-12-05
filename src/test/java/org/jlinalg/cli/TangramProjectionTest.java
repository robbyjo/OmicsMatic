/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import org.jlinalg.spatial.TangramProjection;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import static org.junit.jupiter.api.Assertions.*;

class TangramProjectionTest {
    @TempDir Path dir;

    @Test void promotesBeforeAddingAndPreservesCategoricalOrderAcrossBlocks() {
        var p = new TangramProjection(new String[]{"b", "a", "b", "b"}, 2);
        p.addBlock(new float[]{16777216f, .25f, 8f, .125f}, 2);
        p.addBlock(new float[]{1f, .5f, -16777216f, .75f}, 2);
        assertEquals(List.of("b", "a"), p.columns());
        assertArrayEquals(new double[]{1, 8}, p.scores()[0]);
        assertArrayEquals(new double[]{1.5, .125}, p.scores()[1]);
    }

    @Test void reproducesMissingCategoryTemporaryColumnCollisionAndNonfiniteMultiplication() {
        var p = new TangramProjection(new String[]{"b", null, "cl", "a", "b"}, 2);
        p.addBlock(new double[]{2, Double.POSITIVE_INFINITY, 8, 1, 3, 1, 4, 1, 5, 1}, 5);
        assertEquals(List.of("b", "", "a"), p.columns());
        assertArrayEquals(new double[]{7, 0, 0}, p.scores()[0]);
        assertArrayEquals(new double[]{Double.POSITIVE_INFINITY, Double.NaN, Double.NaN}, p.scores()[1]);
        var only = new TangramProjection(new String[]{"cl"}, 1);
        only.addBlock(new double[]{1}, 1);
        assertEquals(List.of(), only.columns());
        assertEquals(0, only.scores()[0].length);
    }

    @Test void h5adProjectionUsesEveryRowAndChecksSpatialOrder() throws Exception {
        Path mapping = dir.resolve("mapping.h5ad");
        Path spatial = dir.resolve("spatial.h5ad");
        try (var h = HdfFile.write(mapping)) {
            var obs = h.putGroup("obs");
            obs.putDataset("_index", new String[]{"c1", "c2", "c3"});
            var label = obs.putGroup("label");
            label.putDataset("categories", new String[]{"unused", "a", "z"});
            label.putDataset("codes", new byte[]{2, 1, 2});
            obs.putDataset("F_out", new float[]{0f, .5f, 1f});
            var var = h.putGroup("var");
            var.putAttribute("_index", "barcodes");
            var.putDataset("barcodes", new String[]{"s2", "s1"});
            h.putDataset("X", new float[][]{{.125f, .875f}, {.5f, .5f}, {.75f, .25f}});
        }
        try (var h = HdfFile.write(spatial)) {
            h.putGroup("obs").putDataset("_index", new String[]{"s2", "s1"});
        }
        var capture = new ByteArrayOutputStream();
        try (var print = new PrintStream(capture)) {
            var args = new String[]{"--mapping", mapping.toString(), "--spatial", spatial.toString(),
                    "--annotation", "label", "--threshold", "1", "--out", dir.resolve("out").toString()};
            assertEquals(0, TangramProjectionCommand.run(args, print, print), capture::toString);
            assertEquals(List.of("spot_id\tz\ta", "s2\t0.875\t0.5", "s1\t1.125\t0.5"),
                    Files.readAllLines(dir.resolve("out/results/cell-type-scores.tsv")));
            assertTrue(capture.toString().contains("WARNING."));
            assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("explicitly subset"));
            Files.delete(spatial);
            try (var h = HdfFile.write(spatial)) {
                h.putGroup("obs").putDataset("_index", new String[]{"s1", "s2"});
            }
            args[args.length - 1] = dir.resolve("out2").toString();
            assertEquals(2, TangramProjectionCommand.run(args, print, print));
            assertTrue(capture.toString().contains("same order"));
            assertFalse(Files.exists(dir.resolve("out2")));
        }
    }
}
