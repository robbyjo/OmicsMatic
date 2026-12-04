/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import io.jhdf.HdfFile;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GsMapCauchyCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();
    private final PrintStream log = new PrintStream(messages, true, StandardCharsets.UTF_8);

    private Path gzip(String name, String text) throws Exception {
        Path path = dir.resolve(name);
        try (var output = new GZIPOutputStream(Files.newOutputStream(path))) {
            output.write(text.getBytes(StandardCharsets.UTF_8));
        }
        return path;
    }

    private String read(Path path) throws Exception {
        try (var input = new GZIPInputStream(Files.newInputStream(path))) {
            return new String(input.readAllBytes(), StandardCharsets.UTF_8);
        }
    }

    private int run(Path output, Path... pairedInputs) {
        List<String> args = new ArrayList<>(List.of("gsmap-cauchy", "--no-config", "--annotation", "region", "--out", output.toString()));
        for (int i = 0; i < pairedInputs.length; i += 2)
            args.addAll(List.of("--section", pairedInputs[i].toString(), pairedInputs[i + 1].toString()));
        return JLinAlgCli.run(args.toArray(String[]::new), log, log);
    }

    @Test void poolsCategoricalH5adAndExportedObsAfterSpotInference() throws Exception {
        Path h5 = dir.resolve("part.h5ad");
        try (var root = HdfFile.write(h5)) {
            var obs = root.putGroup("obs");
            obs.putAttribute("_index", "barcode");
            obs.putDataset("barcode", new String[]{"2", "1", "4"});
            var cat = obs.putGroup("region");
            cat.putDataset("categories", new String[]{"cortex", "n/a"});
            cat.putDataset("codes", new int[]{0, 1, -1});
        }
        Path ldsc = gzip("one.csv.gz", "spot,p\n002,0.80\n001,0.2\n002,0.40\n005,0.05\n");
        Path tsv = Files.writeString(dir.resolve("regions.tsv"), "obs_id\tregion\na\tcortex\nb\tbrain\n");
        Path more = gzip("two.csv.gz", "spot,p\nb,0.01\na,0.1\n");
        Path output = dir.resolve("results.csv.gz");
        assertEquals(0, run(output, ldsc, h5, more, tsv), messages.toString());
        List<String> rows = read(output).lines().toList();
        assertEquals("annotation,p_cauchy,p_median", rows.get(0));
        assertEquals(4, rows.size());
        assertTrue(rows.contains("n/a,0.5,0.2"));
        assertTrue(rows.contains("brain,0.5,0.01"));
        String[] cortex = rows.stream().filter(line -> line.startsWith("cortex,")).findFirst().orElseThrow().split(",");
        var expected = GsMapCauchy.combine("cortex", List.of(.8, .4, .1), log);
        assertEquals(expected.cauchy(), Double.parseDouble(cortex[1]));
        assertEquals(.4, Double.parseDouble(cortex[2]));
    }

    @Test void agreesWithEmptyFilteredBoundaryTinyAndMissingInputs() {
        var constant = GsMapCauchy.combine("x", Collections.nCopies(19, .1), log);
        assertEquals(.5, constant.cauchy());
        assertEquals(.1, constant.median());
        assertEquals(.1, GsMapCauchy.combine("x", Collections.nCopies(20, .1), log).cauchy(), 1e-15);
        assertEquals(0, GsMapCauchy.combine("x", Collections.nCopies(20, 0.0), log).cauchy());
        assertEquals(1, GsMapCauchy.combine("x", Collections.nCopies(20, 1.0), log).cauchy());
        assertTrue(messages.toString().contains("exactly 0"));
        var mixed = new ArrayList<>(Collections.nCopies(19, 0.0));
        mixed.add(1.0);
        assertThrows(IllegalArgumentException.class, () -> GsMapCauchy.combine("x", mixed, log));
        assertThrows(IllegalArgumentException.class, () -> GsMapCauchy.combine("x", Collections.nCopies(20, Double.NaN), log));
        var skippedMissing = GsMapCauchy.combine("x", List.of(.4, Double.NaN), log);
        assertEquals(.5, skippedMissing.cauchy());
        assertTrue(Double.isNaN(skippedMissing.median()));
        assertEquals(1.5e-300, GsMapCauchy.combine("x", List.of(1e-300, 3e-300), log).cauchy(), 1e-314);
    }

    @Test void reproducesNumpyScipyTailRoundingAndGsMapAsymptote() {
        assertEquals(0x1.e689e1p-29, GsMapCauchy.cauchyTail(0x1.5701bebcc5d5dp+26));
        assertEquals(0x1.dp-48, GsMapCauchy.cauchyTail(0x1.69f08c0016c97p+45));
        assertEquals(3.1086244689504383e-15, GsMapCauchy.cauchyTail(1e14));
        assertEquals((1 / 1e16) / Math.PI, GsMapCauchy.cauchyTail(1e16));
    }

    @Test void emptyJoinCanDiscardAnEntireNonnumericPColumn() throws Exception {
        Path malformed = gzip("bad.csv.gz", "spot,p\nx,0.25\ny,bad\n");
        Path obs = Files.writeString(dir.resolve("obs.tsv"), "spot\tregion\nz\tdented\n");
        Path out = dir.resolve("result.csv.gz");
        assertEquals(0, run(out, malformed, obs), messages.toString());
        assertEquals("annotation,p_cauchy,p_median\n", read(out));
        Path integers = gzip("integer.csv.gz", "spot,p\nz,1\n");
        assertEquals(2, run(out, malformed, obs, integers, obs));
        assertTrue(messages.toString().contains("pooled object-dtype"));
        Path floats = gzip("float.csv.gz", "spot,p\nz,0.5\n");
        assertEquals(0, run(out, malformed, obs, floats, obs), messages.toString());
        assertTrue(read(out).contains("dented,0.5,0.5"));
        Files.writeString(obs, "spot\tregion\nx\tdented\n");
        assertEquals(2, run(out, malformed, obs));
        assertTrue(messages.toString().contains("nonnumeric p column"));
    }

    @Test void rejectsDuplicateObsAndMissingSelectedLabelsAndPreservesOldOutput() throws Exception {
        Path tsv = dir.resolve("labels.tsv");
        Path ldsc = gzip("spots.csv.gz", "spot,p\nx,0.2\n");
        Path output = Files.writeString(dir.resolve("old.csv.gz"), "previous result");
        Files.writeString(tsv, "spot\tregion\nx\ta\nx\tb\n");
        assertEquals(2, run(output, ldsc, tsv));
        assertTrue(messages.toString().contains("uniquely valued"));
        Files.writeString(tsv, "spot\tregion\nx\t\n");
        assertEquals(2, run(output, ldsc, tsv));
        assertTrue(messages.toString().contains("Missing annotation"));
        assertEquals("previous result", Files.readString(output));
        Files.writeString(tsv, "spot\tregion\ny\tb\n");
        assertEquals(0, run(output, ldsc, tsv), messages.toString());
        assertEquals("annotation,p_cauchy,p_median\n", read(output));
    }
}
