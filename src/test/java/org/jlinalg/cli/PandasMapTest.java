/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PandasMapTest {
    private static final String HEADER = "chrom\trsid\tcm\tbp";
    private static final String UNIFORM = "1\t.\t0\t0\n1\t.\t100\t100000000\n";
    @TempDir Path dir;
    private int next;

    private record Run(List<String> lines, Map<String,Object> manifest, List<String> warnings) {}

    private Run calculate(String data, String... settings) throws Exception {
        Path out = Files.createDirectory(dir.resolve("output" + ++next));
        Path map = dir.resolve("knots" + next + ".tsv");
        if (data != null) Files.writeString(map, data);
        var options = new LinkedHashMap<String,String>();
        options.put("map", map.toString());
        for (int i = 0; i < settings.length; i += 2) options.put(settings[i], settings[i + 1]);
        var manifest = new LinkedHashMap<String,Object>();
        var warnings = new ArrayList<String>();
        PandasMap.calculate(options, out, manifest, warnings);
        return new Run(Files.readAllLines(out.resolve("map.tsv")), manifest, warnings);
    }

    @Test void interleavedUnsortedChromosomesPreserveFirstAppearanceAndSortKnotsByCm() throws Exception {
        var run = calculate("X\tr4\t4\t210\n2\tstart\t1\t10\nX\tr0\t0\t0\n2\tend\t5\t90\n"
                + "X\tr1\t1\t10\nX\tr2\t2\t50\n", "step", "0.5");
        assertEquals(List.of(HEADER,
                "X\t.\t0.5\t5.0", "X\t.\t1.0\t10.0", "X\t.\t1.5\t30.0", "X\t.\t2.0\t50.0",
                "X\t.\t2.5\t90.0", "X\t.\t3.0\t130.0",
                "2\t.\t1.5\t20.0", "2\t.\t2.0\t30.0", "2\t.\t2.5\t40.0", "2\t.\t3.0\t50.0",
                "2\t.\t3.5\t60.0", "2\t.\t4.0\t70.0"), run.lines);
        assertEquals(6, run.manifest.get("input_rows"));
        assertEquals(2, run.manifest.get("chromosomes"));
        assertEquals(12, run.manifest.get("output_rows"));
        assertTrue(run.warnings.isEmpty());
    }

    @Test void floatGridUsesRepresentableStepWithoutRepeatedAdditionOrRounding() throws Exception {
        var run = calculate("1\t.\t2\t100\n1\t.\t2.6\t160\n", "step", "0.1");
        assertEquals(5, run.lines.size());
        var last = run.lines.get(4).split("\t");
        assertEquals(2.4000000000000004, Double.parseDouble(last[2]));
        assertEquals(140.0, Double.parseDouble(last[3]), 1e-12);
    }

    @Test void releasedMapCardinalitiesAndEndpointsAfterTwoCmCut() throws Exception {
        // P209 uniform.telocut.cM{0.02,0.05,0.10}.map in the authors' bd4af8e1 release.
        // In the last grid the nominal stop is included by arange's floating-point length.
        String[] steps = {"0.02", "0.05", "0.10"};
        int[] raw = {4998, 1998, 999}, trimmed = {4798, 1918, 959};
        double[] first = {2.02, 2.05, 2.1}, last = {97.96, 97.9, 97.9};
        for (int i = 0; i < steps.length; i++) {
            var run = calculate(UNIFORM, "step", steps[i], "telocut", "2");
            assertEquals(raw[i], run.manifest.get("grid_rows"));
            assertEquals(trimmed[i], run.manifest.get("output_rows"));
            assertEquals(trimmed[i] + 1, run.lines.size());
            assertEquals(HEADER, run.lines.get(0));
            assertEquals(first[i], Double.parseDouble(run.lines.get(1).split("\t")[2]), 1e-13);
            assertEquals(last[i], Double.parseDouble(run.lines.get(trimmed[i]).split("\t")[2]), 1e-13);
            for (String row : run.lines.subList(1, run.lines.size())) {
                var fields = row.split("\t");
                assertEquals(Double.parseDouble(fields[2]) * 1e6, Double.parseDouble(fields[3]), 1e-8);
            }
        }
    }

    @Test void defaultStepPreservesFractionalPositionThatAffectsDownstreamCoverage() throws Exception {
        var run = calculate(UNIFORM);
        assertEquals(4999, run.lines.size());
        assertFalse(run.manifest.containsKey("telocut_cm"));
        assertEquals("1\t.\t0.02\t20000.0", run.lines.get(1));
        var fields = run.lines.get(2304).split("\t");
        assertEquals(46.080000000000005, Double.parseDouble(fields[2]));
        assertEquals(46080000.00000001, Double.parseDouble(fields[3]));
    }

    @Test void telocutUsesInclusiveExtremaOfTheConcatenatedGrid() throws Exception {
        var run = calculate("a\t.\t0\t0\na\t.\t6\t60\nb\t.\t10\t100\nb\t.\t16\t160\n",
                "step", "1", "telocut", "2");
        assertEquals(List.of(HEADER, "a\t.\t3.0\t30.0", "a\t.\t4.0\t40.0",
                "b\t.\t11.0\t110.0", "b\t.\t12.0\t120.0"), run.lines);
        assertTrue(run.warnings.stream().anyMatch(w -> w.contains("global")));
    }

    @Test void shortIntervalsAndCompleteTrimmingKeepHeaderWithWarning() throws Exception {
        var narrow = calculate("X\t.\t0\t10\nX\t.\t2\t20\n", "step", "1");
        var trimmed = calculate("X\t.\t0\t10\nX\t.\t6\t20\n", "step", "1", "telocut", "2");
        for (Run run : List.of(narrow, trimmed)) {
            assertEquals(List.of(HEADER), run.lines);
            assertFalse(run.warnings.isEmpty());
        }
    }

    @Test void compressedMapAndCrlfProducePlainUtf8Tsv() throws Exception {
        Path map = dir.resolve("source.tsv.gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(map))) {
            stream.write("chrZ\t.\t0\t0\r\nchrZ\t.\t3\t1.5\r\n".getBytes(StandardCharsets.UTF_8));
        }
        var options = Map.of("map", map.toString(), "step", "1");
        PandasMap.calculate(options, dir, new LinkedHashMap<>(), new ArrayList<>());
        assertEquals(HEADER + "\nchrZ\t.\t1.0\t0.5\n", Files.readString(dir.resolve("map.tsv")));
    }

    @Test void rejectsMalformedAndUndefinedInterpolationInputs() {
        for (String map : List.of("", HEADER + "\n", "\t.\t0\t1\n", "1\t.\t1\n", "1\t.\t1\t2\t3\n",
                "1\t.\tNaN\t0\n", "1\t.\t1\tInfinity\n", "1\t.\t0.5\t0\n1\t.\t5e-1\t120\n",
                "1\t" + "a".repeat(16384) + "\t0\t0\n"))
            assertThrows(IOException.class, () -> calculate(map));
        assertThrows(NoSuchFileException.class, () -> calculate(null));
    }

    @Test void rejectsInvalidStepsCutsAndExplosiveGridsBeforePublishing() {
        for (String step : List.of("0", "-1"))
            assertThrows(IllegalArgumentException.class, () -> calculate(UNIFORM, "step", step));
        assertThrows(IllegalArgumentException.class, () -> calculate(UNIFORM, "telocut", "-2"));
        for (String step : List.of("NaN", "Infinity", "1e-250", "1e-6"))
            assertThrows(IOException.class, () -> calculate(UNIFORM, "step", step));
        assertFalse(Files.exists(dir.resolve("output" + next).resolve("map.tsv")));
    }
}
