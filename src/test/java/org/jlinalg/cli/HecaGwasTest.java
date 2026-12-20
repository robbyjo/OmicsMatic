/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class HecaGwasTest {
    @TempDir Path temp;
    private static final String HEADER = "chromosome\tbase_pair_location\teffect_allele\tother_allele"
            + "\tbeta\tstandard_error\teffect_allele_frequency\tp_value\n";
    private static final String CORRECTED = "hm_chrom\thm_pos\thm_pos\thm_other_allele\thm_effect_allele\thm_beta\tstandard_error\n";
    private static final String OUTPUT = "GCST90205183_buildGRCh38_corrected.tsv";
    private static final String VALID = "1\t97\tG\tA\t-0.01\t0.02\t0.3\t0.6\n";

    private static Map<String,String> options(Path file, int chunk) {
        return Map.of("input", file.toString(), "chunk-rows", Integer.toString(chunk), "build", "GRCh38");
    }

    private static List<String> contents(Path dir) throws IOException {
        try (var files = Files.list(dir)) {
            return files.map(p -> p.getFileName().toString()).sorted().toList();
        }
    }

    @Test void notebookHeaderAndEffectsAreLiteralAndUnderscoresAreFilteredBeforeIntegerConversion() throws Exception {
        String data = "p_value   other_allele chromosome effect_allele  base_pair_location standard_error "
                + "beta  effect_allele_frequency rsid\r\n"
                + ".2\tT\t10\tC\t5\t0.0123\t1.230000000000000001\t.1\trs2\r\n"
                + "NA NA 1_KI270706v1_random NA NA NA NA NA NA\r\n"
                + ".4  t 2    aG   35 .04  -3.20e-3  .5  rs3\r\n"
                + ".1 C 02 G 9 0.5 -0.0 .8 rs4\r\n";
        Path in = temp.resolve("input.tsv.gz");
        try (var out = new GZIPOutputStream(Files.newOutputStream(in))) {
            out.write(data.getBytes(StandardCharsets.UTF_8));
        }
        Path dir = Files.createDirectory(temp.resolve("result"));
        Map<String,Object> manifest = new HashMap<>();
        List<String> warnings = new ArrayList<>();
        HecaGwas.run(options(in, 1), dir, manifest, warnings);
        assertEquals(CORRECTED + "2\t9\t9\tC\tG\t-0.0\t0.5\n"
                + "2\t35\t35\tt\taG\t-3.20e-3\t.04\n"
                + "10\t5\t5\tT\tC\t1.230000000000000001\t0.0123\n", Files.readString(dir.resolve(OUTPUT)));
        assertEquals(4L, manifest.get("input_rows"));
        assertEquals(1L, manifest.get("excluded_underscore"));
        assertEquals(3L, manifest.get("output_rows"));
        assertEquals(0L, manifest.get("duplicate_positions"));
        assertEquals(FollowupSupport.hash(in), manifest.get("input_sha256"));
        assertEquals(FollowupSupport.hash(dir.resolve(OUTPUT)), manifest.get("corrected_sha256"));
        assertEquals(List.of(OUTPUT), contents(dir));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("excluded 1")));
    }

    @Test void stableAcrossMergeLevelsAndChunkSizesIncludingExactRepeats() throws Exception {
        StringBuilder input = new StringBuilder(HEADER);
        Map<Integer,List<String>> ordered = new TreeMap<>();
        for (int i = 0; i < 103; i++) {
            int pos = 98 - i % 11;
            int value = i % 44;
            input.append("2\t").append(pos).append("\tA\tG\t").append(value).append("\t1\t.25\t.4\n");
            ordered.computeIfAbsent(pos, k -> new ArrayList<>()).add("2\t" + pos + "\t" + pos + "\tG\tA\t" + value + "\t1\n");
        }
        StringBuilder expected = new StringBuilder(CORRECTED);
        ordered.values().forEach(rows -> rows.forEach(expected::append));
        Path in = Files.writeString(temp.resolve("input.tsv"), input);
        for (int chunk : new int[]{1, 4, 103, 200000}) {
            Path dir = Files.createDirectory(temp.resolve("chunk-" + chunk));
            Map<String,Object> manifest = new HashMap<>();
            HecaGwas.run(options(in, chunk), dir, manifest, new ArrayList<>());
            assertEquals(expected.toString(), Files.readString(dir.resolve(OUTPUT)));
            assertEquals(92L, manifest.get("duplicate_positions"));
            assertEquals(List.of(OUTPUT), contents(dir));
        }
    }

    @Test void requiresAllNamedColumnsEvenWhenDiscardedAndRefusesDuplicateNames() throws Exception {
        Path dir = Files.createDirectory(temp.resolve("work"));
        for (String bad : List.of(HEADER.replace("p_value", "p"),
                HEADER.replace("effect_allele_frequency", "beta"), HEADER.replace("other_allele", ""))) {
            Path in = Files.writeString(temp.resolve("input"), bad + VALID);
            assertThrows(IOException.class, () -> HecaGwas.run(options(in, 2), dir, new HashMap<>(), new ArrayList<>()));
        }
        assertEquals(List.of(), contents(dir));
    }

    @Test void malformedRetainedRowsLeaveNoRunsOrCorrectedFile() throws Exception {
        Path dir = Files.createDirectory(temp.resolve("work"));
        Files.writeString(dir.resolve("keep.run"), "unrelated");
        for (String bad : List.of("X\t97\tG\tA\t.3\t.4\t.1\t.6\n", VALID.replace("97", "0"),
                VALID.replace("97", "1.2"), VALID.replace("\tA\t", "\t\t"), VALID.replace("-0.01", "NaN"),
                VALID.replace("-0.01", "1e999"), VALID.replace("-0.01", "0x1.0p3"),
                VALID.replace("0.02", "-1"), VALID.replace("0.02", "0"),
                VALID.replace("\t0.3", ""), VALID.replace("\tG", "\t G"))) {
            Path in = Files.writeString(temp.resolve("input"), HEADER + VALID + bad);
            IOException ex = assertThrows(IOException.class,
                    () -> HecaGwas.run(options(in, 1), dir, new HashMap<>(), new ArrayList<>()));
            assertTrue(ex.getMessage().contains("data row 2"));
            assertEquals(List.of("keep.run"), contents(dir));
        }
        assertEquals("unrelated", Files.readString(dir.resolve("keep.run")));
    }

    @Test void excludedPopulationAndInvalidBuildOrChunkCannotYieldAResult() throws Exception {
        Path in = Files.writeString(temp.resolve("input"), HEADER + "1_alt\t0\tG\tA\tNA\tNA\tNA\tNA\n");
        Path dir = Files.createDirectory(temp.resolve("work"));
        assertThrows(IOException.class, () -> HecaGwas.run(options(in, 1), dir, new HashMap<>(), new ArrayList<>()));
        Files.writeString(in, HEADER + VALID);
        for (int chunk : new int[]{0, 500001})
            assertThrows(IllegalArgumentException.class,
                    () -> HecaGwas.run(options(in, chunk), dir, new HashMap<>(), new ArrayList<>()));
        Map<String,String> wrong = new HashMap<>(options(in, 1));
        wrong.put("build", "GRCh37");
        assertThrows(IOException.class, () -> HecaGwas.run(wrong, dir, new HashMap<>(), new ArrayList<>()));
        assertEquals(List.of(), contents(dir));
    }

    @Test void refusesToOverwriteInputAndExistingOutput() throws Exception {
        Path dir = Files.createDirectory(temp.resolve("work"));
        Path existing = Files.writeString(dir.resolve(OUTPUT), HEADER + VALID);
        assertThrows(FileAlreadyExistsException.class,
                () -> HecaGwas.run(options(existing, 1), dir, new HashMap<>(), new ArrayList<>()));
        assertEquals(HEADER + VALID, Files.readString(existing));
        assertEquals(List.of(OUTPUT), contents(dir));
    }

    @Test void missingInputIsUnavailableAndInvalidUtf8Fails() throws Exception {
        Path dir = Files.createDirectory(temp.resolve("work"));
        Path missing = temp.resolve("missing");
        assertThrows(VariantScoreAnalysis.Unavailable.class,
                () -> HecaGwas.run(options(missing, 1), dir, new HashMap<>(), new ArrayList<>()));
        Path invalid = Files.writeString(temp.resolve("bad"), HEADER + VALID);
        Files.write(invalid, new byte[]{(byte) 0xff}, StandardOpenOption.APPEND);
        assertThrows(IOException.class,
                () -> HecaGwas.run(options(invalid, 1), dir, new HashMap<>(), new ArrayList<>()));
        assertEquals(List.of(), contents(dir));
    }
}
