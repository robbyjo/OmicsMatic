/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import javax.imageio.ImageIO;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class PretextViewCliTest {
    @TempDir Path tmp;
    private final ByteArrayOutputStream out = new ByteArrayOutputStream();
    private final ByteArrayOutputStream err = new ByteArrayOutputStream();
    private static final String GOOD = "bin\tB\tA\nB\t0\t127\nA\t127\t255\n";

    private int run(String... args) {
        return PretextViewCli.run(args, new PrintStream(out), new PrintStream(err));
    }

    private Path file(String name) {
        return tmp.resolve("result").resolve(name);
    }

    private int render(String content, String... options) throws IOException {
        Path in = tmp.resolve("input.tsv.gz");
        if (content != null) {
            try (var gz = new GZIPOutputStream(Files.newOutputStream(in))) {
                gz.write(content.getBytes(StandardCharsets.UTF_8));
            }
        }
        List<String> args = new ArrayList<>(List.of("render", "--input", in.toString(), "--out", file("").toString()));
        args.addAll(Arrays.asList(options));
        return run(args.toArray(String[]::new));
    }

    @Test void defaultPaletteAndInputOrder() throws IOException {
        assertEquals(0, render(GOOD), err.toString());
        var image = ImageIO.read(file("matrix.png").toFile());
        assertEquals(2, image.getHeight());
        assertEquals(2, image.getWidth());
        assertEquals(0x010004, image.getRGB(0, 0) & 0xffffff);
        assertEquals(0xb83556, image.getRGB(1, 0) & 0xffffff);
        assertEquals(0xf5ffa3, image.getRGB(1, 1) & 0xffffff);
        assertEquals(List.of("pixel\tbin", "0\tB", "1\tA"), Files.readAllLines(file("axes.tsv")));
        var table = Files.readAllLines(file("transfer.tsv"));
        assertEquals(257, table.size());
        assertEquals("127\t2\t127\t\"#B83556\"", table.get(128));
        for (int i = 0; i < 256; i++) assertEquals(i, Integer.parseInt(table.get(i + 1).split("\t")[2]));
        String plot = Files.readString(file("view.svg"));
        assertTrue(plot.contains(">A</text>") && plot.contains(">B</text>"));
        assertTrue(plot.contains(Base64.getEncoder().encodeToString(Files.readAllBytes(file("matrix.png")))));
        assertTrue(Files.readString(file("manifest.yaml")).contains("input_sha256:"));
        assertFalse(Files.exists(file("WARNINGS.md")));
    }

    @Test void quadraticTransfer() throws IOException {
        assertEquals(0, render(GOOD, "--palette", "black-body", "--mid", "0"));
        var table = Files.readAllLines(file("transfer.tsv"));
        assertEquals("0\t1\t0\t\"#000000\"", table.get(1));
        assertTrue(table.get(128).startsWith("127\t2\t63\t"));
        assertEquals("255\t1\t255\t\"#FFFFFF\"", table.get(256));
    }

    @Test void singletonAndFlatCurveWarning() throws IOException {
        assertEquals(0, render("bin\tSingle\nSingle\t0\n", "--palette", "kindlmann",
                "--min", "0.5", "--max", "0.5"));
        assertEquals("0\t1\t128\t\"#078A44\"", Files.readAllLines(file("transfer.tsv")).get(1));
        assertTrue(Files.readString(file("analysis-status.json")).contains("completed-with-warnings"));
        assertTrue(Files.readString(file("WARNINGS.md")).contains("same display color"));
        assertTrue(err.toString().contains("WARNING"));
    }

    private void diagnostics(String code) throws IOException {
        assertTrue(err.toString().contains(code));
        assertTrue(Files.readString(file("WARNINGS.md")).contains(code));
        try (var files = Files.list(file(""))) {
            assertEquals(List.of("WARNINGS.md", "analysis-status.json", "manifest.yaml"),
                    files.map(p -> p.getFileName().toString()).sorted().toList());
        }
    }

    @Test void halfwayRoundingWarning() throws IOException {
        assertEquals(0, render(GOOD, "--min", "0.5", "--max", "0.5"));
        var table = Files.readAllLines(file("transfer.tsv"));
        assertTrue(table.get(1).startsWith("0\t1\t128\t"));
        assertTrue(table.get(128).startsWith("127\t2\t127\t"));
        assertTrue(Files.readString(file("WARNINGS.md")).contains("rounding"));
        assertTrue(err.toString().contains("WARNING"));
    }

    @Test void missingInput() throws IOException {
        assertEquals(3, render(null));
        diagnostics("SKIP3");
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "bin\n", "bins\tx\nx\t1", "bin\tNA\nNA\t2", "bin\t.<x>\nx\t3",
            "bin\tx\tx\nx\t0\t0\nx\t0\t0", "bin\tx\ny\t1", "bin\tx\nx\t1\nx\t1", "bin\tx\n",
            "bin\tx\nx\t", "bin\tx\nx\t1\t2", "bin\tx\nx\t-1", "bin\tx\nx\t256", "bin\tx\nx\t0.2",
            "bin\tx\nx\tNaN", "bin\tx\ty\nx\t1\t2\ny\t1\t2"})
    void invalidMatrix(String bad) throws IOException {
        assertEquals(2, render(bad));
        diagnostics("FAIL2");
    }

    @ParameterizedTest
    @ValueSource(strings = {"--max 1.1", "--min -1", "--mid NaN", "--max 0.4", "--min 0.6", "--palette unknown"})
    void invalidControls(String args) throws IOException {
        assertEquals(2, render(GOOD, args.split(" ")));
        diagnostics("FAIL2");
    }

    @Test void noOverwrite() throws IOException {
        Files.createDirectory(file(""));
        Files.writeString(file("keep"), "original");
        assertEquals(2, render(GOOD));
        assertEquals("original", Files.readString(file("keep")));
        assertFalse(Files.exists(file("view.svg")));
    }

    @Test void licenseAndHelp() {
        assertEquals(0, run("--license"));
        assertTrue(out.toString().contains("Ed Harry, Wellcome Sanger Institute"));
        assertEquals(0, run("--help"));
        assertTrue(out.toString().contains("pretext-view render"));
        assertEquals(2, run("unknown"));
        assertEquals(2, run("render", "--unsupported", "argument"));
    }
}
