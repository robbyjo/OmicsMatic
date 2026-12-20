/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class PlinkLdCliTest {
    @TempDir Path dir;
    private static final List<String> IDS = List.of("index", "half", "fourfifths", "reverse",
            "partial", "constant", "nocalls", "other");
    private static final String HEADER = "CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2";
    private static final String PAIRS = "SNP_A\tSNP_B\nindex\thalf\nindex\tfourfifths\nindex\treverse\n";

    @BeforeEach void panel() throws IOException {
        // The seventh sample has parents and deliberately discordant calls.
        StringBuilder fam = new StringBuilder();
        for (int i = 1; i <= 6; i++) fam.append("F s").append(i).append(" 0 0 ").append(i % 2 + 1).append(" -9\n");
        file("panel.fam", fam + "F child s2 s1 1 -9\n");
        var bim = new StringBuilder();
        var bed = new ByteArrayOutputStream();
        bed.writeBytes(new byte[] {0x6c, 0x1b, 0x01});
        int[] pos = {1, 500001, 500002, 500003, 500004, 500005, 500006, 1};
        String[] a1 = {"0002220", "0000112", "0001122", "2220000", ".000112", "2222220", "......2", "0002222"};
        for (int i = 0; i < IDS.size(); i++) {
            bim.append(i == 7 ? 2 : 1).append(' ').append(IDS.get(i)).append(" 0 ")
                    .append(pos[i]).append(" A G\n");
            int packed = 0;
            for (int j = 0; j < a1[i].length(); j++) {
                int code = switch (a1[i].charAt(j)) {
                    case '2' -> 0;
                    case '.' -> 1;
                    case '1' -> 2;
                    case '0' -> 3;
                    default -> throw new AssertionError();
                };
                packed |= code << (2*j);
            }
            bed.write(packed);
            bed.write(packed >>> 8);
        }
        file("panel.bim", bim.toString());
        Files.write(dir.resolve("panel.bed"), bed.toByteArray());
    }

    private String file(String name, String content) throws IOException {
        return Files.writeString(dir.resolve(name), content).toString();
    }

    private Path run(int expected, String name, String... extra) {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("--task", "ld", "--bfile", dir.resolve("panel").toString(),
                "--out", out.toString(), "--no-log", "--no-config"));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            int status = PlinkToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, status, bytes::toString);
        }
        if (expected != 0) {
            assertFalse(bytes.toString().isBlank());
            assertFalse(Files.exists(out.resolve("plink.ld")));
            assertFalse(Files.exists(out.resolve("plink.ld.bin")));
            assertFalse(Files.exists(out.resolve("paired-n.tsv")));
        }
        return out;
    }

    private static double[][] square(Path path, int n) throws IOException {
        List<String> rows = Files.readAllLines(path);
        assertEquals(n, rows.size());
        double[][] result = new double[n][n];
        for (int i = 0; i < n; i++) {
            String[] fields = rows.get(i).strip().split("\\s+");
            assertEquals(n, fields.length);
            for (int j = 0; j < n; j++) result[i][j] = fields[j].equalsIgnoreCase("nan")
                    ? Double.NaN : Double.parseDouble(fields[j]);
        }
        return result;
    }

    private static List<String> table(Path out) throws IOException {
        List<String> rows = Files.readAllLines(out.resolve("plink.ld"));
        assertEquals(HEADER, rows.get(0).strip().replaceAll("\\s+", " "));
        var pairs = new ArrayList<String>();
        for (String row : rows.subList(1, rows.size())) {
            String[] f = row.strip().split("\\s+");
            assertEquals(7, f.length);
            pairs.add(f[2] + "/" + f[5] + "/" + Double.parseDouble(f[6]));
        }
        return pairs;
    }

    @Test void signedSquareUsesBimA1PairwiseCallsAndFounders() throws IOException {
        Path out = run(0, "signed", "--format", "square", "--stat", "r", "--encoding", "text");
        double[][] r = square(out.resolve("plink.ld"), 8);
        double[][] n = square(out.resolve("paired-n.tsv"), 8);
        assertEquals(1, r[0][0]);
        assertEquals(Math.sqrt(.5), r[0][1], 1e-6);
        assertEquals(Math.sqrt(.8), r[0][2], 1e-6);
        assertEquals(-1, r[0][3]);
        assertEquals(2.0/3, r[0][4], 1e-6);
        assertEquals(1, r[0][7]);
        assertEquals(6, n[0][1]);
        assertEquals(5, n[0][4]);
        assertEquals(6, n[0][5]);
        assertEquals(0, n[0][6]);
        assertTrue(Double.isNaN(r[0][5]));
        assertTrue(Double.isNaN(r[0][6]));
        for (int i = 0; i < 8; i++) for (int j = 0; j < 8; j++) {
            assertEquals(r[i][j], r[j][i]);
            assertEquals(n[i][j], n[j][i]);
        }
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("nonfounder"));
        assertFalse(warnings.isBlank());
    }

    @Test void binarySquareIsLittleEndianAndIncludesUndefinedPairs() throws IOException {
        Path text = run(0, "squared", "--format", "square", "--stat", "r2");
        Path bin = run(0, "binary", "--format", "square", "--stat", "r2", "--encoding", "bin");
        double[][] r2 = square(text.resolve("plink.ld"), 8);
        assertEquals(.5, r2[0][1], 1e-12);
        assertEquals(.8, r2[0][2], 1e-12);
        assertEquals(1, r2[0][3]);
        assertEquals(4.0/9, r2[0][4], 1e-6);
        assertTrue(Double.isNaN(r2[0][6]));
        ByteBuffer bytes = ByteBuffer.wrap(Files.readAllBytes(bin.resolve("plink.ld.bin"))).order(ByteOrder.LITTLE_ENDIAN);
        assertEquals(8*8*Double.BYTES, bytes.remaining());
        for (double[] row : r2) for (double value : row) assertEquals(value, bytes.getDouble(), 1e-6);
        assertEquals(-1L, Files.mismatch(text.resolve("paired-n.tsv"), bin.resolve("paired-n.tsv")));
    }

    @Test void exactWindowAndHalfThresholdIncludeEquality() throws IOException {
        Path out = run(0, "boundary", "--format", "table", "--stat", "r2", "--ld-window", "8",
                "--ld-window-kb", "500", "--ld-window-r2", "0.5", "--r2-rule", "ge", "--ld-snp", "index");
        assertEquals(List.of("index/index/1.0", "index/half/0.5"), table(out));
        Path strict = run(0, "strict", "--format", "table", "--stat", "r2", "--ld-window", "8",
                "--ld-window-kb", "500", "--ld-window-r2", "0.5", "--r2-rule", "gt", "--ld-snp", "index");
        assertEquals(List.of("index/index/1.0"), table(strict));
    }

    @Test void explicitPairsCompareExactFourFifthsAndRespectRequestedDistance() throws IOException {
        String pairs = file("requests.tsv", PAIRS);
        Path strict = run(0, "gt", "--format", "table", "--stat", "r2", "--pairs", pairs,
                "--ld-window-r2", "0.8", "--r2-rule", "gt");
        assertEquals(List.of("index/reverse/1.0"), table(strict));
        Path inclusive = run(0, "ge", "--format", "table", "--stat", "r2", "--pairs", pairs,
                "--ld-window-r2", "0.8", "--r2-rule", "ge");
        assertEquals(List.of("index/fourfifths/0.8", "index/reverse/1.0"), table(inclusive));
        Path bounded = run(0, "bounded", "--format", "table", "--stat", "r2", "--pairs", pairs,
                "--ld-window-r2", "0.5", "--ld-window-kb", "500", "--r2-rule", "ge");
        assertEquals(List.of("index/half/0.5"), table(bounded));
    }

    @Test void selectionKeepsBimOrderAndMinorOrientationUsesSelectedFounders() throws IOException {
        String extract = file("extract.txt", "reverse\nhalf\nindex\n");
        String keep = file("keep.txt", "F s6\nF s5\nF s4\nF s2\nF s1\nF child\n");
        Path asIs = run(0, "bim", "--format", "square", "--stat", "r", "--extract", extract,
                "--keep", keep, "--allele-order", "bim");
        Path minor = run(0, "minor", "--format", "square", "--stat", "r", "--extract", extract,
                "--keep", keep, "--allele-order", "minor");
        var markers = Files.readAllLines(asIs.resolve("markers.tsv"));
        assertEquals(4, markers.size());
        for (int i = 0; i < 3; i++) assertTrue(Arrays.asList(markers.get(i+1).split("\t")).contains(
                List.of("index", "half", "reverse").get(i)), markers::toString);
        assertEquals(5, square(asIs.resolve("paired-n.tsv"), 3)[0][1]);
        double[][] r = square(asIs.resolve("plink.ld"), 3);
        double[][] flipped = square(minor.resolve("plink.ld"), 3);
        assertEquals(2.0/3, r[0][1], 1e-6);
        assertEquals(-2.0/3, flipped[0][1], 1e-6);
        assertEquals(-1, r[0][2]);
        assertEquals(1, flipped[0][2]);
    }

    @Test void invalidRequestsAndSelectionsDoNotPublishMatrices() throws IOException {
        run(2, "bad-stat", "--format", "square", "--stat", "dprime");
        run(2, "bad-rule", "--format", "table", "--stat", "r2", "--r2-rule", "eq");
        run(2, "bad-threshold", "--format", "table", "--stat", "r2", "--ld-window-r2", "1.1");
        run(2, "bad-pairs", "--format", "table", "--stat", "r2", "--pairs",
                file("malformed.tsv", "SNP_A\tWRONG\nindex\thalf\n"));
        run(2, "bad-keep", "--format", "square", "--stat", "r", "--keep", file("missing.txt", "F s1\nF s2\nF bad\n"));
        run(2, "too-few", "--format", "square", "--stat", "r", "--keep", file("few.txt", "F s1\nF child\n"));
        run(2, "duplicate", "--format", "square", "--stat", "r", "--extract", file("dup.txt", "half\nhalf\n"));
        run(2, "unknown", "--format", "square", "--stat", "r", "--extract", file("unknown.txt", "index\nabsent\n"));
    }

    @Test void missingPrerequisiteSkipsAndExistingDirectoryIsPreserved() throws IOException {
        Path out = run(3, "missing", "--format", "square", "--stat", "r", "--keep", dir.resolve("absent").toString());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        Path sentinel = Files.createDirectory(dir.resolve("existing")).resolve("original");
        Files.writeString(sentinel, "retain");
        run(2, "existing", "--format", "square", "--stat", "r");
        assertEquals("retain", Files.readString(sentinel));
        Files.move(dir.resolve("panel.bed"), dir.resolve("original.bed"));
        Path noBed = run(3, "no-bed", "--format", "square", "--stat", "r");
        assertTrue(Files.readString(noBed.resolve("WARNINGS.md")).contains("SKIP3"));
    }
}
