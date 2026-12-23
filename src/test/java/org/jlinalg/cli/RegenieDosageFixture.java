/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

abstract class RegenieDosageFixture {
    @TempDir Path dir;
    Path bgen, sample, traits, loco;
    List<String> ids;
    int serial;

    @BeforeEach void setup() throws Exception {
        sample = dir.resolve("cohort A.sample");
        traits = dir.resolve("traits.txt");
        loco = dir.resolve("predictions.txt");
        ids = new ArrayList<>();
        StringBuilder ox = new StringBuilder("ID_1 ID_2 missing sex\n0 0 0 D\n");
        StringBuilder y = new StringBuilder("FID IID Q B\n");
        for (int i = 0; i < 16; i++) {
            ids.add("F_i" + i);
            ox.append("F i").append(i).append(" 0 ").append(1 + i % 2).append('\n');
            int k = 15 - i;
            y.append("F i").append(k).append(' ').append(k).append(' ').append(k % 4 < 2 ? 0 : 1).append('\n');
        }
        Files.writeString(sample, ox);
        Files.writeString(traits, y);
        var perm = new ArrayList<>(ids);
        Collections.reverse(perm);
        StringBuilder pred = new StringBuilder("FID_IID " + String.join(" ", perm) + "\n");
        for (int chr = 1; chr <= 23; chr++) pred.append(chr).append(" 0".repeat(16)).append('\n');
        Files.writeString(loco, pred);
        write("01");
    }

    void write(String chromosome) throws Exception {
        bgen = dir.resolve("dosage" + (++serial) + ".bgen");
        var markers = new ArrayList<BgenLayout2.Variant>();
        for (String id : List.of("fraction", "uncertain", "empty", "fixed", "border", "certain"))
            markers.add(new BgenLayout2.Variant("variant", id, chromosome, 4000000 + markers.size(), "AT", "A"));
        BgenLayout2.write(bgen, ids, markers, "", 8, "zlib", false, (j, block) -> {
            for (int i = 0; i < 16; i++) {
                if (j == 2 || j == 0 && i == 15) block.add(Double.NaN, Double.NaN, Double.NaN);
                else if (j == 1) {
                    double a = i % 3 == 1 ? .4 : .6;
                    block.add(a, 0, 1 - a);
                } else if (j == 3) block.add(1, 0, 0);
                else if (j == 4 && i == 0) block.add(.2, .8, 0);
                else if (j == 4) block.add(1, 0, 0);
                else if (j == 0 && i % 2 == 0) block.add(.2, .4, .4);
                else if (i % 3 == 1) block.add(1, 0, 0);
                else if (i % 3 == 0) block.add(0, 0, 1);
                else block.add(0, 1, 0);
            }
        });
    }

    Path run(int code, boolean oxford, boolean binary, String... flags) throws IOException {
        Path out = dir.resolve("run" + (++serial));
        var args = new ArrayList<>(List.of("--method", binary ? "bt-java" : "qt-java",
                "--genotypes", bgen.toString(), "--loco", loco.toString(), "--phenotypes", traits.toString(),
                "--phenotype-columns", binary ? "B" : "Q", "--out", out.toString()));
        if (oxford) args.addAll(List.of("--sample", sample.toString()));
        var extra = List.of(flags);
        if (!extra.contains("--format")) args.addAll(List.of("--format", "bgen"));
        if (!extra.contains("--min-mac")) args.addAll(List.of("--min-mac", "0.5"));
        if (!extra.contains("--allele-order")) args.addAll(List.of("--allele-order", "first"));
        args.addAll(extra);
        var bytes = new ByteArrayOutputStream();
        try (var print = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(code, RegenieToolsCli.run(args.toArray(String[]::new), print, print), bytes::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        for (String table : extra.contains("bed") ? List.of("results.tsv", "excluded.tsv")
                : List.of("results.tsv", "excluded.tsv", "dosages.tsv"))
            assertEquals(code == 0, Files.isRegularFile(out.resolve(table)));
        if (code != 0) assertTrue(bytes.toString().contains(code == 3 ? "SKIP3" : "FAIL2"));
        return out;
    }

    static Map<String,String> record(Path out, String file, String id) throws IOException {
        try (var table = AnalysisFileSupport.open(out.resolve(file + ".tsv"), "ID")) {
            for (var row : table) {
                assertTrue(row.isConsistent());
                if (id.equals(row.get("ID"))) return row.toMap();
            }
        }
        throw new AssertionError(file + " missing " + id);
    }

}
