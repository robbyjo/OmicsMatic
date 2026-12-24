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
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class GraftMCliTest {
    @TempDir Path dir;

    private static final String TAX = "tax_id,parent_id,rank,tax_name,root,genus,species\n"
            + "a,1,species,X,Root,amoA,X\nb,1,species,Y,Root,amoA,Y\n";
    private static final String JSON = """
            {"placements":[{"p":[["a",0.75],["b",0.25]],"nm":[["some_read_1",1],["z_0",1]]},
             {"p":[[null,0.01],["a",0.99]],"nm":[["z_1",5]]}],
             "fields":["classification","like_weight_ratio"]}
            """;
    private static final String DEPTH = "sample\tafter_total_reads\ns\t500000\nlow\t499999\nzero\t0\n";
    private static final String COUNTS = "ConsensusLineage\ta\tb\tother\nRoot\t2\t3\t4\nRoot; amoA; X\t6\t9\t3\n";
    private static final String PAIRS = "first\tsecond\tsample\na\tb\ts\n";

    private String file(String name, String text) throws IOException {
        Path p = dir.resolve(name);
        if (name.endsWith(".gz")) {
            try (var zip = new GZIPOutputStream(Files.newOutputStream(p))) {
                zip.write(text.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(p, text);
        return p.toString();
    }

    private Path run(int expected, String operation, String... args) throws IOException {
        Path out = dir.resolve("result-" + operation);
        var commands = new ArrayList<>(List.of(operation, "--out", out.toString()));
        commands.addAll(List.of(args));
        var log = new ByteArrayOutputStream();
        var stream = new PrintStream(log, true, StandardCharsets.UTF_8);
        int code = GraftMCli.run(commands.toArray(String[]::new), stream, stream);
        assertEquals(expected, code, log::toString);
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        if (code != 0) {
            String token = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(token));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(token));
            for (String product : List.of("work", "assignments.tsv", "combined_count_table.txt",
                    "rpkm.tsv", "selected.tsv", "samples.tsv", "unmatched.tsv"))
                assertFalse(Files.exists(out.resolve(product)), product);
        }
        return out;
    }

    @Test void orderedCountsAndAbundanceRoundTrip() throws IOException {
        Path result = run(0, "classify", "--taxonomy", file("taxonomy.csv", TAX),
                "--placements", file("p.json.gz", JSON), "--samples",
                file("mapping.tsv", "index\tsample\n0\tzero\n1\ts\n2\tlow\n"));
        var table = result.resolve("combined_count_table.txt");
        assertEquals("#ID\tzero\ts\tlow\tConsensusLineage\n1\t1\t1\t0\tRoot; amoA\n2\t0\t1\t0\tRoot; amoA; X\n",
                Files.readString(table));
        var warnings = Files.readString(result.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("non-unit") && warnings.contains("unknown"));
        assertTrue(Files.readString(result.resolve("assignments.tsv")).contains("s\tsome_read\tRoot; amoA\t1.0;1.0"));
        Path abundance = run(0, "abundance", "--marker", "bac_amoA", "--counts", table.toString(),
                "--depth", file("depth.tsv", DEPTH));
        assertEquals("sample\tRoot; amoA; X", Files.readAllLines(abundance.resolve("selected.tsv")).get(0));
    }

    @Test void resolvePicksBestPath() throws IOException {
        var result = run(0, "classify", "--taxonomy", file("t.csv", TAX),
                "--placements", file("p.json", JSON), "--mode", "resolve");
        assertTrue(Files.readString(result.resolve("assignments.tsv")).contains("1\tsome_read\tRoot; amoA; X\t1.0;1.0;0.75"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"0.74", "-1", "1e400", "\"0.75\"", "null"})
    void invalidSingle(String value) throws IOException {
        run(2, "classify", "--taxonomy", file("t.csv", TAX),
                "--placements", file("p.json", JSON.replace("0.75],[\"b\",0.25", value)));
    }

    @ParameterizedTest
    @ValueSource(strings = {"suffix", "duplicate", "unclassified", "unknown", "trailing", "short", "duplicate-key"})
    void malformedPlacementFailsWithoutPartialProducts(String variant) throws IOException {
        String json = switch (variant) {
            case "suffix" -> JSON.replace("z_1", "z");
            case "duplicate" -> JSON.replace("z_1", "some_read_1");
            case "unclassified" -> JSON.replace("classification", "edge_num");
            case "unknown" -> JSON.replace("\"a\",0.99", "\"absent\",0.99");
            case "trailing" -> JSON + "[]";
            case "short" -> JSON.replace(",0.99", "");
            default -> JSON.replace("\"fields\":", "\"fields\":[],\"fields\":");
        };
        run(2, "classify", "--taxonomy", file("t.csv", TAX), "--placements", file("p.json", json));
    }

    @Test void missingTaxonomySkipped() throws IOException {
        run(3, "classify", "--taxonomy", dir.resolve("missing.csv").toString(), "--placements", file("p.json", JSON));
    }

    @ParameterizedTest
    @ValueSource(strings = {"1\ts\n", "1\ts\n0\ts\n", "1\t#ID\n0\ts\n", "1\ts\n1\tz\n"})
    void badMapping(String rows) throws IOException {
        run(2, "classify", "--placements", file("p.json", JSON), "--taxonomy", file("t.csv", TAX),
                "--samples", file("mapping.tsv", "index\tsample\n" + rows));
    }

    @Test void pairedBoundaryAndExplicitZeroFill() throws IOException {
        Path out = run(0, "abundance", "--depth", file("d.tsv", DEPTH + "extra\t1000000\n"),
                "--counts", file("c.tsv", COUNTS), "--pairs", file("p.tsv", PAIRS),
                "--marker", "bac_amoA", "--absent", "zero");
        var rows = Files.readAllLines(out.resolve("rpkm.tsv"));
        assertEquals(3, rows.size());
        assertEquals("sample\tRoot_bac\tRoot; amoA; X", rows.get(0));
        assertEquals(15 / .186, Double.parseDouble(rows.get(1).split("\t")[2]), 1e-12);
        assertEquals("extra\t0.0\t0.0", rows.get(2));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("not observed zeros"));
        assertTrue(Files.readString(out.resolve("unmatched.tsv")).contains("other\tno_depth"));
        assertTrue(Files.readString(out.resolve("samples.tsv")).contains("low\t499999\tfalse\tfalse"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"absent", "duplicate-depth", "duplicate-column", "negative", "reuse",
            "collision", "wrong-marker", "no-eligible", "noninteger", "overflow", "duplicate-lineage"})
    void rejectBadJoinOrCount(String variant) throws IOException {
        String counts = switch (variant) {
            case "duplicate-column" -> COUNTS.replace("\tother", "\ta");
            case "negative" -> COUNTS.replace("\t9", "\t-9");
            case "noninteger" -> COUNTS.replace("\t9", "\t9.3");
            case "overflow" -> COUNTS.replace("\t9", "\t9223372036854775807");
            case "duplicate-lineage" -> COUNTS.replace("Root; amoA; X", "Root");
            default -> COUNTS;
        };
        String pairs = switch (variant) {
            case "reuse" -> PAIRS + "a\tother\tt\n";
            case "collision" -> PAIRS.replace("\ts\n", "\tother\n");
            default -> PAIRS;
        };
        String depth = switch (variant) {
            case "absent" -> DEPTH + "other2\t600000\n";
            case "duplicate-depth" -> DEPTH + "s\t23\n";
            case "no-eligible" -> DEPTH.replace("500000", "0");
            default -> DEPTH;
        };
        run(2, "abundance", "--depth", file("d.tsv", depth), "--counts", file("c.tsv", counts),
                "--pairs", file("p.tsv", pairs), "--marker", variant.equals("wrong-marker") ? "pNXR" : "bac_amoA");
    }
}
