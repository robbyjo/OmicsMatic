/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class OmniPathLigrecTest {
    @TempDir Path dir;
    private static final String HEADER = "source\ttarget\tgenesymbol_intercell_source\tgenesymbol_intercell_target\tsources\n";
    private String message;
    private int run(String... args) {
        String[] command = new String[args.length+1];
        command[0] = "omnipath";
        System.arraycopy(args,0,command,1,args.length);
        var bytes = new ByteArrayOutputStream();
        try (var output = new PrintStream(bytes,true,StandardCharsets.UTF_8)) {
            int status = JLinAlgCli.run(command,output,output);
            message = bytes.toString(StandardCharsets.UTF_8);
            return status;
        }
    }

    private Path network() throws IOException {
        Path file = dir.resolve("network.tsv.gz");
        String data = HEADER
            + "u1\tu2\tCOMPLEX:b_A_X\tc\tfirst\n"
            + "u3\tu4\tB\tC\tsecond\n"
            + "u4\tu3\tc\tb\treverse\n"
            + "u5\tu6\t\tC\tempty\n"
            + "u7\tu8\tCOMPLEX:A_B\tCOMPLEX:C_D\tcombo\n";
        try (var zip = new GZIPOutputStream(Files.newOutputStream(file))) {
            zip.write(data.getBytes(StandardCharsets.UTF_8));
        }
        return file;
    }

    @Test void originalOrderingAndFirstFeatureResolveMinTies() throws IOException {
        Path means = Files.writeString(dir.resolve("means.tsv"),"gene\tmean_expression\na\t1\nB\t1\nb\t-5\nC\t4\nD\t0\n");
        Path target = dir.resolve("min");
        assertEquals(0,run("ligrec","--network",network().toString(),"--gene-means",means.toString(),"--out",target.toString()),message);
        assertEquals(List.of("source\ttarget","B\tC","C\tB","A\tD"),Files.readAllLines(target.resolve("pairs.tsv")));
        var captured = com.google.gson.JsonParser.parseString(Files.readString(target.resolve("squidpy-interactions.json"))).getAsJsonObject();
        assertEquals("[\"source\",\"target\"]",captured.get("columns").toString());
        assertEquals("[[\"B\",\"C\"],[\"C\",\"B\"],[\"A\",\"D\"]]",captured.get("rows").toString());
        assertTrue(captured.getAsJsonObject("provenance").getAsJsonObject("input_sha256").has("network"));
        List<String> evidence = Files.readAllLines(target.resolve("pair-evidence.tsv"));
        assertTrue(evidence.get(1).endsWith("1\tu1\tu2\tCOMPLEX:b_A_X\tc\tfirst"));
        assertTrue(Files.readString(target.resolve("manifest.yaml")).contains("duplicate_query_genes_removed: 1"));
    }

    @Test void allExpandsCombinationsInOrderAndRetainsDirection() throws IOException {
        Path expression = Files.writeString(dir.resolve("x.tsv"),"gene\tcell1\tcell2\nA\t1\t1\nB\t1\t1\nC\t0\t8\nD\t0\t0\n");
        Path target = dir.resolve("all");
        assertEquals(0,run("ligrec","--network",network().toString(),"--expression",expression.toString(),
                "--complex-policy","all","--out",target.toString()),message);
        assertEquals(List.of("source\ttarget","B\tC","A\tC","C\tB","A\tD","B\tD"),Files.readAllLines(target.resolve("pairs.tsv")));
    }

    @Test void badAndAbsentInputsHaveNoPartialScientificOutputs() throws IOException {
        Path means = Files.writeString(dir.resolve("m.tsv"),"gene\tmean_expression\nA\t1\nB\t1\n");
        Path broken = Files.writeString(dir.resolve("bad.tsv"),HEADER+"u\tv\ta\tb\tx\nwrong\twidth\n");
        Path target = dir.resolve("bad");
        assertEquals(2,run("ligrec","--network",broken.toString(),"--gene-means",means.toString(),"--out",target.toString()));
        assertFalse(Files.exists(target.resolve("pairs.tsv")));
        assertTrue(Files.readString(target.resolve("WARNINGS.md")).contains("line 3"));
        Path absent = dir.resolve("skip");
        assertEquals(3,run("ligrec","--network",dir.resolve("absent").toString(),"--gene-means",means.toString(),"--out",absent.toString()));
        assertTrue(Files.readString(absent.resolve("WARNINGS.md")).contains("Cannot read --network"));
        assertEquals(2,run("ligrec","--network",broken.toString(),"--gene-means",means.toString(),"--out",absent.toString()));
    }

    @Test void mixedInputReportsTheOriginalDirectionLimitation() throws IOException {
        var manifest = new java.util.HashMap<String,Object>();
        Path edges = Files.writeString(dir.resolve("edges.tsv"),"is_directed\n1\nTRUE\n0\nfalse\n");
        OmniPathCli.reportDirections(edges,dir,manifest);
        assertEquals(2L,manifest.get("directed_input_rows"));
        assertEquals(2L,manifest.get("undirected_input_rows"));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("filter the original interactions by is_directed"));
        Path allDirected = Files.createDirectory(dir.resolve("single"));
        Files.writeString(edges,"is_directed\ntrue\n1\n");
        OmniPathCli.reportDirections(edges,allDirected,new java.util.HashMap<>());
        assertFalse(Files.exists(allDirected.resolve("WARNINGS.md")));
    }

    @Test void noOverlapAndUnavailablePythonHaveDifferentExitCodes() throws IOException {
        Path net = network();
        Path data = Files.writeString(dir.resolve("m.tsv"),"gene\tmean_expression\nabsent\t0\n");
        assertEquals(2,run("ligrec","--network",net.toString(),"--gene-means",data.toString(),"--out",dir.resolve("none").toString()));
        assertTrue(message.contains("no interactions remain"));
        assertEquals(3,run("intercell","--interactions",net.toString(),"--transmitters",net.toString(),"--receivers",net.toString(),
             "--python",dir.resolve("missing-python").toString(),"--out",dir.resolve("no-runtime").toString()));
    }
}
