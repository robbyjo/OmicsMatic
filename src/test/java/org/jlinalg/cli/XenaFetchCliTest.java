/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.net.URI;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class XenaFetchCliTest {
    @TempDir Path root;

    private static byte[] response(URI endpoint, String query) {
        String result;
        if (query.startsWith("(query")) {
            result = "[{\"name\":\"matrix\",\"type\":\"genomicMatrix\",\"status\":\"loaded\","
                    + "\"text\":\"{\\\"version\\\":\\\"v1\\\",\\\"unit\\\":\\\"log2(norm_count+1)\\\"}\"}]";
        } else if (query.startsWith("(map :value")) result = "[\"s1\",\"s2\"]";
        else if (query.startsWith("(map :name")) result = "[\"A\",\"B\",\"sampleID\"]";
        else {
            assertEquals("(fetch [{:table \"matrix\" :columns [\"B\" \"A\"] :samples [\"s2\" \"s1\"]}])", query);
            result = "[[1.25,\"NaN\"],[null,-2.5]]";
        }
        return result.getBytes(StandardCharsets.UTF_8);
    }

    private int run(String dest, XenaResponses.Source api, String... extra) throws Exception {
        Path features = root.resolve("genes"), samples = root.resolve("ids");
        Files.writeString(features, "B\nA\nabsent\n"); Files.writeString(samples, "s2\nabsent\ns1\n");
        var args = new ArrayList<>(List.of("fetch","--hub","https://xena.example.org","--dataset","matrix",
                "--features",features.toString(),"--samples",samples.toString(),"--out",root.resolve(dest).toString()));
        args.addAll(List.of(extra));
        try (var sink = new PrintStream(new ByteArrayOutputStream())) {
            return XenaFetchCli.run(args.toArray(String[]::new), sink, sink, api);
        }
    }

    @Test void preservesOrderMissingAndReplaysWithoutNetwork() throws Exception {
        assertEquals(0,run("first",XenaFetchCliTest::response));
        Path first = root.resolve("first");
        assertEquals("feature\ts2\ts1\nB\t1.25\tNA\nA\tNA\t-2.5\n",Files.readString(first.resolve("expression.tsv")));
        assertTrue(Files.readString(first.resolve("samples.tsv")).contains("absent\tabsent"));
        assertTrue(Files.readString(first.resolve("features.tsv")).endsWith("absent\tabsent\n"));
        assertTrue(Files.readString(first.resolve("WARNINGS.md")).contains("2 source measurements"));
        assertEquals(0,run("replay",(u,q)-> { throw new AssertionError("offline attempted I/O"); },
                "--reuse",first.toString(),"--offline","true"));
        assertArrayEquals(Files.readAllBytes(first.resolve("expression.tsv")), Files.readAllBytes(root.resolve("replay/expression.tsv")));
    }

    @Test void partialResumeRequiresUnchangedEdition() throws Exception {
        XenaResponses.Source interrupted = (u,q) -> {
            if (q.startsWith("(fetch")) throw new XenaResponses.Unavailable("HTTP 503");
            return response(u,q);
        };
        assertEquals(3,run("partial",interrupted));
        assertFalse(Files.exists(root.resolve("partial/expression.tsv")));
        String prior = root.resolve("partial").toString();
        assertEquals(3,run("offline",(u,q)->{throw new AssertionError();},"--reuse",prior,"--offline","true"));
        var sent = new ArrayList<String>();
        assertEquals(0,run("resume",(u,q)->{sent.add(q);return response(u,q);},"--reuse",prior));
        assertEquals(2,sent.size());
        assertTrue(sent.get(0).startsWith("(query"));
        assertTrue(Files.isRegularFile(root.resolve("resume/responses/edition-recheck.receipt.json")));
        assertEquals(2,run("changed",(u,q)->new String(response(u,q),StandardCharsets.UTF_8)
                .replace("v1","v2").getBytes(StandardCharsets.UTF_8),"--reuse",prior));
        assertFalse(Files.exists(root.resolve("changed/expression.tsv")));
    }

    @Test void corruptCacheIsReportedAndInvalidMatrixNeverPublished() throws Exception {
        assertEquals(0,run("one",XenaFetchCliTest::response));
        Path cached;
        try (var paths=Files.list(root.resolve("one/responses"))) {
            cached=paths.filter(p->!p.toString().endsWith(".receipt.json")).findFirst().orElseThrow();
        }
        Files.writeString(cached,"[]");
        assertEquals(2,run("bad",(u,q)->{throw new AssertionError();},"--reuse",root.resolve("one").toString(),"--offline","true"));
        assertTrue(Files.readString(root.resolve("bad/WARNINGS.md")).contains("checksum"));
        assertEquals(2,run("shape",(u,q)->q.startsWith("(fetch") ? "[[1]]".getBytes(StandardCharsets.UTF_8) : response(u,q)));
        assertFalse(Files.exists(root.resolve("shape/expression.tsv")));
    }

    @Test void missingDatasetAndAbsentInputsAreActionable() throws Exception {
        assertEquals(3,run("absent",(u,q)->"[]".getBytes(StandardCharsets.UTF_8)));
        assertTrue(Files.readString(root.resolve("absent/WARNINGS.md")).contains("Dataset not found"));
        assertEquals(3,run("reuse",XenaFetchCliTest::response,"--reuse",root.resolve("unknown").toString()));
        assertFalse(Files.exists(root.resolve("reuse/expression.tsv")));
    }
}
