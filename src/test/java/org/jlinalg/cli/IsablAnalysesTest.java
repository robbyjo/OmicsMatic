/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class IsablAnalysesTest {
    @TempDir Path dir;
    private static final String MINIMAL = """
            {"pk":1,"status":"STARTED","application":{"name":"MONDRIAN-VARIANTCALLING"}}
            """.strip();
    private static final String SECOND = MINIMAL.replace("\"pk\":1", "\"pk\":2");
    private static final String NEXT = "\"https://isabl.example/api/v1/analyses?offset=1&limit=1\"";

    private static String page(long count, String next, String rows) {
        return "{\"count\":" + count + ",\"next\":" + next + ",\"results\":[" + rows + "]}";
    }

    private static String bundle(String... pages) {
        return "{\"pages\":[" + String.join(",", pages) + "]}";
    }

    private List<IsablAnalyses.Analysis> read(String json) throws IOException {
        return IsablAnalyses.read(Files.writeString(dir.resolve("analyses.json"), json));
    }

    private static IsablAnalyses.Page live(String json) throws IOException {
        return IsablAnalyses.page(json.getBytes(StandardCharsets.UTF_8));
    }

    private void invalid(String json) {
        var error = assertThrows(IOException.class, () -> read(json));
        assertFalse(error.getMessage().contains("PRIVATE"));
        assertNull(error.getCause());
    }

    // Synthetic examples following the Isabl serializers and the Shah lab's partial-record fixtures.
    @Test void projectsOnlySupportedLinksAndResultFiles() throws Exception {
        String row = """
                {
                  "pk":9007199254740993, "status":"SUCCEEDED",
                  "application":{"pk":3,"name":"MONDRIAN-QC","version":"test","settings":{"secret":"PRIVATE"}},
                  "targets":[
                    {"pk":10,"system_id":"EXP_10","sample":{"pk":41,"individual":{"identifier":"I1"}},
                     "projects":[{"pk":123,"title":"Study Ω"},{"pk":124},{"title":"Second"}]},
                    {"pk":11,"projects":[{"pk":124}],"sample":{"pk":42}}
                  ],
                  "references":[20,{"pk":21,"system_id":"EXP_21"}],
                  "analyses":[{"pk":32,"application":{"name":"UPSTREAM"}},33],
                  "results":{"reads":"reads.csv.gz","metrics":"/data/metrics.csv.gz","vartrix":"gs://data/counts",
                             "hscn":"hscn.tsv","token":"PRIVATE","extra":[{"file":"PRIVATE"}]}
                }
                """;
        var analysis = read("[" + row + "]").get(0);
        assertEquals(new IsablAnalyses.Analysis(9007199254740993L, "MONDRIAN-QC", "test", "SUCCEEDED",
                List.of(new IsablAnalyses.Target(10, "EXP_10", "I1", List.of("Study Ω", "Second")),
                        new IsablAnalyses.Target(11, "", "", List.of())), List.of(20L, 21L), List.of(32L, 33L),
                Map.of("reads", "reads.csv.gz", "metrics", "/data/metrics.csv.gz", "vartrix", "gs://data/counts",
                        "hscn", "hscn.tsv")), analysis);
        assertFalse(analysis.toString().contains("PRIVATE"));
        assertEquals(List.of(analysis), live(page(1, "null", row)).results());
        assertThrows(UnsupportedOperationException.class, () -> analysis.targets().clear());
        assertThrows(UnsupportedOperationException.class, () -> analysis.results().clear());
    }

    @Test void acceptsPartialRecordsAndAllPersistedStatuses() throws Exception {
        assertEquals(List.of(), read("[]"));
        assertEquals(List.of(), read(page(0, "null", "")));
        assertEquals(List.of(), read(bundle(page(0, "null", ""))));
        for (String status : List.of("CREATED", "STAGED", "SUBMITTED", "STARTED", "IN_PROGRESS", "FINISHED",
                "SUCCEEDED", "FAILED", "REJECTED")) {
            var row = MINIMAL.replace("STARTED", status);
            assertEquals(List.of(new IsablAnalyses.Analysis(1, "MONDRIAN-VARIANTCALLING", "", status,
                    List.of(), List.of(), List.of(), Map.of())), read(page(1, "null", row)));
        }
        var partial = MINIMAL.replace("{\"pk\":1", "{\"results\":{\"metrics\":null},\"pk\":1");
        assertEquals(Map.of(), read("[" + partial + "]").get(0).results());
    }

    @Test void distinguishesIndividualLivePagesFromCompleteExports() throws Exception {
        var first = page(2, NEXT, MINIMAL);
        var last = page(2, "null", SECOND);
        assertEquals(2, live(first).count());
        assertEquals("https://isabl.example/api/v1/analyses?offset=1&limit=1", live(first).next());
        assertNull(live(last).next());
        assertEquals(List.of(1L, 2L), read(bundle(first, last)).stream().map(IsablAnalyses.Analysis::pk).toList());
        invalid(first);
        invalid(last);
        assertThrows(IOException.class, () -> live(bundle(first, last)));
        assertThrows(IOException.class, () -> live("[" + MINIMAL + "]"));
    }

    @Test void requiresCompleteConsistentPagination() {
        var first = page(2, NEXT, MINIMAL);
        var last = page(2, "null", SECOND);
        for (String json : List.of(bundle(), bundle(first), bundle(first, first), bundle(last, first),
                bundle(first, page(2, "null", MINIMAL)), bundle(first, page(3, "null", SECOND)),
                bundle(first, last, page(2, "null", "")), bundle(page(2, "null", MINIMAL), last),
                bundle(page(3, NEXT, MINIMAL), page(3, NEXT, SECOND), page(3, "null", MINIMAL.replace(":1", ":3"))),
                "{\"results\":[],\"count\":0}", "{\"next\":null,\"results\":[]}", "{\"count\":0,\"next\":null}",
                "{\"count\":0,\"next\":null,\"results\":[],\"pages\":[]}", page(0, "null", MINIMAL),
                page(-1, "null", ""), page(0, NEXT, ""), page(1, NEXT, MINIMAL), page(2, "\"\"", MINIMAL),
                page(2, "\"javascript:PRIVATE\"", MINIMAL), page(1, "null", MINIMAL).replace("\"count\":1", "\"count\":1.0"),
                "[" + MINIMAL + "," + MINIMAL + "]")) invalid(json);
        assertThrows(IOException.class, () -> live(page(2, NEXT, "")));
        assertThrows(IOException.class, () -> live(page(2, "null", MINIMAL + "," + MINIMAL)));
    }

    @Test void checksExplicitPagePositionsAndPreviousLinksInOfflineBundles() throws Exception {
        String first = page(2, NEXT, MINIMAL).replaceFirst("\\{", "{\"previous\":null,");
        String last = page(2, "null", SECOND).replaceFirst("\\{", "{\"previous\":\"?page=1\",");
        assertEquals(2, read(bundle(first, last)).size());
        assertEquals(2, read(bundle(first.replace("offset=1", "page=2"), last)).size());
        for (String position : List.of("offset=2", "page=1", "page=2&offset=1", "offset=1&%6fffset=1"))
            invalid(bundle(first.replace("offset=1", position), last));
        invalid(bundle(first.replace(":null", ":\"?page=1\""), last));
        invalid(bundle(first, last.replace("\"?page=1\"", "null")));
    }

    @Test void rejectsMalformedAndAmbiguousDataWithoutLeakingDetails() {
        for (String pk : List.of("0", "-1", "null", "true", "\"1\"", "1.1", "1e0", "9223372036854775808"))
            invalid("[" + MINIMAL.replace(":1", ":" + pk) + "]");
        for (String extra : List.of("\"pk\":1", "\"p\\u006b\":1", "\"analyses\":[1]", "\"analyses\":[3,{\"pk\":3}]",
                "\"references\":[{}]", "\"references\":[0]", "\"dependencies\":[4]", "\"targets\":[{}]",
                "\"targets\":[{\"pk\":3},{\"pk\":3}]", "\"targets\":[{\"pk\":3,\"system_id\":\"PRIVATE\\tID\"}]",
                "\"targets\":[{\"pk\":3,\"projects\":[{\"title\":\"PRIVATE\\n\"}]}]",
                "\"targets\":[{\"pk\":3,\"sample\":{\"individual\":{\"identifier\":\"PRIVATE\\u0000\"}}}]",
                "\"results\":{\"metrics\":false}", "\"results\":{\"reads\":{\"path\":\"PRIVATE\"}}",
                "\"results\":{\"vartrix\":\"https://data.example/file?token=PRIVATE\"}",
                "\"results\":{\"hscn\":\"s3://user:PRIVATE@data.example/file\"}",
                "\"results\":{\"hscn\":\"s3://user:PRIVATE@invalid_host/file\"}",
                "\"results\":{\"reads\":\"file#PRIVATE\"}", "\"results\":{\"metrics\":\"\\nPRIVATE\"}",
                "\"extra\":[{\"PRIVATE\":1,\"PRIVATE\":2}]", "\"PRIVATE\":{oops}"))
            invalid("[{" + extra + "," + MINIMAL.substring(1) + "]");
        for (String json : List.of("", "{}", "[{}]", "[] []", "//PRIVATE\n[]", "[null]", "[{]", "[1,]",
                "[" + MINIMAL.replace("MONDRIAN-VARIANTCALLING", " ") + "]",
                "[" + MINIMAL.replace("MONDRIAN-VARIANTCALLING", "PRIVATE\\r") + "]",
                "[" + MINIMAL.replace("STARTED", "INVALID") + "]",
                "[" + MINIMAL.replace("\"STARTED\"", "true") + "]")) invalid(json);
    }

    @Test void rejectsInvalidUtf8EvenInIgnoredFields() {
        byte[] payload = page(0, "null", "").replace("{", "{\"unused\":\"!\",")
                .getBytes(StandardCharsets.UTF_8);
        for (int i = 0; i < payload.length; i++) if (payload[i] == '!') payload[i] = (byte) 0xff;
        assertThrows(IOException.class, () -> IsablAnalyses.page(payload));
    }
}
