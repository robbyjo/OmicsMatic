/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PyCisTargetStudyTest {
    @TempDir Path root;

    private int run(String... args) {
        return PyCisTargetStudy.run(args, new PrintStream(new ByteArrayOutputStream()), new PrintStream(new ByteArrayOutputStream()));
    }

    @Test void acceptsNativeTopicMembershipsAndNotebookDarGroupNames() throws Exception {
        Path topics = root.resolve("topics.tsv.gz");
        try (var gz = new GZIPOutputStream(Files.newOutputStream(topics))) {
            gz.write("topic\tfeature\tscore\nTopic1\tchr2:4-9\t0.7\nTopic2\tchr2:4-9\t0.6\n".getBytes(StandardCharsets.UTF_8));
        }
        Path dars = root.resolve("dars.tsv");
        Files.writeString(dars, "feature\tgroup\nchr2:5-8\tA / B\n");
        Path out = root.resolve("out");
        assertEquals(0, run("study", "--topics", topics.toString(), "--dars", dars.toString(), "--out", out.toString()));
        assertEquals("collection\tset\tchrom\tstart\tend\nTopics\tTopic1\tchr2\t4\t9\nTopics\tTopic2\tchr2\t4\t9\nDARs\tA_B\tchr2\t5\t8\n",
                Files.readString(out.resolve("map-inputs.tsv")));
        assertTrue(Files.readString(out.resolve("sets.tsv")).contains("DARs\tA / B\tA_B\t1\n"));
    }

    @Test void reportsMissingFilesAndRejectsAmbiguousGroupsWithoutPublishingPartialTables() throws Exception {
        Path topics = root.resolve("topics.tsv");
        Path skip = root.resolve("skip");
        assertEquals(3, run("study", "--topics", topics.toString(), "--out", skip.toString()));
        assertTrue(Files.readString(skip.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(skip.resolve("map-inputs.tsv")));
        Files.writeString(topics, "topic\tfeature\nTopic1\tchr2:4-9\n");
        Path dars = root.resolve("dars.tsv");
        Files.writeString(dars, "group\tfeature\nA - B\tchr2:1-3\nA B\tchr2:4-6\n");
        Path fail = root.resolve("fail");
        assertEquals(2, run("study", "--topics", topics.toString(), "--dars", dars.toString(), "--out", fail.toString()));
        assertTrue(Files.readString(fail.resolve("WARNINGS.md")).contains("both normalize"));
        assertFalse(Files.exists(fail.resolve("sets.tsv")));
        Path only = root.resolve("topics-only");
        assertEquals(0, run("study", "--topics", topics.toString(), "--out", only.toString()));
        assertTrue(Files.readString(only.resolve("WARNINGS.md")).contains("--dars"));
    }
}
