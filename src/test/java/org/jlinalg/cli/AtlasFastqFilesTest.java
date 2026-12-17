/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class AtlasFastqFilesTest {
    @TempDir Path root;
    private Path dir;
    private Path inventory;
    private static final String ONE = "@record1 1:N:0:0\nACGN\n+\n!#~I\n";
    private static final String TWO = "@record1 2:N:0:0\nTT\n+record1\nII\n";

    @BeforeEach void setup() throws IOException {
        dir = Files.createDirectory(root.resolve("converted"));
        inventory = root.resolve("inventory.tsv");
    }

    private Path gzip(String name, String text) throws IOException {
        Path file = dir.resolve(name);
        Files.createDirectories(file.getParent());
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(file, StandardOpenOption.APPEND,
                StandardOpenOption.CREATE))) {
            gzip.write(text.getBytes(StandardCharsets.UTF_8));
        }
        return file;
    }

    private void rejected(boolean bam, int bases) {
        assertThrows(IOException.class, () -> AtlasFastqFiles.audit(dir, bam, bases, inventory));
        assertFalse(Files.exists(inventory));
    }

    @Test void sraReadsThroughEveryMemberAndRecordsOnlyFileAggregates() throws IOException {
        Path first = gzip("run_1.fastq.gz", ONE);
        gzip("run_1.fastq.gz", ONE.replace("record1", "record2"));
        Path second = gzip("run_2.fastq.gz", TWO + "@record2\nACG\n+\n!II\n");
        assertEquals(2, AtlasFastqFiles.audit(dir, false, 4, inventory));
        assertEquals("file\tread\trecords\tmin_length\tmax_length\tsha256\n"
                + "run_1.fastq.gz\tR1\t2\t4\t4\t" + FollowupSupport.hash(first) + "\n"
                + "run_2.fastq.gz\tR2\t2\t2\t3\t" + FollowupSupport.hash(second) + "\n", Files.readString(inventory));
    }

    @Test void bamChecksAllChunksAndCountsOnlyPairs() throws IOException {
        for (String id : new String[]{"001_R1_001", "001_R1_002", "002_R1_001"}) {
            String name = "Atlas/bamtofastq_S1_L" + id + ".fastq.gz";
            boolean empty = id.endsWith("_002");
            gzip(name, empty ? "" : ONE);
            gzip(name.replace("R1", "R2"), empty ? "" : TWO);
            gzip(name.replace("R1", "I1"), empty ? "" : "@record1 3:N:0:0\nG\n+\nI\n");
        }
        assertEquals(2, AtlasFastqFiles.audit(dir, true, 4, inventory));
        var lines = Files.readAllLines(inventory);
        assertEquals(10, lines.size());
        assertTrue(lines.stream().anyMatch(l -> l.startsWith("Atlas/bamtofastq_S1_L001_I1_002.fastq.gz\tI1\t0\t0\t0\t")));
    }

    @Test void indexIsOptionalButWhenPresentMustAgree() throws IOException {
        String base = "sample/bamtofastq_S1_L001_R1_001.fastq.gz";
        gzip(base, ONE);
        gzip(base.replace("R1", "R2"), TWO);
        assertEquals(1, AtlasFastqFiles.audit(dir, true, 0, root.resolve("before-index.tsv")));
        gzip(base.replace("R1", "I1"), TWO.replace("record1", "record2"));
        rejected(true, 0);
    }

    @Test void emptyDirectoryAndEmptyPairAreDistinctInInventory() throws IOException {
        Path empty = root.resolve("empty.tsv");
        assertEquals(0, AtlasFastqFiles.audit(dir, true, 0, empty));
        assertEquals(1, Files.readAllLines(empty).size());
        gzip("a_1.fastq.gz", "");
        gzip("a_2.fastq.gz", "");
        assertEquals(0, AtlasFastqFiles.audit(dir, false, 0, inventory));
        assertEquals(3, Files.readAllLines(inventory).size());
    }

    @Test void singletonUnexpectedFilesAndMultipleSraRunsFail() throws IOException {
        gzip("a_1.fastq.gz", ONE);
        rejected(false, 0);
        gzip("a_2.fastq.gz", TWO);
        gzip("b_1.fastq.gz", ONE);
        gzip("b_2.fastq.gz", TWO);
        rejected(false, 0);
    }

    @Test void rejectsAdditionalSraRead() throws IOException {
        gzip("a_1.fastq.gz", ONE);
        gzip("a_2.fastq.gz", TWO);
        gzip("a_3.fastq.gz", ONE);
        rejected(false, 0);
    }

    @Test void widthAndIdentityAreCheckedPastFirstPair() throws IOException {
        gzip("a_1.fastq.gz", ONE + TWO.replace("record1", "record2"));
        gzip("a_2.fastq.gz", TWO + TWO.replace("record1", "record2"));
        rejected(false, 4);
        assertEquals(2, AtlasFastqFiles.audit(dir, false, 0, root.resolve("variable-width.tsv")));
        gzip("a_1.fastq.gz", ONE.replace("record1", "record3"));
        rejected(false, 0);
        gzip("a_2.fastq.gz", TWO.replace("record1", "record4"));
        rejected(false, 0);
    }

    @ParameterizedTest
    @ValueSource(strings = {"@record1\nAC\n+\n!\n", "@record1\nAC\n+\n", "@record1\nAC\n+\n!!",
            "@record1\nAT\n+other\n!!\n", "@record1\nXX\n+\n!!\n", "@record1\nAT\n+\n! \n",
            "record1\nAT\n+\n!!\n", "@record1\nAT\n*\n!!\n"})
    void malformedSecondRecordLeavesNoInventory(String bad) throws IOException {
        gzip("a_1.fastq.gz", ONE + ONE);
        gzip("a_2.fastq.gz", TWO + bad);
        rejected(false, 0);
    }

    @Test void truncatedGzipMemberIsDetected() throws IOException {
        gzip("a_1.fastq.gz", ONE);
        Path file = gzip("a_2.fastq.gz", TWO);
        byte[] bytes = Files.readAllBytes(file);
        Files.write(file, Arrays.copyOf(bytes, bytes.length - 1));
        rejected(false, 0);
    }

    @Test void plainTextNamedAsGzipIsRejected() throws IOException {
        gzip("a_1.fastq.gz", ONE);
        Files.writeString(dir.resolve("a_2.fastq.gz"), TWO);
        rejected(false, 0);
    }

    @Test void existingInventoryIsNeverReplaced() throws IOException {
        Files.writeString(inventory, "preserve");
        assertThrows(IOException.class, () -> AtlasFastqFiles.audit(dir, false, 0, inventory));
        assertEquals("preserve", Files.readString(inventory));
    }
}
