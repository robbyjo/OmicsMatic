/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class ChipZwartPeaksTest {
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();
    private static final String HEADER = "file\trows\tsum_bp\tunion_bp\tlogq_gt_2\tlogq_gt_3\tlogq_eq_2"
            + "\tlogq_eq_3\tlogq_unknown\tsummit_unknown\tsummit_out_of_bounds\trepeated_names\tscore_gt_1000\n";
    private static final String PEAK = "chr1\t845697\t845957\tpeak_1\t123\t.\t7.37681\t15.3349\t12.3495\t148";

    private Map<String,Long> run() throws IOException {
        return ChipZwartPeaks.run(dir, dir, warnings);
    }

    private String report() throws IOException {
        return Files.readString(dir.resolve("peaks.tsv"));
    }

    private void gzip(String file, String body) throws IOException {
        try (var stream = new GZIPOutputStream(Files.newOutputStream(dir.resolve(file)))) {
            stream.write(body.getBytes(StandardCharsets.UTF_8));
        }
    }

    private void noResult() throws IOException {
        assertFalse(Files.exists(dir.resolve("peaks.tsv")));
        try (var files = Files.list(dir)) {
            assertFalse(files.anyMatch(p -> p.getFileName().toString().startsWith(".peaks-")));
        }
    }

    @Test void filesAreSortedAndWidthsAreUnionedPerExactContigPerFile() throws IOException {
        Files.writeString(dir.resolve("z.narrowPeak"), "\uFEFFtrack type=narrowPeak\r\n"
                + "browser position chr1:1-50\r\n# Comment\r\n"
                + "chr1\t50\t60\t.\t1\t-\t1\t-1\t-1\t-1\r\n"
                + "chr1\t10\t20\ta\t1000\t+\t3\t10\t3\t9\r\n"
                + "chr1\t11\t15\tb\t1001\t-\t5\t10\t2\t0\r\n"
                + "chr1\t0\t14\tc\t5\t.\t1\t4\t2.9\t13\r\n"
                + "chr1\t20\t25\t.\t5\t.\t1\t4\t3.5\t2\r\n"
                + "1\t5\t15\t.\t10\t.\t1\t4\t2.01\t0\r\n"
                + "GL000225.1\t10\t12\tn\t20\t-\t1\t3\t1.9\t1");
        gzip("a Rep.narrowPeak.gz", "chr1\t1\t5\ta\t0\t+\t3\t10\t5\t2\n");
        Files.writeString(dir.resolve("counts.tsv"), "ignore");
        Files.writeString(dir.resolve("another.broadPeak"), "ignore");
        Files.writeString(Files.createDirectory(dir.resolve("nested")).resolve("ignored.narrowPeak"), "ignore");
        var totals = run();
        assertEquals(HEADER + "a Rep.narrowPeak.gz\t1\t4\t4\t1\t1\t0\t0\t0\t0\t0\t0\t0\n"
                + "z.narrowPeak\t7\t55\t47\t4\t1\t1\t1\t1\t1\t0\t0\t1\n", report());
        assertEquals(List.of(2L,8L,59L,51L,5L,2L,1L,1L,1L,1L,0L,0L,1L), List.copyOf(totals.values()));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("0.01") && w.contains("0.001")));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("without clipping")));
    }

    @Test void countRepeatedNamesAndInheritedOffsetsWithoutDeduplication() throws IOException {
        gzip("split.narrowPeak.gz", "chr1\t90\t105\tshared\t29671\t.\t145\t2972.45\t2967.18\t15\n"
                + "chr1\t119\t160\tshared\t29671\t.\t145\t2972.45\t2967.18\t15\n"
                + "chr1\t119\t160\tshared\t29671\t.\t145\t2972.45\t2967.18\t15\n"
                + "chr1\t20\t25\t.\t0\t.\t0\t-1.0\t-1.0\t-1\n");
        var totals = run();
        assertEquals(HEADER + "split.narrowPeak.gz\t4\t102\t61\t3\t3\t0\t0\t1\t1\t1\t2\t3\n", report());
        assertEquals(2L, totals.get("repeated_names"));
        assertEquals(1L, totals.get("summit_out_of_bounds"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("post-blacklist") && w.contains("inherited")));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("outside")));
    }

    @Test void decimalComparisonsRespectBothStrictBoundaries() throws IOException {
        String[] q = {"1.9999999999999999999999999","2.0","2.000000000000000000000001",
                "2.9999999999999999999999999","30E-1","3.00000000000000000000001","-1","1E-5000"};
        var text = new StringBuilder();
        for (String v : q) text.append("MT\t0\t1\t.\t10\t.\t.3\t5E1\t").append(v).append("\t0\n");
        Files.writeString(dir.resolve("threshold.narrowPeak"), text);
        var totals = run();
        assertEquals(HEADER + "threshold.narrowPeak\t8\t8\t1\t4\t1\t1\t1\t1\t0\t0\t0\t0\n", report());
        assertEquals("files\t" + HEADER.substring(5).strip(), String.join("\t", totals.keySet()));
    }

    @Test void zeroPeakFileIsRepresentedAndWarned() throws IOException {
        gzip("blank.narrowPeak.gz", "");
        assertEquals(0L, run().get("rows"));
        assertTrue(report().startsWith(HEADER + "blank.narrowPeak.gz\t0\t0\t0\t"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("No peaks in blank.narrowPeak.gz")));
    }

    @ParameterizedTest
    @ValueSource(strings={"0:", "0:chr 1", "1:-1", "1:845957", "1:7.0", "2:1",
            "2:9223372036854775808", "3:", "3: ", "4:-1", "4:3.5", "5:1", "5:",
            "6:-1", "6:NaN", "7:-0.1", "7:Infinity", "8:-2", "8:NaN", "8:.", "8:3x", "9:-2", "9:1.5"})
    void rejectsMalformedFieldsWithFileAndLine(String edit) throws IOException {
        String[] fields = PEAK.split("\t");
        String[] change = edit.split(":", -1);
        fields[Integer.parseInt(change[0])] = change[1];
        Files.writeString(dir.resolve("b.narrowPeak"), PEAK + "\n" + String.join("\t", fields));
        Files.writeString(dir.resolve("a.narrowPeak"), PEAK);
        IOException err = assertThrows(IOException.class, this::run);
        assertTrue(err.getMessage().contains("b.narrowPeak at line 2"), err.getMessage());
        noResult();
    }

    @Test void rejectsWrongWidth() throws IOException {
        for (String text : List.of(PEAK + "\t", PEAK.substring(0, PEAK.lastIndexOf('\t')))) {
            Files.writeString(dir.resolve("bad.narrowPeak"), text);
            assertTrue(assertThrows(IOException.class, this::run).getMessage().contains("10 tab"));
            noResult();
        }
    }

    @Test void truncatedGzipFailsWithoutPublishingPartialOutput() throws IOException {
        gzip("z.narrowPeak.gz", PEAK);
        Path path = dir.resolve("z.narrowPeak.gz");
        byte[] bytes = Files.readAllBytes(path);
        Files.write(path, Arrays.copyOf(bytes, bytes.length - 4));
        assertThrows(IOException.class, this::run);
        noResult();
    }

    @Test void widthUsesLongAndRejectsOverflow() throws IOException {
        String huge = "chr1\t0\t9223372036854775807\t.\t1\t.\t1\t5\t4\t0\n";
        Files.writeString(dir.resolve("a.narrowPeak"), huge);
        Files.writeString(dir.resolve("b.narrowPeak"), PEAK);
        assertThrows(IOException.class, this::run);
        noResult();
        Files.writeString(dir.resolve("a.narrowPeak"), huge + PEAK);
        assertThrows(IOException.class, this::run);
        noResult();
        Files.writeString(dir.resolve("a.narrowPeak"), "chr2\t0\t4000000000\t.\t1\t.\t1\t5\t4\t0\n");
        assertEquals(4000000260L, run().get("union_bp"));
    }

    @Test void noCandidateFilesAndUnreadableCandidatesAreUnavailable() throws IOException {
        assertThrows(NoSuchFileException.class, this::run);
        Files.createDirectory(dir.resolve("missing.narrowPeak"));
        assertThrows(NoSuchFileException.class, this::run);
        noResult();
    }

    @Test void preservesPriorOutput() throws IOException {
        Files.writeString(dir.resolve("existing.narrowPeak"), PEAK);
        Files.writeString(dir.resolve("peaks.tsv"), "previous");
        assertThrows(FileAlreadyExistsException.class, this::run);
        assertEquals("previous", report());
    }
}
