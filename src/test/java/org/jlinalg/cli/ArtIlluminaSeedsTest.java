/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class ArtIlluminaSeedsTest {
    @TempDir Path dir;
    private static final String FIRST = "NA21309.1\t0C839B3D";
    private static final String TABLE = table();

    // Synthetic sample order and seed values. Exercises parsing without shipping the study table.
    private static String table() {
        var out = new StringBuilder("haplotype\tseed\n");
        for (int i = 0; i < 44; i++) {
            String id = i == 0 ? "NA21309" : String.format(Locale.ROOT, "HG%05d", i);
            for (int hap = 1; hap <= 2; hap++) {
                String[] seeds = {"0C839B3D", "01F1E920", "3FFFFFFF", "00000004", "00000005",
                        "00000006", "00000007", "00000008", "00000009", "0000000A",
                        "0000000B", "0000000C", "0000000D", "0000000E", "0000000F"};
                for (String hex : seeds) out.append(id).append('.').append(hap).append('\t').append(hex).append('\n');
            }
        }
        return out.toString();
    }

    private static List<ArtIlluminaSeeds.Run> parse(String text, String sample) throws IOException {
        return ArtIlluminaSeeds.parse(text.getBytes(StandardCharsets.UTF_8), sample);
    }

    @Test void preservesInputOrderAndConvertsEachHexValue() throws Exception {
        var runs = parse(TABLE, null);
        assertEquals(1320, runs.size());
        assertEquals(new ArtIlluminaSeeds.Run("NA21309", 1, 1, "0C839B3D", 209951549), runs.get(0));
        assertEquals(new ArtIlluminaSeeds.Run("NA21309", 1, 2, "01F1E920", 32631072), runs.get(1));
        assertEquals(1073741823, runs.get(2).seed());
        assertEquals(new ArtIlluminaSeeds.Run("NA21309", 1, 15, "0000000F", 15), runs.get(14));
        assertEquals(new ArtIlluminaSeeds.Run("NA21309", 2, 1, "0C839B3D", 209951549), runs.get(15));
        assertEquals(new ArtIlluminaSeeds.Run("HG00001", 1, 1, "0C839B3D", 209951549), runs.get(30));
        assertEquals(new ArtIlluminaSeeds.Run("HG00043", 2, 15, "0000000F", 15), runs.get(1319));
    }

    @Test void selectedSampleRetainsRepeatedSeedsAcrossHaplotypes() throws Exception {
        var selected = parse(TABLE, "HG00001");
        assertEquals(parse(TABLE, null).subList(30, 60), selected);
        assertEquals(30, selected.size());
        for (int i = 0; i < 15; i++) {
            assertEquals(selected.get(i).seed(), selected.get(i + 15).seed());
            assertEquals(i + 1, selected.get(i + 15).replicate());
        }
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "hg00001", "HG00001.1", "HG00001 ", "NA00012"})
    void rejectsUnknownSample(String sample) {
        assertThrows(IOException.class, () -> parse(TABLE, sample));
    }

    @ParameterizedTest
    @ValueSource(strings = {"NA21309.1\t0c839b3d", "NA21309.1\t0C83XB3D", "NA21309.1\t40000000",
            "NA21309.1\tC839B3D", "NA21309.1\t+1234567", "NA21309.1\t0C839B3D\t1", "NA21309.1 0C839B3D",
            "NA21309.0\t0C839B3D", "NA21309.2\t0C839B3D", "NA21309.3\t0C839B3D", "NA21309x1\t0C839B3D",
            "XX21309.1\t0C839B3D", "NA1234.1\t0C839B3D", "NA21309.1\t0C839B3D\r"})
    void rejectsMalformedRows(String row) {
        assertThrows(IOException.class, () -> parse(TABLE.replace(FIRST, row), null));
    }

    @Test void validatesUnselectedSamplesAndBothHaplotypes() {
        String dup = TABLE.replace("HG00043.2\t0000000F", "HG00043.2\t0000000E");
        assertThrows(IOException.class, () -> parse(dup, "NA21309"));
        assertThrows(IOException.class, () -> parse(TABLE.replace("HG00043", "HG00042"), "NA21309"));
        assertThrows(IOException.class, () -> parse(TABLE.replace("HG00043.2", "HG00044.2"), "NA21309"));
        assertThrows(IOException.class, () -> parse(TABLE.replace("HG00043.1", "HG00043.2"), "NA21309"));
    }

    @Test void requiresTheOriginalHeaderEndingsAndRowCount() {
        for (String changed : List.of(TABLE.replace("haplotype", "Haplotype"), TABLE.replace("\n", "\r\n"),
                TABLE.stripTrailing(), TABLE + "\n", TABLE.substring(0, TABLE.length() - 19), TABLE + FIRST + "\n"))
            assertThrows(IOException.class, () -> parse(changed, null));
    }

    private static byte[] gzip() throws IOException {
        var bytes = new ByteArrayOutputStream();
        try (var gz = new GZIPOutputStream(bytes)) {
            gz.write(TABLE.getBytes(StandardCharsets.US_ASCII));
        }
        return bytes.toByteArray();
    }

    @Test void rejectsWellFormedButUnpublishedBytesInBothEncodings() throws Exception {
        assertEquals(25095, TABLE.length());
        assertEquals(1320, parse(TABLE, null).size());
        for (byte[] bytes : List.of(TABLE.getBytes(StandardCharsets.US_ASCII), gzip())) {
            Path file = Files.write(dir.resolve("seeds"), bytes);
            IOException e = assertThrows(IOException.class, () -> ArtIlluminaSeeds.read(file, "NA21309"));
            assertTrue(e.getMessage().contains("checksum mismatch"));
        }
    }

    @Test void rejectsCorruptGzipTrailerAndTrailingGarbageBeforeDigestCheck() throws Exception {
        byte[] data = gzip();
        byte[] mutated = data.clone();
        mutated[mutated.length - 8] ^= 1;
        for (byte[] bytes : List.of(mutated, Arrays.copyOf(data, data.length - 1), Arrays.copyOf(data, data.length + 1))) {
            Path file = Files.write(dir.resolve("seeds"), bytes);
            IOException e = assertThrows(IOException.class, () -> ArtIlluminaSeeds.read(file, null));
            assertFalse(e.getMessage().contains("checksum mismatch"));
        }
    }

    @Test void rejectsMissingAndOversizedInputs() throws Exception {
        Path file = dir.resolve("seeds");
        assertThrows(IOException.class, () -> ArtIlluminaSeeds.read(file, null));
        assertThrows(IOException.class, () -> ArtIlluminaSeeds.read(dir, null));
        Files.writeString(file, TABLE + FIRST);
        assertThrows(IOException.class, () -> ArtIlluminaSeeds.read(file, null));
    }
}
