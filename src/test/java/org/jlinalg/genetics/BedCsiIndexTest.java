package org.jlinalg.genetics;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BedCsiIndexTest {
    @TempDir Path directory;

    private Path input(String records) throws IOException {
        Path path = Files.createTempFile(directory, "coverage-", ".bed.gz");
        try (var out = new BlockCompressedOutputStream(path.toFile())) {
            out.write(records.getBytes(StandardCharsets.UTF_8));
        }
        return path;
    }

    private ByteBuffer indexData(String records) throws IOException {
        Path bed = input(records);
        Path index = Path.of(bed + ".csi");
        BedCsiIndex.create(bed, index);
        try (var in = new GZIPInputStream(Files.newInputStream(index))) {
            return ByteBuffer.wrap(in.readAllBytes()).order(ByteOrder.LITTLE_ENDIAN);
        }
    }

    @Test void identifiesZeroBasedBedAndIndexesBothContigs() throws Exception {
        var b = indexData("#chrom\tstart\tend\nchr2\t0\t1\t0\nchr2\t16384\t16390\t1\nchr2\t16384\t16384\t0\nchr1\t16383\t32769\t1\n");
        byte[] magic = new byte[4];
        b.get(magic);
        assertArrayEquals(new byte[]{'C','S','I',1}, magic);
        assertEquals(14, b.getInt());
        assertEquals(5, b.getInt());
        assertEquals(38, b.getInt());
        assertEquals(0x10000, b.getInt());
        assertEquals(1, b.getInt());
        assertEquals(2, b.getInt());
        assertEquals(3, b.getInt());
        assertEquals('#', b.getInt());
        assertEquals(0, b.getInt());
        byte[] names = new byte[b.getInt()];
        b.get(names);
        assertArrayEquals("chr2\0chr1\0".getBytes(StandardCharsets.US_ASCII), names);
        assertEquals(2, b.getInt());
    }

    @Test void emptyAndHeaderOnlyTracksHaveZeroNamesAndReferences() throws Exception {
        for (String text : new String[]{"", "#chrom\tstart\tend\n"}) {
            var b = indexData(text);
            int auxiliaryLength = b.getInt(12);
            b.position(16 + auxiliaryLength);
            assertEquals(0, b.getInt());
            assertEquals(0, b.getLong());
            assertFalse(b.hasRemaining());
        }
    }

    @Test void rejectsInvalidCoordinatesAndDisjointContigsWithoutCreatingIndex() throws Exception {
        for (String text : new String[]{"chr1\t1\t0", "chr1\t0\t536870913",
                "chr1\t9\t10\nchr1\t8\t11", "chr1\t0\t1\nchr2\t0\t1\nchr1\t1\t2"}) {
            Path bed = input(text + "\n");
            Path index = Path.of(bed + ".csi");
            assertThrows(IOException.class, () -> BedCsiIndex.create(bed, index));
            assertFalse(Files.exists(index));
        }
    }

    @Test void existingIndexIsPreserved() throws Exception {
        Path bed = input("chr1\t0\t1\n");
        Path index = Path.of(bed + ".csi");
        Files.writeString(index, "prior");
        assertThrows(IOException.class, () -> BedCsiIndex.create(bed, index));
        assertEquals("prior", Files.readString(index));
    }
}
