/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Set;
import org.jlinalg.gwas.GctbSparseLd;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GctbSparseLdTest {
    @TempDir Path dir;
    private GctbSparseLd.Reference reference() throws IOException {
        Path info = dir.resolve("band.info");
        Files.writeString(info,"Chrom ID GenPos PhysPos A1 A2 A2Freq Index WindStart WindEnd WindSize WindWidth N SamplVar LDsum\n"
                + "22 a 0 10 A G .3 0 0 1 2 10 100 0 1\n22 b 0 20 C T .4 1 0 1 2 10 100 0 1\n");
        return GctbSparseLd.readInfo(info);
    }
    private byte[] values() {
        return ByteBuffer.allocate(32).order(ByteOrder.LITTLE_ENDIAN)
                .putInt(0).putInt(1).putFloat(1).putFloat(-.5f)
                .putInt(0).putInt(1).putFloat(-.5f).putFloat(1).array();
    }
    @Test void multipliesSignedSparseCorrelationsInReferenceOrder() throws Exception {
        var ref = reference();
        Path bin = Files.write(dir.resolve("band.bin"),values());
        assertArrayEquals(new double[]{0,3},GctbSparseLd.multiply(ref,bin,new double[]{2,4}));
        assertEquals(4,ref.entries());
    }
    @Test void rejectsBrokenLastIndexAndTruncatedFile() throws Exception {
        var ref = reference();
        byte[] raw = values();
        ByteBuffer.wrap(raw).order(ByteOrder.LITTLE_ENDIAN).putInt(20,0);
        Path bin = Files.write(dir.resolve("bad.bin"),raw);
        assertThrows(IOException.class,() -> GctbSparseLd.validate(ref,bin));
        Files.write(bin,new byte[31]);
        assertThrows(IOException.class,() -> GctbSparseLd.validate(ref,bin));
    }
    @Test void preservesOffChromosomeRowsAndRejectsAmbiguousMatchedIds() throws Exception {
        Path ma = dir.resolve("input.ma");
        String sample = "b C T .4 .01 .03 .2 100\n";
        Files.writeString(ma,"SNP A1 A2 freq b se p N\nout A G .5 .1 .2 .6 100\n"+sample);
        var match = GctbSparseAudit.readSummary(ma,Set.of("b"));
        assertEquals(2,match.rows());
        assertEquals(Set.of("b"),match.matched().keySet());
        Files.writeString(ma,sample,java.nio.file.StandardOpenOption.APPEND);
        assertThrows(IOException.class,() -> GctbSparseAudit.readSummary(ma,Set.of("b")));
    }
}
