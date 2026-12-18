/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class SplitPipeMatrixTest {
    @TempDir Path dir;

    private static final String INTEGER="%%MatrixMarket matrix coordinate integer general\n%\n";
    private static final String REAL="%%MatrixMarket matrix coordinate real general\n";
    private static final String DATA=INTEGER+"% cells x genes\n4 3 5\n4 3 7\n2 1 5\n1 2 8\n4 1 6\n2 3 4\n";

    @Test void transposesInterleavedRowsAndPreservesFullInputMetrics() throws IOException {
        Path src=Files.writeString(dir.resolve("DGE.mtx"),DATA);
        Path dest=dir.resolve("matrix.mtx");
        var metrics=SplitPipeMatrix.convert(src,dest,new boolean[]{true,false,true,true},3);
        assertEquals(INTEGER+"3 3 3\n3 3 7\n2 1 8\n1 3 6\n",Files.readString(dest));
        assertArrayEquals(new long[]{8,9,0,13},metrics.molecules());
        assertArrayEquals(new int[]{1,2,0,2},metrics.detected());
        assertArrayEquals(new long[]{11,8,11},metrics.geneTotals());
        assertArrayEquals(new int[]{2,1,2},metrics.cellsPerGene());
        assertEquals(5,metrics.entries());
        assertEquals(3,metrics.retainedEntries());
    }

    @Test void retainsExplicitZerosWithoutCountingThemAsDetected() throws IOException {
        Path src=Files.writeString(dir.resolve("DGE.mtx"),INTEGER+"3 3 5\n"
                +"3 3 0\n2 2 0\n3 1 4\n1 2 0\n2 3 9\n");
        Path dest=dir.resolve("matrix.mtx");
        var metrics=SplitPipeMatrix.convert(src,dest,new boolean[]{true,false,true},3);
        assertEquals(INTEGER+"3 2 3\n3 2 0\n1 2 4\n2 1 0\n",Files.readString(dest));
        assertEquals(5,metrics.entries());
        assertEquals(3,metrics.retainedEntries());
        assertArrayEquals(new long[]{0,9,4},metrics.molecules());
        assertArrayEquals(new int[]{0,1,1},metrics.detected());
        assertArrayEquals(new long[]{4,0,9},metrics.geneTotals());
        assertArrayEquals(new int[]{1,0,1},metrics.cellsPerGene());
    }

    @Test void preservesAdjacentAndInterleavedAllZeroRepeats() throws IOException {
        Path src=Files.writeString(dir.resolve("DGE.mtx"),INTEGER+"2 2 6\n"
                +"1 2 0\n1 1 5\n2 2 0\n1 2 0\n2 2 0\n2 2 0\n");
        Path dest=dir.resolve("matrix.mtx");
        var metrics=SplitPipeMatrix.convert(src,dest,null,2);
        assertEquals(INTEGER+"2 2 6\n2 1 0\n1 1 5\n2 2 0\n2 1 0\n2 2 0\n2 2 0\n",Files.readString(dest));
        assertEquals(6,metrics.entries());
        assertEquals(6,metrics.retainedEntries());
        assertArrayEquals(new long[]{5,0},metrics.molecules());
        assertArrayEquals(new int[]{1,0},metrics.detected());
        assertArrayEquals(new long[]{5,0},metrics.geneTotals());
        assertArrayEquals(new int[]{1,0},metrics.cellsPerGene());
    }

    @Test void zeroRetainedCellsStillProduceDimensionsAndSummaries() throws IOException {
        Path src=Files.writeString(dir.resolve("DGE.mtx"),DATA);
        Path dest=dir.resolve("matrix.mtx");
        var metrics=SplitPipeMatrix.convert(src,dest,new boolean[4],3);
        assertEquals(INTEGER+"3 0 0\n",Files.readString(dest));
        assertEquals(0,metrics.retainedEntries());
        assertEquals(5,metrics.entries());
        assertArrayEquals(new long[]{11,8,11},metrics.geneTotals());
    }

    @Test void emptyInputKeepsAllOriginalColumns() throws IOException {
        Path src=Files.writeString(dir.resolve("DGE.mtx"),INTEGER+"2 3 0\n");
        Path dest=dir.resolve("matrix.mtx");
        var metrics=SplitPipeMatrix.convert(src,dest,null,3);
        assertEquals(INTEGER+"3 2 0\n",Files.readString(dest));
        assertArrayEquals(new int[2],metrics.detected());
        assertArrayEquals(new long[3],metrics.geneTotals());
    }

    @Test void readsGzipAndConvertsRealValuesWithoutRounding() throws IOException {
        Path src=dir.resolve("DGE.mtx.gz"),dest=dir.resolve("matrix.mtx");
        try (var out=new GZIPOutputStream(Files.newOutputStream(src))) {
            out.write((REAL+"2\t3 2\r\n1 3 9007199254740993.0\n2 1 1.9e1").getBytes(StandardCharsets.US_ASCII));
        }
        var metrics=SplitPipeMatrix.convert(src,dest,null,3);
        assertEquals(INTEGER+"3 2 2\n3 1 9007199254740993\n1 2 19\n",Files.readString(dest));
        assertArrayEquals(new long[]{9007199254740993L,19},metrics.molecules());
    }

    @ParameterizedTest
    @ValueSource(strings={
            "", "%%MatrixMarket matrix coordinate integer symmetric\n2 3 0\n",
            "%%MatrixMarket matrix array real general\n2 3 0\n",
            INTEGER+"2 3 7\n", INTEGER+"3 2 0\n", INTEGER+"1 3 0\n", INTEGER+"0 3 0\n",
            INTEGER+"2 3 1\n", INTEGER+"2 3 0\n1 1 3\n", INTEGER+"2 3 1\n1 2 5 6\n",
            INTEGER+"2 3 1\n1 2\n", INTEGER+"2 3 1\n2 3 -1\n",
            INTEGER+"2 3 1\n0 3 1\n", INTEGER+"2 3 1\n1 4 1\n", INTEGER+"2 3 1\n3 1 1\n",
            INTEGER+"2 3 1\n1 3 1.0\n", INTEGER+"2 3 1\n1 1 9223372036854775808\n",
            INTEGER+"2 3 2\n1 1 9223372036854775807\n1 2 1\n",
            INTEGER+"2 3 2\n1 1 9223372036854775807\n2 1 1\n",
            REAL+"2 3 1\n1 3 1.0000000000000000000001\n", REAL+"2 3 1\n1 2 NaN\n",
            REAL+"2 3 1\n1 2 -3.0\n", REAL+"2 3 1\n1 2 1e30\n",
            INTEGER+"2 3 2\n1 2 123\n1 2 456\n",
            INTEGER+"2 3 2\n1 2 0\n1 2 1\n",
            INTEGER+"2 3 2\n1 2 1\n1 2 0\n",
            INTEGER+"2 3 3\n1 2 0\n1 2 1\n1 2 0\n",
            INTEGER+"2 3 3\n2 3 0\n2 1 0\n2 3 7\n",
            INTEGER+"2 3 4\n2 3 1\n1 1 3\n2 1 2\n2 3 4\n"
    })
    void rejectsInvalidInputsEvenInDiscardedCellsAndRemovesPartialOutput(String text) throws IOException {
        Path src=Files.writeString(dir.resolve("DGE.mtx"),text);
        Path dest=dir.resolve("matrix.mtx");
        assertThrows(IOException.class,()->SplitPipeMatrix.convert(src,dest,new boolean[]{true,false},3));
        assertFalse(Files.exists(dest));
        assertEquals(text,Files.readString(src));
    }

    @Test void refusesToOverwriteExistingOutput() throws IOException {
        Path src=Files.writeString(dir.resolve("DGE.mtx"),DATA);
        Path dest=Files.writeString(dir.resolve("matrix.mtx"),"existing");
        assertThrows(FileAlreadyExistsException.class,()->SplitPipeMatrix.convert(src,dest,null,3));
        assertEquals("existing",Files.readString(dest));
    }
}
