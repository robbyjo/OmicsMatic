/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import java.nio.charset.StandardCharsets;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CausalWeightsTest {
    @TempDir Path dir;
    final Map<String,Path> files = new HashMap<>();
    final Map<String,Long> counts = new HashMap<>();
    static final String BANNER = "%%MatrixMarket matrix coordinate real general\n% genes by cells\n";

    @BeforeEach void setup() throws IOException {
        files.put("genes",Files.writeString(dir.resolve("genes"),"node\nA\nB\nC\nD\n"));
        files.put("cells",Files.writeString(dir.resolve("cells.csv"),"cell,cell_type\na,Monocyte\nb,B\nc,Monocyte\n"));
        files.put("expression",Files.writeString(dir.resolve("x.mtx"),BANNER
                + "4 3 5\n1 1 1\n1 2 1\n2 1 0\n2 3 1\n3 2 1\n"));
    }
    Map<String,Double> read() throws IOException {
        return CausalWeights.read(files,null,true,counts,new ArrayList<>());
    }

    @Test void weightsUseStoredEntriesIncludingZeros() throws IOException {
        assertEquals(Map.of("A",.5,"B",1.0,"C",0.0,"D",0.0),read());
        assertEquals(2,counts.get("target_cells"));
        assertEquals(1,counts.get("selected_explicit_zeros"));
        assertEquals(5,counts.get("stored_entries"));
    }
    @Test void compressedIntegerMatrixAndCustomTarget() throws IOException {
        var zipped = dir.resolve("file.mtx.gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(zipped))) {
            stream.write((BANNER.replace("real","integer") + "4 3 1\n3 2 7\n").getBytes(StandardCharsets.UTF_8));
        }
        files.put("expression",zipped);
        assertEquals(Map.of("A",0.0,"B",0.0,"C",1.0,"D",0.0),
                CausalWeights.read(files,"B",false,counts,new ArrayList<>()));
    }
    @Test void rejectWrongDimensionsAndBounds() throws IOException {
        for (String body : List.of("3 4 0\n","4 3 1\n0 1 1\n","4 3 1\n1 4 0\n","4 3 2\n1 1 7\n",
                "4 3 0\n1 1 1\n","4 3 1\n1 1 NaN\n","4 3 3\n1 1 1\n1 1 1\n1 3 1\n")) {
            Files.writeString(files.get("expression"),BANNER+body);
            assertThrows(IOException.class,this::read,body);
        }
    }
    @Test void rejectWrongCellType() {
        assertThrows(IOException.class,() -> CausalWeights.read(files,"B",true,counts,new ArrayList<>()));
        assertThrows(IOException.class,() -> CausalWeights.read(files,"missing",false,counts,new ArrayList<>()));
        assertThrows(IOException.class,() -> CausalWeights.read(files,null,false,counts,new ArrayList<>()));
    }
    @Test void rejectDuplicateCells() throws IOException {
        Files.writeString(files.get("cells"),"cell,cell_type\na,Monocyte\nb,B\na,Monocyte\n");
        assertThrows(IOException.class,this::read);
    }
    @Test void rejectDuplicateGenes() throws IOException {
        Files.writeString(files.get("genes"),"node\nA\nA\nC\nD\n");
        assertThrows(IOException.class,this::read);
    }
    @Test void weightsCannotBeMixedOrDuplicated() throws IOException {
        Path p = Files.writeString(dir.resolve("w"),"node\tweight\nX\t0.1\nX\t1\n");
        files.put("weights",p);
        assertThrows(IOException.class,this::read);
        files.clear();
        files.put("weights",p);
        assertThrows(IOException.class,this::read);
        Files.writeString(p,"node\tweight\nX\t1.1\n");
        assertThrows(IOException.class,this::read);
    }
    @Test void allThreeFilesRequired() {
        files.remove("cells");
        assertThrows(IOException.class,this::read);
    }
}
