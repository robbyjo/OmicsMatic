/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class PlinkBlockReportTest {
    @TempDir Path dir;
    private static final String BIM = "1 rs1 0 100 A G\n1 skipped 0 101 A C\n1 rs2 0 109 T C\n";
    private static final String HEADER = " CHR BP1 BP2 KB NSNPS SNPS\n";
    private static final String IDS = "* rs1 rs2\n";
    private static final String DET = "1 100 109 0.01 2 rs1|rs2\n";

    private void read(String bim, String ids, String det, Set<String> subset) throws IOException {
        Path map = Files.writeString(dir.resolve("map.bim"),bim);
        Files.writeString(dir.resolve("data.blocks"),ids);
        Files.writeString(dir.resolve("data.blocks.det"),det);
        PlinkBlockReport.read(dir.resolve("data"),map,subset,null,"1:100-109",dir,new HashMap<>(),new ArrayList<>());
    }

    @Test void inclusiveLengthAllowsInterveningFilteredMarkers() throws Exception {
        read(BIM,IDS,HEADER+DET,Set.of("rs1","rs2"));
        assertEquals("1\t1\t100\t109\t10\t2\trs1|rs2",Files.readAllLines(dir.resolve("blocks.tsv")).get(1));
        assertTrue(Files.readString(dir.resolve("region.tsv")).contains("CONTAINED"));
    }

    @Test void tiedPositionsAreValidForDifferentMarkers() throws Exception {
        read(BIM.replace("101","100").replace("109","100"),IDS,
                HEADER+"1 100 100 .001 2 rs1|rs2\n",null);
        assertTrue(Files.readString(dir.resolve("blocks.tsv")).contains("\t100\t100\t1\t2\t"));
    }

    @Test void roundedLongKilobasesUseOriginalPositions() throws Exception {
        read(BIM.replace("109","1234666"),IDS,HEADER+"1 100 1234666 1234.57 2 rs1|rs2\n",null);
        assertTrue(Files.readString(dir.resolve("blocks.tsv")).contains("\t1234567\t"));
        assertThrows(IOException.class,() -> read(BIM.replace("109","1234666"),IDS,
                HEADER+"1 100 1234666 1234.56 2 rs1|rs2\n",null));
    }

    @Test void rejectsMissingExtraReorderedOrDisagreeingRows() {
        for (String s : new String[]{"",IDS+IDS,"* rs2 rs1\n","rs1 rs2\n","* rs1 rs3\n"})
            assertThrows(IOException.class,() -> read(BIM,s,HEADER+DET,null));
        for (String s : new String[]{DET,HEADER,HEADER+DET+DET,HEADER+DET.replace(" 2 "," 3 "),
                HEADER+DET.replace("0.01","NaN"),HEADER+DET.replace("0.01","0.009"),
                HEADER+DET.replace("1 100","2 100"),HEADER+DET.replace("100 109","101 110")})
            assertThrows(IOException.class,() -> read(BIM,IDS,s,null));
    }

    @Test void rejectsAbsentUnselectedUnsortedAndReusedMarkers() {
        for (String s : new String[]{BIM.replace("rs1","rs3"),BIM.replace("101","110"),
                BIM+"1 rs1 0 200 G A\n",BIM+"1 x\n",BIM+"2 x 0 1 C A\n1 y 0 2 C T\n"})
            assertThrows(IOException.class,() -> read(s,IDS,HEADER+DET,null));
        assertThrows(IOException.class,() -> read(BIM,IDS,HEADER+DET,Set.of("rs1")));
        assertThrows(IOException.class,() -> read(BIM,IDS+IDS,HEADER+DET+DET,null));
    }

    @Test void zeroBlocksRequiresValidHeaderAndMap() throws Exception {
        read(BIM,"",HEADER,null);
        assertEquals(1,Files.readAllLines(dir.resolve("blocks.tsv")).size());
        assertThrows(IOException.class,() -> read(BIM,"","",null));
        assertThrows(IOException.class,() -> read("","",HEADER,null));
    }
}
