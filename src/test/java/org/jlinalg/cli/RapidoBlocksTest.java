/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RapidoBlocksTest {
    @TempDir Path tmp;
    private final Map<String,Object> manifest = new HashMap<>();
    private static final String HEADER = "CHR\tSTART\tEND\n";

    private RapidoBlocks read(String text) throws IOException {
        Path file = Files.writeString(tmp.resolve("blocks.tsv"), text);
        return RapidoBlocks.read(Map.of("blocks",file.toString()),manifest);
    }

    @Test void usesGlobalFileOrderAndLiteralPrefix() throws IOException {
        var b = read(HEADER+"chr2\t30\t40\nchr1\t0\t10\nchr2\t10\t20\nchrX\t6\t6\n");
        assertEquals("1",b.find("2",30));
        assertEquals("1",b.find("2",40));
        assertEquals("2",b.find("1",1));
        assertEquals("2",b.find("1",10));
        assertEquals("3",b.find("2",10));
        assertEquals("3",b.find("2",20));
        assertEquals("4",b.find("X",6));
        assertNull(b.find("2",9));
        assertNull(b.find("2",21));
        assertNull(b.find("2",29));
        assertNull(b.find("2",41));
        assertNull(b.find("1",11));
        assertNull(b.find("3",1));
        assertNull(b.find("chr1",1));
        assertNull(b.find("01",1));
        assertNull(b.find("x",6));
        assertEquals(4L,manifest.get("block_rows"));
        assertEquals(3,manifest.get("block_chromosomes"));
        assertEquals(FollowupSupport.hash(tmp.resolve("blocks.tsv")),manifest.get("blocks_sha256"));
    }

    @Test void lastWinsAcrossNestedUnsortedAndDuplicateStarts() throws IOException {
        var b = read(HEADER+"chr1\t1\t100\nchr1\t20\t80\nchr1\t50\t70\n"
                +"chr1\t10\t55\nchr1\t10\t15\nchr1\t15\t15\n");
        assertEquals("1",b.find("1",9));
        assertEquals("5",b.find("1",10));
        assertEquals("6",b.find("1",15));
        assertEquals("4",b.find("1",16));
        assertEquals("4",b.find("1",55));
        assertEquals("3",b.find("1",56));
        assertEquals("2",b.find("1",71));
        assertEquals("1",b.find("1",81));
        assertNull(b.find("1",101));
    }

    @Test void endpointTiesAndCoordinateLimit() throws IOException {
        var b = read(HEADER+"chr1\t100\t200\nchr1\t1\t100\nchr1\t201\t2147483647\n"
                +"chr1\t100\t100\nchr1\t100\t100\nchr1\t2147483646\t2147483646\n");
        assertEquals("2",b.find("1",99));
        assertEquals("5",b.find("1",100));
        assertEquals("1",b.find("1",101));
        assertEquals("1",b.find("1",200));
        assertEquals("3",b.find("1",201));
        assertEquals("6",b.find("1",Integer.MAX_VALUE-1));
        assertEquals("3",b.find("1",Integer.MAX_VALUE));
    }

    @Test void matchesBruteForceOverlaysAcrossMultipleChromosomes() throws IOException {
        var expected = new String[5][1001];
        var file = new StringBuilder(HEADER);
        var random = new Random(39085);
        for (int i=1;i<=500;i++) {
            int chr=1+random.nextInt(4), start=1+random.nextInt(900), end=start+random.nextInt(90);
            file.append("chr").append(chr).append('\t').append(start).append('\t').append(end).append('\n');
            for (int bp=start;bp<=end;bp++) expected[chr][bp]=Integer.toString(i);
        }
        var b = read(file.toString());
        for (int chr=1;chr<=4;chr++)
            for (int bp=1;bp<=1000;bp++)
                assertEquals(expected[chr][bp],b.find(Integer.toString(chr),bp));
    }

    @Test void rejectsInvalidInputsWithoutAdmittingMetadata() {
        for (String bad : List.of("CHR\tSTART\tSTOP\nchr1\t2\t3\n",HEADER,
                HEADER+"1\t1\t2\n",HEADER+"Chr1\t1\t2\n",HEADER+"chr\t1\t2\n",
                HEADER+"chr1\t-1\t5\n",HEADER+"chr1\t4\t3\n",HEADER+"chr1\t2\tNA\n",
                HEADER+"chr1\t1.0\t3\n",HEADER+"chr1\t1\t2147483648\n",
                HEADER+"chr1\t1\t2\nchr2\t3\n")) {
            assertThrows(IOException.class,()->read(bad),bad);
            assertTrue(manifest.isEmpty());
        }
    }

    @Test void unavailableFileAndMissingOptionRemainDistinct() {
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->RapidoBlocks.read(
                Map.of("blocks",tmp.resolve("absent.tsv").toString()),manifest));
        assertThrows(IllegalArgumentException.class,()->RapidoBlocks.read(Map.of(),manifest));
    }
}
