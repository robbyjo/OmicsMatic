/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BcfStudyCliTest {
    @TempDir Path root;
    @Test void rohDistinguishesNoSitesFromZeroRegionsAndUsesStrictLength() throws Exception {
        Path raw=Files.writeString(root.resolve("hmm"),"ST\tA\t1\t10\t1\t20\nST\tB\t1\t12\t0\t30\n"+
            "RG\tA\t1\t1\t1000000\t1000000\t2\t40\nRG\tA\t2\t1\t1000001\t1000001\t2\t20\n");
        var warnings=BcfStudyTables.roh(raw,root,List.of("A","B","C"),1000000,20,null);
        var counts=Files.readAllLines(root.resolve("roh-summary.tsv"));
        assertEquals("A\t1\t1\t1000001\tNA",counts.get(1));
        assertEquals("B\t1\t0\t0\tNA",counts.get(2));
        assertEquals("C\t0\tNA\tNA\tNA",counts.get(3));
        assertEquals(1,warnings.size());
    }
    @Test void absentManeAtOneVariantDoesNotEnableCanonicalFallback() throws Exception {
        Path map=Files.writeString(root.resolve("map"),"gene\ttranscript\tpriority\nG\tT1\tMANE_SELECT\nG\tT2\tGENCODE_CANONICAL\nH\tT3\tGENCODE_CANONICAL\n");
        Path rows=Files.writeString(root.resolve("rows"),"1\t10\tA\tC\tC\tG\tT2\tprotein_coding\tmissense_variant\n"+
            "1\t20\tA\tC\tC\tH\tT3\tprotein_coding\tmissense_variant\n");
        Path out=root.resolve("out.tsv");
        assertEquals(1,BcfStudyTables.transcripts(rows,map,out));
        assertTrue(Files.readString(out).contains("T3"));assertFalse(Files.readString(out).contains("T2"));
    }
    @Test void reverseComplementsAmbiguityCodesAcrossFastaLines() throws Exception {
        Path ref=Files.writeString(root.resolve("forward"),">1:1-15\nACGTRYSW\nKMBDHVN\n");
        Path out=root.resolve("reverse");BcfStudyTables.reverseRegion(ref,out);
        assertEquals(List.of(">1:1-15 strand=-","NBDHVKMWSRYACGT"),Files.readAllLines(out));
    }
    @Test void missingOriginalBinarySkipsWithAction() throws Exception {
        Path out=root.resolve("attempt");
        assertEquals(3,BcfStudyCli.run(new String[]{"--method","roh","--executable",root.resolve("absent").toString(),
            "--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Install the selected BCFtools release"));
    }
}
