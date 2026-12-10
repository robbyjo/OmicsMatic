/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SaintExpressTablesCliTest {
    @TempDir Path root;
    Path counts, design, preys;
    @BeforeEach void inputs() throws Exception {
        design = Files.writeString(root.resolve("design"),"run\tbait\trole\nT1\tBa\tT\nC1\tIg\tC\nT2\tBa\tT\n");
        preys = Files.writeString(root.resolve("preys"),"prey\tgene\nP1\t101\nP2\tBa\nP3\tBlank\n");
        counts = Files.writeString(root.resolve("counts"),"prey\tT2\tC1\tT1\nP1\t.\t2\t0\nP2\t5\t0\t3\n");
    }
    private int prepare(String dest, String... flags) {
        var args = new ArrayList<>(List.of("prepare","--design",design.toString(),"--preys",preys.toString(),
                "--counts",counts.toString(),"--out",root.resolve(dest).toString()));
        args.addAll(List.of(flags));
        return SaintExpressCli.run(args.toArray(String[]::new),System.out,System.err);
    }
    private int select(Path list, String dest, String... flags) {
        var args = new ArrayList<>(List.of("select","--list",list.toString(),"--out",root.resolve(dest).toString()));
        args.addAll(List.of(flags));
        return SaintExpressCli.run(args.toArray(String[]::new),System.out,System.err);
    }
    @Test void bindsRunIdsAndPreservesAbsentExplicitZeroAndNumericGene() throws Exception {
        assertEquals(0,prepare("dense"));
        assertEquals(List.of("T1\tBa\tT","C1\tIg\tC","T2\tBa\tT"),Files.readAllLines(root.resolve("dense/bait.txt")));
        assertEquals(List.of("P1\t0\t101","P2\t0\tBa","P3\t0\tBlank"),Files.readAllLines(root.resolve("dense/prey.txt")));
        assertEquals(List.of("C1\tIg\tP1\t2","T1\tBa\tP1\t0","T2\tBa\tP2\t5","C1\tIg\tP2\t0","T1\tBa\tP2\t3"),
                Files.readAllLines(root.resolve("dense/interactions.txt")));
        assertEquals(0,prepare("sparse","--zeros","omit"));
        assertEquals(List.of("C1\tIg\tP1\t2","T2\tBa\tP2\t5","T1\tBa\tP2\t3"),
                Files.readAllLines(root.resolve("sparse/interactions.txt")));
    }
    @Test void preservesTwoAndThreeColumnMetadata() throws Exception {
        Files.writeString(preys,"prey\tlength\nP2\t23\nP1\t15\n");
        assertEquals(0,prepare("length"));
        assertEquals(List.of("P2\t23","P1\t15"),Files.readAllLines(root.resolve("length/prey.txt")));
        Files.writeString(preys,"prey\tlength\tgene\nP1\t15\t123\nP2\t23\tBa\n");
        assertEquals(0,prepare("three"));
        assertEquals(List.of("P1\t15\t123","P2\t23\tBa"),Files.readAllLines(root.resolve("three/prey.txt")));
    }
    @Test void invalidAndMissingInputsGiveRecoveryWithoutPartialTables() throws Exception {
        Files.writeString(counts,"prey\tT2\tC1\tT1\nP1\t3\t2\t1\nP2\tNA\t0\t0\n");
        assertEquals(2,prepare("failed"));
        assertTrue(Files.readString(root.resolve("failed/WARNINGS.md")).contains("P2, run T2"));
        assertFalse(Files.exists(root.resolve("failed/interactions.txt")));
        Files.delete(counts);
        assertEquals(3,prepare("missing"));
        assertTrue(Files.readString(root.resolve("missing/WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(root.resolve("missing/prey.txt")));
    }
    @Test void rejectsDuplicateAxesAndNoControlDesign() throws Exception {
        Files.writeString(counts,"prey\tT1\tT1\tC1\nP1\t3\t1\t0\n");
        assertEquals(2,prepare("duplicate"));
        Files.writeString(counts,"prey\tT2\tC1\tT1\nP1\t32768\t0\t32768\n");
        assertEquals(2,prepare("overflowsum"));
        assertFalse(Files.exists(root.resolve("overflowsum/interactions.txt")));
        Files.writeString(counts,"prey\tT2\tC1\tT1\nP1\t.\t2\t.\n");
        assertEquals(0,prepare("onlycontrols"));
        assertTrue(Files.readString(root.resolve("onlycontrols/WARNINGS.md")).contains("no candidate test pairs"));
        Files.writeString(design,"run\tbait\trole\nT1\tA\tT\n");
        assertEquals(2,prepare("control"));
    }
    @Test void selectsAtReportedPrecisionAndPreservesOrderAndExtraColumns() throws Exception {
        String h="Prey\tBFDR\tBait\textra\n",a="p2\t5.000E-2\tx\t\n",b="p1\t0\tz\tentry\n";
        Path table=Files.writeString(root.resolve("list"),h+a+"p0\t0.0500000000000000000000001\tx\tvalue\n"+b);
        assertEquals(0,select(table,"calls"));
        assertEquals(h+a+b,Files.readString(root.resolve("calls/selected.tsv")));
        assertEquals(List.of("Bait\trows\tselected\tat_threshold","x\t2\t1\t1","z\t1\t1\t0"),Files.readAllLines(root.resolve("calls/summary.tsv")));
        assertEquals(2,select(table,"invalid","--max-bfdr","-0.001"));
        Files.writeString(table,h+"p\tNA\tx\t\n");
        assertEquals(2,select(table,"badrow"));
        assertFalse(Files.exists(root.resolve("badrow/selected.tsv")));
    }
}
