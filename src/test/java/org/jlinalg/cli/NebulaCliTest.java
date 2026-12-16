/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class NebulaCliTest {
    @TempDir Path dir;

    private Path exercise(int expected, String mode) throws Exception {
        var cells = new StringBuilder("barcodekey\tChannel\tAgeDeath\tSex\tRace\tPMI\tRIN\tCondition\tnCount_RNA\tnFeature_RNA\n");
        var header = new StringBuilder("gene");
        var selected = new StringBuilder("geneA");
        var dropped = new StringBuilder("geneB");
        for (int i=0; i<89; i++) {
            String channel = i<30 ? "a" : i<60 ? "b" : "c";
            cells.append("c").append(i).append("\t").append(channel).append("\t40\tF\tA\t12\t7\t")
                    .append(i>=30 && i<60 ? "MDD" : "CON").append("\t100\t40\n");
            header.append("\tc").append(i==1 && mode.equals("mismatch") ? 100 : i);
            selected.append(i==2 && mode.equals("negative") ? "\t-1" : i<6 || i>=84 ? "\t2" : "\t0");
            dropped.append(i<10 ? "\t1" : "\t0");
        }
        Path meta = Files.writeString(dir.resolve("meta.tsv"),cells);
        Path counts = Files.writeString(dir.resolve("input.tsv"),header+"\n"+selected+"\n"+dropped+"\n");
        Path out = dir.resolve("result");
        var args = new ArrayList<>(List.of(mode.equals("runtime") ? "fit" : "prepare",
                "--counts",counts.toString(),"--cells",meta.toString(),"--condition","MDD",
                "--ratio","0.25","--out",out.toString()));
        if (mode.equals("runtime")) args.addAll(List.of("--rscript",dir.resolve("absent-Rscript").toString()));
        var log = new ByteArrayOutputStream();
        try (var io = new PrintStream(log)) {
            assertEquals(expected,NebulaCli.run(args.toArray(String[]::new),io,io),log::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        if (expected != 0) {
            assertTrue(log.toString().contains(expected == 2 ? "FAIL2" : "SKIP3"));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(f -> f.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    @Test void groupDetectionPrecedesChannelExclusion() throws Exception {
        Path out = exercise(0,"prepare");
        assertEquals(List.of("gene\tCON\tMDD\tretained","geneA\t11\t0\ttrue","geneB\t10\t0\tfalse"),
                Files.readAllLines(out.resolve("detection.tsv")));
        assertEquals("c\t29\tfalse",Files.readAllLines(out.resolve("channels.tsv")).get(3));
        var cells = Files.readAllLines(out.resolve("cells.tsv"));
        assertEquals(61,cells.size());
        assertTrue(cells.get(1).endsWith("\t55.0"));
        var counts = Files.readAllLines(out.resolve("counts.tsv"));
        assertEquals(7,counts.size());
        assertEquals("1\t6\t2",counts.get(6));
    }

    @Test void barcodeMismatchFails() throws Exception { exercise(2,"mismatch"); }
    @Test void negativeCountFails() throws Exception { exercise(2,"negative"); }
    @Test void missingRuntimeSkips() throws Exception { exercise(3,"runtime"); }
}
