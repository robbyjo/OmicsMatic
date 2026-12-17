/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class CellNeighborhoodCliTest {
    @TempDir Path dir;

    private Path check(int expected, String... args) throws Exception {
        Path out = dir.resolve("out");
        var options = new ArrayList<>(List.of(args));
        options.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected, CellNeighborhoodCli.run(options.toArray(String[]::new),log,log), bytes::toString);
        }
        assertTrue(Files.exists(out.resolve("analysis-status.json")));
        if (expected != 0) {
            assertTrue(bytes.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }


    private Path input(String s) throws IOException {
        return Files.writeString(dir.resolve("data.tsv"),s);
    }
    private Path groups() throws IOException {
        return Files.writeString(dir.resolve("group.tsv"),"image\tgroup\nA\t0\nB\t0\nC\t1\nD\t1\n");
    }

    @Test void missingBackend() throws Exception {
        StringBuilder s = new StringBuilder("image\tcell\tx\ty\tphenotype\n");
        for (int i=0; i<24; i++) s.append("A\t"+i+"\t"+i+"\t2\t"+(i%2)+"\n");
        check(3,"fit","--cells",input(s.toString()).toString(),"--python",dir.resolve("no-python").toString());
    }

    @Test void insufficientCells() throws Exception {
        check(2,"fit","--cells",input("image\tcell\tx\ty\tphenotype\nA\tX\t0\t1\tp\n").toString(),"--python","unused");
    }

    @Test void missingSample() throws Exception {
        check(2,"compare","--groups",groups().toString(),"--frequencies",
                input("image\tneighborhood\tfrequency\nA\tT\t1\n").toString());
    }

    @Test void pooledContrast() throws Exception {
        String sample = "image\tneighborhood\tfrequency\nA\t0\t0\nA\t1\t1\nB\t0\t.5\nB\t1\t.5\n"
                + "C\t0\t.5\nC\t1\t.5\nD\t0\t1\nD\t1\t0\n";
        Path out = check(0,"compare","--groups",groups().toString(),"--frequencies",
                input(sample).toString(),"--variance","pooled");
        var rows = Files.readAllLines(out.resolve("comparisons.tsv"));
        assertEquals(3,rows.size());
        assertEquals(1-Math.sqrt(.5),Double.parseDouble(rows.get(1).split("\t")[5]),1e-12);
    }

    @Test void rankDeficiency() throws Exception {
        check(2,"enrichment","--groups",groups().toString(),"--assignments",
                input("image\tcell\tphenotype\tneighborhood\nA\tx\tX\t0\nB\tx\tX\t0\nC\tx\tX\t0\nD\tx\tX\t0\n").toString());
    }
}
