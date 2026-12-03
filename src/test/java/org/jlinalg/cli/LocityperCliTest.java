/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LocityperCliTest {
    @TempDir Path root;
    private Path file(String name,String content) throws Exception { return Files.writeString(root.resolve(name),content); }
    private int trio(Path calls,Path ped,Path paf,String out) {
        return LocityperCli.run(new String[]{"--method","trio","--locus","L","--calls",calls.toString(),"--pedigree",ped.toString(),"--paf",paf.toString(),"--out",root.resolve(out).toString()},System.out,System.err);
    }
    @Test void swappedTransmissionAndMissingTrio() throws Exception {
        Path calls=file("calls","sample\tlocus\tgenotype\nchild\tL\tB,A\nmo\tL\tA,A\nfa\tL\tB,B\nmissing\tL\t*\n");
        Path ped=file("ped","Individual ID\tPaternal ID\tMaternal ID\nchild\tfa\tmo\nmissing\tfa\tmo\n");
        Path paf=file("paf","A\t101\t0\t101\t+\tB\t100\t0\t100\t+\t99\t102\t255\n");
        assertEquals(0,trio(calls,ped,paf,"out"));
        List<String> rows=Files.readAllLines(root.resolve("out/results/trios.tsv"));
        assertEquals(4,rows.size());
        assertTrue(rows.get(1).endsWith("101\t0.000000000\tinf\tA=A"));
        assertTrue(rows.get(2).endsWith("100\t0.000000000\tinf\tB=B"));
        assertTrue(rows.get(3).endsWith("201\t0.000000000\tinf\t*"));
        assertTrue(Files.readString(root.resolve("out/WARNINGS.md")).contains("Skipped 1"));
        assertEquals(2,trio(calls,ped,paf,"out"));
    }
    @Test void missingPairFailsWithoutPartialResults() throws Exception {
        Path calls=file("calls","sample\tlocus\tgenotype\nchild\tL\tB,A\nmo\tL\tA,C\nfa\tL\tB,B\n");
        Path ped=file("ped","Individual ID\tPaternal ID\tMaternal ID\nchild\tfa\tmo\n");
        Path paf=file("paf","A\t101\t0\t101\t+\tB\t100\t0\t100\t99\t102\t255\n");
        assertEquals(2,trio(calls,ped,paf,"failed"));
        assertFalse(Files.exists(root.resolve("failed/results")));
        assertTrue(Files.readString(root.resolve("failed/WARNINGS.md")).contains("Missing PAF distance"));
    }
    @Test void missingRuntimeSkipsAndExplainsInstallation() throws Exception {
        assertEquals(3,LocityperCli.run(new String[]{"--method","align","--home",root.resolve("absent").toString(),"--out",root.resolve("skip").toString()},System.out,System.err));
        assertFalse(Files.exists(root.resolve("skip/results")));
        assertTrue(Files.readString(root.resolve("skip/WARNINGS.md")).contains("Install"));
    }
}
