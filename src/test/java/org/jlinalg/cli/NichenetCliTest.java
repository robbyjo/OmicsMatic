/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class NichenetCliTest {
    @TempDir Path root;
    private String file(String name, String contents) throws IOException {
        Path path = root.resolve(name);
        if (name.endsWith(".gz")) {
            try (var out = new GZIPOutputStream(Files.newOutputStream(path))) {
                out.write(contents.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(path, contents);
        return path.toString();
    }
    private int run(String op, String dest, String... args) {
        var command = new ArrayList<>(List.of(op, "--out", root.resolve(dest).toString()));
        command.addAll(List.of(args));
        return NichenetCli.run(command.toArray(String[]::new), System.out, System.err);
    }
    private List<String> lines(String name) throws IOException {
        return Files.readAllLines(root.resolve(name));
    }
    @Test void modelUniverseCutoffTiesAndReceptorJoin() throws IOException {
        String model = file("model.tsv.gz", "\ufefftarget\tL2\tL1\tL0\nX\t9\t9\t12\nA\t8\t8\t0\nB\t8\t8\t0\nC\t1\t1\t0\nD\t0\t0\t0\n");
        String genes = file("positive", "B\nA\n"), background = file("bg","A\nC\nD\nMISSING\n");
        String ligands = file("ligands","L2\nL1\nL0\n"), receptors = file("receptors","R\n");
        String network = file("lr","from\tto\nL1\tR\nL1\tR\nL2\tR\nL0\tOTHER\n");
        String weights = file("weights","to\tfrom\tweight\nR\tL1\t1\nR\tL1\t2\nR\tL2\t3\nOTHER\tL0\t1\n");
        assertEquals(0,run("activity","fit","--model",model,"--geneset",genes,"--background",background,"--ligands",ligands,
            "--rank-by","pearson","--top-ligands","1","--top-targets","2","--receptors",receptors,"--lr-network",network,"--weighted-lr",weights));
        assertEquals(List.of("ligand\ttarget\tweight","L2\tA\t8.0","L2\tB\t8.0","L1\tA\t8.0","L1\tB\t8.0"),lines("fit/target-links.tsv"));
        assertEquals(List.of("from\tto\tweight","L1\tR\t1.0","L1\tR\t2.0","L2\tR\t3.0"),lines("fit/receptor-links.tsv"));
        assertEquals(List.of("gene\tpositive\tin_model","C\t0\ttrue","D\t0\ttrue","MISSING\t0\tfalse","B\t1\ttrue","A\t1\ttrue"),lines("fit/response.tsv"));
        var activities = lines("fit/activities.tsv");
        assertTrue(activities.get(1).startsWith("L2\t") && activities.get(1).endsWith("\t1"));
        assertTrue(activities.get(2).startsWith("L1\t") && activities.get(2).endsWith("\t1"));
        assertTrue(activities.get(3).endsWith("\tNA\tNA"));
        assertEquals(0,run("activity","all","--model",model,"--geneset",genes,"--background",background,"--ligands",ligands,"--rank-by","pearson","--top-targets","1"));
        assertEquals(List.of("ligand\ttarget\tweight","L2\tNA\tNA","L1\tNA\tNA","L0\tNA\tNA"),lines("all/target-links.tsv"));
        assertEquals(0,run("candidates","eligible","--model",model,"--receiver",receptors,"--lr-network",network,
            "--sender",ligands,"--enriched",file("enriched","L2\nL1\n")));
        assertEquals(List.of("L1","L2"),lines("eligible/candidates.txt"));
        assertEquals(List.of("from\tto","L1\tR","L2\tR"),lines("eligible/candidate-links.tsv"));
    }
    @Test void responseMultiplicityAndAbsentFiniteRank() throws IOException {
        String model = file("model", "target\tL\nA\t1\nB\t0\nC\t0\n");
        String genes = file("g","A\nA\n"), bg = file("bg","B\nB\nC\n"), lig = file("lig","L\n");
        assertEquals(0,run("activity","repeated","--model",model,"--geneset",genes,"--background",bg,"--ligands",lig));
        assertEquals(List.of("gene\tpositive\tin_model","B\t0\ttrue","B\t0\ttrue","C\t0\ttrue",
            "A\t1\ttrue","A\t1\ttrue"),lines("repeated/response.tsv"));
        String constant = file("flat", "gene\tL\nA\t0\nB\t0\nC\t0\n");
        assertEquals(2,run("activity","flat-fit","--model",constant,"--geneset",genes,"--background",bg,
            "--ligands",lig,"--rank-by","pearson","--top-ligands","1"));
        assertFalse(Files.exists(root.resolve("flat-fit/activities.tsv")));
    }
    @Test void denseAndSparseDetectionAgreeAtTheBoundary() throws IOException {
        String selected = file("selected","cc\nca\n");
        String genes = file("genes","id1\tA\tGene Expression\nid2\tB\tGene Expression\nid3\tC\tGene Expression\n");
        String barcodes = file("barcodes","ca\ncb\ncc\n");
        String matrix = file("matrix.mtx.gz","%%MatrixMarket matrix coordinate real general\n% observations\n3 3 5\n2 3 4\n1 1 2\n2 1 0\n1 1 1\n3 2 4\n");
        String dense = file("expr.tsv","gene\tca\tcb\tcc\nA\t3\t0\t0\nB\t0\t0\t4\nC\t0\t4\t0\n");
        assertEquals(0,run("expressed","dense","--expression",dense,"--cells",selected,"--pct","0.5"));
        assertEquals(0,run("expressed","sparse","--matrix-mtx",matrix,"--features",genes,"--barcodes",barcodes,"--cells",selected,"--pct","0.5"));
        assertEquals(List.of("A","B"),lines("sparse/expressed.txt"));
        assertEquals(lines("dense/detection.tsv"),lines("sparse/detection.tsv"));
        assertTrue(lines("dense/detection.tsv").contains("C\t0\t2\t0.0\tfalse"));
        assertFalse(Files.exists(root.resolve("sparse/canonical-counts")));
    }
    @Test void missingInvalidAndRepeatedOutputsRemainDistinct() throws IOException {
        assertEquals(3,run("expressed","missing","--expression",root.resolve("absent").toString()));
        assertTrue(Files.readString(root.resolve("missing/WARNINGS.md")).contains("SKIP3"));
        String model = file("model","target\tL\nA\t1\nB\t2\nC\t3\n");
        String all = file("list","A\nB\nC\n");
        assertEquals(2,run("activity","failed","--model",model,"--geneset",all,"--background",all,"--ligands",file("lig","L\n")));
        assertFalse(Files.exists(root.resolve("failed/activities.tsv")));
        assertFalse(Files.exists(root.resolve("failed/response.tsv")));
        String prior = Files.readString(root.resolve("missing/WARNINGS.md"));
        assertEquals(2,run("expressed","missing","--expression",file("ok","gene\tcell\nA\t1\n")));
        assertEquals(prior,Files.readString(root.resolve("missing/WARNINGS.md")));
    }
}
