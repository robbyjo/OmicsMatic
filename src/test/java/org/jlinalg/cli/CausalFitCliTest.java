/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CausalFitCliTest {
    @TempDir Path tmp;
    Path network, inputs, outputs, weights, target;
    ByteArrayOutputStream messages = new ByteArrayOutputStream();

    @BeforeEach void prepare() throws IOException {
        network = Files.writeString(tmp.resolve("pkn"), "source\tmor\ttarget\nA\t1\tB\nB\t-1\tC\n");
        inputs = Files.writeString(tmp.resolve("in"), "node\tscore\nA\t1\n");
        outputs = Files.writeString(tmp.resolve("out"), "node\tscore\nC\t-2\n");
        weights = Files.writeString(tmp.resolve("weights"), "node\tweight\nB\t0.2\n");
        target = tmp.resolve("results");
    }
    private void check(String solver, int code, String text) throws Exception {
        var stream = new PrintStream(messages);
        assertEquals(code, CausalFitCli.run(new String[]{"run","--network",network.toString(),
                "--inputs",inputs.toString(),"--outputs",outputs.toString(),"--weights",weights.toString(),
                "--solver",solver,"--python",tmp.resolve("missing").toString(),"--out",target.toString()},
                stream,stream),messages::toString);
        assertTrue(messages.toString().contains(text),messages::toString);
        try (var paths = Files.list(target)) {
            assertEquals(List.of("WARNINGS.md","analysis-status.json","manifest.yaml"),
                    paths.map(p -> p.getFileName().toString()).sorted().toList());
        }
        assertTrue(Files.readString(target.resolve("WARNINGS.md")).contains(code == 3 ? "SKIP3" : "FAIL2"));
    }

    @Test void missingPython() throws Exception { check("scipy",3,"Python"); }
    @Test void missingNetwork() throws Exception { Files.delete(network); check("scipy",3,"Restore"); }
    @Test void noImplicitSolver() throws Exception { check("default",2,"gurobi"); }
    @Test void badHeader() throws Exception { Files.writeString(network,"z\n"); check("scipy",2,"mor"); }
    @Test void duplicateDirectedLink() throws Exception {
        Files.writeString(network,"A\t1\tB\n",StandardOpenOption.APPEND);
        check("scipy",2,"unique");
    }
    @Test void badSign() throws Exception {
        Files.writeString(network,"A\t0\tC\n",StandardOpenOption.APPEND);
        check("scipy",2,"mor");
    }
    @Test void badWeight() throws Exception {
        Files.writeString(weights,"node\tweight\nB\t-0.01\n"); check("scipy",2,"weights");
    }
    @Test void duplicateWeight() throws Exception {
        Files.writeString(weights,"B\t.1\n",StandardOpenOption.APPEND); check("scipy",2,"Duplicate");
    }
    @Test void missingNode() throws Exception {
        Files.writeString(outputs,"node\tscore\nD\t1\n"); check("scipy",2,"disjoint");
    }
    @Test void sameInputOutput() throws Exception {
        Files.writeString(outputs,"node\tscore\nA\t1\n"); check("scipy",2,"disjoint");
    }
    @Test void nonfiniteScore() throws Exception {
        Files.writeString(inputs,"node\tscore\nA\tNaN\n"); check("scipy",2,"finite");
    }
    @Test void zeroScore() throws Exception {
        Files.writeString(inputs,"node\tscore\nA\t0\n"); check("scipy",2,"nonzero");
    }
    @Test void reservedName() throws Exception {
        Files.writeString(network,"_s\t1\tC\n",StandardOpenOption.APPEND); check("scipy",2,"reserved");
    }
    @Test void licenseCheck() throws Exception {
        for (String name : new String[]{null,"","relative","bad\0path",tmp.toString(),
                Files.createFile(tmp.resolve("empty")).toString(),tmp.resolve("absent").toString()})
            assertFalse(CausalFitCli.licensed(name));
        // File existence is a preflight check only. The runtime checks license validity.
        assertTrue(CausalFitCli.licensed(weights.toString()));
    }
    @Test void licenseMissing() throws Exception {
        if (!CausalFitCli.licensed(System.getenv("GRB_LICENSE_FILE"))) check("gurobi",3,"GRB_LICENSE_FILE");
        else check("gurobi",3,"Python");
    }
    @Test void partialSolution() throws Exception {
        Files.writeString(tmp.resolve("objectives.tsv"), "seed\tstatus\ttotal\tloss\tedge\tnode\tnoise\n"
                + "0\toptimal\t1\t0\t0\t0\t0\n");
        assertTrue(assertThrows(IOException.class, () -> CausalFitCli.verify(tmp)).getMessage().contains("100"));
    }
}
