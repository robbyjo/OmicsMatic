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
    @Test void contradictorySignsAreNotSeparateDirectedLinks() throws Exception {
        Files.writeString(network,"A\t-1\tB\n",StandardOpenOption.APPEND);
        check("scipy",2,"conflicting");
    }
    @Test void reverseDirectionIsIndependent() throws Exception {
        Files.writeString(network,"B\t-1\tA\n",StandardOpenOption.APPEND);
        check("scipy",3,"Python");
    }

    private static final String OBJECTIVES = "seed\tstatus\tsolver\ttotal\tloss\tedge\tnode\tnoise\n";
    private static final String PARTS = "2.99\t2\t3\t0.4\t-0.01";
    private static final String RUNTIME = "package\tversion\npython\t3.11.9\nliana\t1.0.4\ncorneto\t0.9.1a5\n"
            + "cvxpy\t1.3.1\nnumpy\t1.24.4\nscipy\t1.10.1\npandas\t2.0.3\n";
    private static final String GUROBI = "gurobipy\t11.0.3\n";

    // Synthetic tables only. Verification exercises neither a runtime nor license discovery.
    private String solution(String solver) throws IOException {
        StringBuilder objectives = new StringBuilder(OBJECTIVES);
        StringBuilder fits = new StringBuilder("source\ttarget\tedge_pred_val\ttarget_pred_val\tsource_pred_val"
                + "\tsource_type\ttarget_type\tedge_type\tseed\n");
        for (int seed = 0; seed < 100; seed++) {
            objectives.append(seed).append("\toptimal\t").append(solver.toUpperCase(Locale.ROOT))
                    .append('\t').append(PARTS).append('\n');
            fits.append("A\tC\t1\t-1\t1\tinput\toutput\t-1\t").append(seed).append('\n');
        }
        Files.writeString(tmp.resolve("objectives.tsv"),objectives);
        Files.writeString(tmp.resolve("fits.tsv"),fits);
        Files.writeString(tmp.resolve("runtime.tsv"),RUNTIME+(solver.equals("gurobi") ? GUROBI : ""));
        return objectives.toString();
    }

    private void rejectObjectives(String text) throws IOException {
        Files.writeString(tmp.resolve("objectives.tsv"),text);
        assertThrows(IOException.class, () -> CausalFitCli.verify(tmp,"scipy"));
    }

    @Test void partialSolution() throws Exception {
        String complete = solution("scipy");
        rejectObjectives(complete.substring(0,complete.indexOf("\n99\t")+1));
        rejectObjectives(complete+"100\toptimal\tSCIPY\t"+PARTS+"\n");
    }

    @Test void bothSelectedSolversAcceptAllSeedsAndSignedNoise() throws Exception {
        for (String solver : List.of("scipy","gurobi")) {
            String complete = solution(solver);
            Files.writeString(tmp.resolve("objectives.tsv"),
                    complete.replace("99\toptimal\t"+solver.toUpperCase(Locale.ROOT)+"\t"+PARTS,
                            "99\toptimal\t"+solver.toUpperCase(Locale.ROOT)+"\t3.01\t2\t3\t0.4\t0.01"));
            CausalFitCli.verify(tmp,solver);
        }
    }

    @Test void objectiveSeedsMustMatchOriginalOrder() throws Exception {
        String text = solution("scipy");
        for (String other : List.of("19","020","NaN","20.0","-1","100"))
            rejectObjectives(text.replace("\n20\t","\n"+other+"\t"));
        String reordered = text.replace("\n20\t","\ntmp\t").replace("\n21\t","\n20\t")
                .replace("\ntmp\t","\n21\t");
        rejectObjectives(reordered);
    }

    @Test void everySeedMustBeOptimal() throws Exception {
        String text = solution("scipy");
        rejectObjectives(text.replace("\n50\toptimal\t","\n50\toptimal_inaccurate\t"));
    }

    @Test void solverColumnIsMandatoryAndExactForEverySeed() throws Exception {
        String text = solution("scipy");
        rejectObjectives(text.replace("\tsolver\t","\t").replace("\tSCIPY\t","\t"));
        for (String label : List.of("","scipy","SciPy","HIGHS","GUROBI"))
            rejectObjectives(text.replace("\n82\toptimal\tSCIPY\t","\n82\toptimal\t"+label+"\t"));
        rejectObjectives(text.replace("\tSCIPY\t","\tGUROBI\t"));
        String gurobi = solution("gurobi");
        Files.writeString(tmp.resolve("objectives.tsv"),gurobi.replace("\tGUROBI\t","\tSCIPY\t"));
        assertThrows(IOException.class, () -> CausalFitCli.verify(tmp,"gurobi"));
    }

    @Test void totalIncludesWeightedEdgeAndSignedNoise() throws Exception {
        String text = solution("scipy");
        for (String wrong : List.of("5.39","3","3.01","0","-2.99"))
            rejectObjectives(text.replace("\n99\toptimal\tSCIPY\t2.99\t","\n99\toptimal\tSCIPY\t"+wrong+"\t"));
    }

    @Test void absoluteAndRelativeToleranceBothApply() throws Exception {
        String text = solution("scipy");
        Files.writeString(tmp.resolve("objectives.tsv"),text.replace(PARTS,"2.99000000005\t2\t3\t0.4\t-0.01"));
        CausalFitCli.verify(tmp,"scipy");
        rejectObjectives(text.replace(PARTS,"2.9900000002\t2\t3\t0.4\t-0.01"));
        Files.writeString(tmp.resolve("objectives.tsv"),text.replace(PARTS,"1000000.0000005\t1000000\t0\t0\t0"));
        CausalFitCli.verify(tmp,"scipy");
        rejectObjectives(text.replace(PARTS,"1000000.000002\t1000000\t0\t0\t0"));
    }

    @Test void nonfinitePartsAndOverflowAreRejected() throws Exception {
        String text = solution("scipy");
        rejectObjectives(text.replace(PARTS,"NaN\t2\t3\t0.4\t-0.01"));
        rejectObjectives(text.replace(PARTS,"2.99\t2\t3\t0.4\tInfinity"));
        // Finite cells can overflow during reconstruction. Infinity <= Infinity is not agreement.
        rejectObjectives(text.replace(PARTS,"1e308\t1e308\t0\t1e308\t0"));
    }

    @Test void fitsRequireEveryObjectiveSeed() throws Exception {
        solution("scipy");
        Path fits = tmp.resolve("fits.tsv");
        String text = Files.readString(fits);
        Files.writeString(fits,text.replace("\t99\n","\t98\n"));
        assertThrows(IOException.class, () -> CausalFitCli.verify(tmp,"scipy"));
        Files.writeString(fits,text.replace("\t99\n","\t100\n"));
        assertThrows(IOException.class, () -> CausalFitCli.verify(tmp,"scipy"));
    }

    @Test void enforceRuntimeVersionsAndSolverSpecificPackages() throws Exception {
        solution("scipy");
        Path runtime = tmp.resolve("runtime.tsv");
        for (String malformed : List.of(RUNTIME.replace("3.11.9","3.12.0"),
                RUNTIME.replace("corneto\t0.9.1a5\n",""),RUNTIME.replace("1.10.1","1.10.2"),
                RUNTIME+"numpy\t1.24.4\n", RUNTIME+GUROBI)) {
            Files.writeString(runtime,malformed);
            assertThrows(IOException.class, () -> CausalFitCli.verify(tmp,"scipy"));
        }
        solution("gurobi");
        for (String incomplete : List.of(RUNTIME,RUNTIME+"gurobipy\t11.0.2\n")) {
            Files.writeString(runtime,incomplete);
            assertThrows(IOException.class, () -> CausalFitCli.verify(tmp,"gurobi"));
        }
    }
}
