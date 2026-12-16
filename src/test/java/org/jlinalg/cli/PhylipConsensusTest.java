/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.phylogeny.NewickTree;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import static org.junit.jupiter.api.Assertions.*;

class PhylipConsensusTest {
    @TempDir Path temp;
    private record Run(int status, String messages, Path dir) {
        String output(String name) throws IOException {
            assertEquals(0, status, messages);
            return Files.readString(dir.resolve(name));
        }
        NewickTree tree() throws IOException { return NewickTree.parse(output("consensus.nwk")); }
    }
    private Run run(String bank, String... options) throws IOException {
        Path input = Files.createTempFile(temp, "bank", ".gz");
        try (var gz = new GZIPOutputStream(Files.newOutputStream(input))) {
            gz.write(bank.getBytes(StandardCharsets.UTF_8));
        }
        Path dir = temp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("--trees", input.toString(), "--out", dir.toString()));
        args.addAll(List.of(options));
        var stream = new ByteArrayOutputStream();
        try (var log = new PrintStream(stream)) {
            int status = PhylipConsensus.run(args.toArray(String[]::new), log, log);
            return new Run(status, stream.toString(StandardCharsets.UTF_8), dir);
        }
    }
    private static Set<Set<String>> clades(NewickTree tree) {
        var down = new HashMap<Integer,Set<String>>();
        var result = new HashSet<Set<String>>();
        for (int i = tree.nodes().size()-1; i >= 0; i--) {
            var n = tree.nodes().get(i);
            var taxa = new HashSet<String>();
            if (n.isLeaf()) taxa.add(n.label());
            for (int j : n.children()) taxa.addAll(down.get(j));
            down.put(i,taxa);
            if (!n.isLeaf() && i != tree.root()) result.add(taxa);
        }
        return result;
    }

    @Test void extendedResolvesTiedIncompatibleGroupsInOriginalHashAndShellOrder() throws Exception {
        String bank = "((A,B),(C,D));\n((A,C),(B,D));\n((A,D),(B,C));\n";
        // Genuinely measured on the 3.697 source-equivalent console.
        var rooted = run(bank,"--rooted","true");
        assertEquals(Set.of(Set.of("A","C"), Set.of("B","D")),clades(rooted.tree()));
        assertTrue(rooted.messages.contains("tied"));
        var unrooted = run(bank);
        assertEquals(Set.of(Set.of("C","D"),Set.of("B","C","D")),clades(unrooted.tree()));
        assertTrue(unrooted.output("support.tsv").contains("incompatible_equal_weight"));
    }

    @Test void thresholdIsStrictlyGreaterAndUnanimityHasNoBranchLengths() throws Exception {
        String bank = "((A,B),(C,D))[3];((A,C),(B,D))[1];";
        assertEquals(Set.of(),clades(run(bank,"--rooted","true","--method","threshold","--threshold",".75").tree()));
        var majority = run(bank,"--rooted","true","--method","majority");
        assertEquals(Set.of(Set.of("A","B"), Set.of("C","D")),clades(majority.tree()));
        assertEquals(4.0,majority.tree().nodes().get(majority.tree().leafNodes().get("A")).branchLength());
        var strict = run(bank,"--rooted","true","--method","strict");
        assertEquals(Set.of(),clades(strict.tree()));
        assertFalse(strict.output("consensus.nwk").contains(":"));
        assertEquals(2,run(bank,"--method","threshold","--threshold","1").status);
    }

    @Test void unrootedConsensusIgnoresInputRootAndAcceptsExplicitOutgroup() throws Exception {
        String bank = "((A,B),(C,D));(D,(C,(A,B)));(B,A,(D,C));";
        var result = run(bank,"--outgroup","D","--method","strict");
        assertEquals(Set.of(Set.of("A","B"),Set.of("A","B","C")),clades(result.tree()));
        assertTrue(result.output("support.tsv").contains("outgroup_complement"));
        assertEquals(Set.of(),clades(run(bank,"--rooted","true","--method","strict").tree()));
    }

    @Test void fractionalCountsArePreservedWhenPhylipOmitsTheNewickNumber() throws Exception {
        String bank = "(('A one'[&index=1],B):5[&x=yes],C)[&root=yes][.25];(('A one',B),C)[.25];";
        var run = run(bank,"--rooted","true");
        assertEquals(Set.of(Set.of("A one","B")),clades(run.tree()));
        assertFalse(run.output("consensus.nwk").contains(":"));
        assertTrue(run.output("support.tsv").contains("\t0.5\t0.5\t1.0\ttrue\tincluded"));
        assertNull(PhylipConsensus.weightToken(NewickTree.parse("(A,B)[&index=1];")));
        assertEquals("2e-1",PhylipConsensus.weightToken(NewickTree.parse("(A,B)[&index=1][2e-1];")));
    }

    @Test void optionalCountAndUnaryVerticesMatchTheObservedStockTopology() throws Exception {
        String simple = "((A,B),C);\n((A,C),B);\n((A,B),C);\n";
        String unary = "((((A,B)),C));\n((A,C),((B)));\n((A,B),C);\n";
        for (String rooted : List.of("true","false")) {
            Run reference = run(simple,"--rooted",rooted);
            for (String header : List.of("", "2\n", "3\n", "  4\r\n")) {
                Run observed = run(header+unary,"--rooted",rooted);
                assertEquals(reference.output("support.tsv"),observed.output("support.tsv"));
                assertEquals(reference.output("consensus.nwk"),observed.output("consensus.nwk"));
            }
        }
    }

    @Test void zeroWeightNovelCladesAreAuditedAndTwoTipsAreSupported() throws Exception {
        var result = run("((A,B),C);((A,C),B)[0];","--rooted","true");
        assertEquals(Set.of(Set.of("A","B")),clades(result.tree()));
        assertTrue(result.output("support.tsv").contains("zero_weight"));
        assertEquals(Set.of("A","B"),run("(A,B);").tree().taxa());
    }

    @Test void invalidTerminalWeightsRostersAndOptionsFailWithoutScientificProducts() throws Exception {
        for (String bank : List.of("(A,B)[-1];","(A,B)[NaN];","(A,B)[abc];","(A,B)[1e999];",
                "(A,B)[0];","(A,B)[1][2];","(A,B);(A,C);","(A,A);","(A,B);(A,B")) {
            Run result = run(bank);
            assertEquals(2,result.status,bank);
            assertFalse(Files.exists(result.dir.resolve("consensus.nwk")));
            assertFalse(Files.exists(result.dir.resolve("support.tsv")));
        }
        assertEquals(2,run("(A,B);","--outgroup","C").status);
        assertEquals(2,run("(A,B);","--rooted","true","--outgroup","B").status);
    }
}
