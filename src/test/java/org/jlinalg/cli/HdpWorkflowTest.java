/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class HdpWorkflowTest {
    @TempDir Path root;
    private final ByteArrayOutputStream error = new ByteArrayOutputStream();
    private int cli(String... args) {
        var cmd = new ArrayList<>(List.of("hdp"));
        cmd.addAll(List.of(args));
        return JLinAlgCli.run(cmd.toArray(String[]::new), new PrintStream(OutputStream.nullOutputStream()), new PrintStream(error));
    }
    private String file(String name, String text) throws IOException {
        return Files.writeString(root.resolve(name), text).toString();
    }
    @Test void attributesWithReorderedSignaturesAndPreservesUnknownMass() throws Exception {
        String profiles = file("profiles.tsv", "category\tS1\tS2\nA\t0.25\t0.5\nB\t0\t0\n");
        String exposures = file("exposures.tsv", "sample\tS2\tS1\nP\t2\t12\n");
        String obs = file("obs.tsv", "sample\tcategory\nP\tA\nP\tB\nP\tA\n");
        Path dest = root.resolve("weights");
        assertEquals(0, cli("attribute","--profiles",profiles,"--exposures",exposures,"--observations",obs,"--out",dest.toString()));
        assertEquals(List.of("sample\tcategory\tS1\tS2", "P\tA\t0.75\t0.25", "P\tB\tNaN\tNaN", "P\tA\t0.75\t0.25"),
                Files.readAllLines(dest.resolve("probabilities.tsv")));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("zero total"));
        assertEquals(2, cli("attribute","--profiles",profiles,"--exposures",exposures,"--out",dest.toString()));
    }
    @Test void tinyPositiveProbabilitiesRetainRelativeMass() throws Exception {
        String p = file("p", "category\tx\ty\nc\t1e-250\t2e-250\n");
        String e = file("e", "sample\tx\ty\ns\t1e-210\t1e-210\n");
        Path dest = root.resolve("post");
        assertEquals(0,cli("attribute","--profiles",p,"--exposures",e,"--out",dest.toString()));
        assertEquals(1.0/3, Double.parseDouble(Files.readAllLines(dest.resolve("probabilities.tsv")).get(1).split("\t")[2]), 5e-14);
    }
    @Test void rejectsLabelMismatchAndNeverPublishesPartialRows() throws Exception {
        String p = file("p","category\tx\nc\t1\n");
        String e = file("e","sample\tx\ns\t5\n");
        String o = file("o","sample\tcategory\ns\tc\ns\twrong\n");
        Path dest = root.resolve("bad");
        assertEquals(2, cli("attribute","--profiles",p,"--exposures",e,"--observations",o,"--out",dest.toString()));
        assertFalse(Files.exists(dest.resolve("probabilities.tsv")));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("wrong"));
    }
    @Test void refusesToChangeAnExistingStudyModel() throws Exception {
        Path dest = root.resolve("ambiguous");
        assertEquals(2,cli("sample-original","--state","original.rds","--hh","0.2","--out",dest.toString()));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("--hh cannot override"));
        assertFalse(Files.exists(dest.resolve("posterior.rds")));
    }
    @Test void reportsMissingRuntimeAndWritesAnActionableStatus() throws Exception {
        String chains = file("chain.rds","input placeholder for missing runtime check");
        String categories = file("cat.tsv","category\nC1\nC2\n");
        String nodes = file("nodes.tsv","node\nroot\n");
        Path dest = root.resolve("skip");
        assertEquals(3, cli("extract-original","--posterior",chains,"--categories",categories,"--nodes",nodes,
                "--rscript",root.resolve("absent-Rscript").toString(),"--out",dest.toString()));
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("skipped"));
        assertTrue(error.toString().contains("Install R"));
        assertFalse(Files.exists(dest.resolve("summary.tsv")));
    }
}
