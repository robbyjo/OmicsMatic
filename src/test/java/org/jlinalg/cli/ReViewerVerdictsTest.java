/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ReViewerVerdictsTest {
    @TempDir Path root;
    private static final String HEADER="Sample\tLocus\tPCR_verdict\tEH_verdict\tAnalyst1\tAnalyst2\n";

    @Test void separatesFourClassConsensusFigureComparisonAndBinaryConcordance() throws Exception {
        Path in=Files.writeString(root.resolve("input.tsv"),HEADER+
                "a\tFMR1 (XR)\tfull-expansion\tintermediate\tfull-expansion\tintermediate\n"+
                "b\tHTT (AD)\tfull-expansion\tintermediate\tintermediate\tintermediate\n"+
                "c\tFXN (AR)\tdouble-expansion\tnormal\tDouble-expansion\tnormal\n");
        List<String> warnings=new ArrayList<>();
        ReViewerVerdicts.run(Map.of("input",in.toString()),root,new HashMap<>(),warnings);
        String[] stats=Files.readAllLines(root.resolve("summary.tsv")).get(1).split("\t");
        assertArrayEquals(new String[]{"3","2","6","1","0","2","0","1","2","0","1","2","2.5"},stats);
        var calls=Files.readAllLines(root.resolve("genotypes.tsv"));
        assertTrue(calls.get(1).contains("intermediate,full-expansion\ttrue\t1\t1\tfalse\ttrue\ttrue"));
        assertTrue(calls.get(2).endsWith("false\tfalse\ttrue"));
        assertTrue(calls.get(3).contains("normal,double-expansion"));
        assertEquals(List.of("2 genotypes had tied modal verdicts. Inspect all tied labels in genotypes.tsv."),warnings);
    }

    @Test void rejectsMissingVotesInsteadOfChangingTheReviewerDenominator() throws IOException {
        Path in=Files.writeString(root.resolve("input.tsv"),HEADER+"a\tHTT\tnormal\tnormal\tnormal\t\n");
        var e=assertThrows(IOException.class,()->ReViewerVerdicts.run(Map.of("input",in.toString()),root,new HashMap<>(),new ArrayList<>()));
        assertTrue(e.getMessage().contains("Analyst2"));
    }
}
