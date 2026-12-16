/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class OtargenCliTest {
    @TempDir Path dir;

    private Path check(int expected, String... args) throws Exception {
        Path out = dir.resolve("out");
        var options = new ArrayList<>(List.of(args));
        options.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected, OtargenCli.run(options.toArray(String[]::new),log,log), bytes::toString);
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

    private Path compare(int exit, String lead, String trait, String score) throws Exception {
        for (String group : List.of("IBD","CD","UC")) {
            Files.writeString(dir.resolve(group+"_regions.txt"),"chr\tpos\tloci_ID\tSignal\tPhenotype\tstart\tend\n"
                    + "1\t5\t1\t2\t"+group+"\t0\t15\n1\t15\t2\t1\t"+group+"\t10\t20\n");
        }
        Path input = Files.writeString(dir.resolve("colocs.tsv"),
                "Study\tTrait_reported\tLead_variant\tGene_symbol\tMolecular_trait\tTissue\tSource\tH4\n"
                + "s\t"+trait+"\t"+lead+"\tENSG1\tA\tT\tQ\t"+score+"\n");
        return check(exit,"compare","--input",input.toString(),"--regions",dir.toString());
    }

    @Test void nearestTiesPreserveBothRegionsButOneGene() throws Exception {
        Path o = compare(0,"1_10_T_C","Crohn's disease","0.76");
        assertEquals(3,Files.readAllLines(o.resolve("nearest.tsv")).size());
        assertTrue(Files.readString(o.resolve("mapped.tsv")).contains("\tCD\t"));
        assertEquals("ENSG1\tA",Files.readAllLines(o.resolve("genes.tsv")).get(1));
        assertEquals(2,Files.readAllLines(o.resolve("top.tsv")).size());
    }

    @Test void strictCutoffAndPlotDistinction() throws Exception {
        Path o = compare(0,"1_20_T_C","Ulcerative colitis","0.75");
        assertEquals(1,Files.readAllLines(o.resolve("hits.tsv")).size());
        assertTrue(Files.readString(o.resolve("top.tsv")).contains("\tUC\t"));
    }

    @Test void asymmetricIntervalUsesSignalPosition() throws Exception {
        Path o = compare(0,"1_14_T_C","IBD","0.90");
        assertEquals(3,Files.readAllLines(o.resolve("hits.tsv")).size());
        var selected = Files.readAllLines(o.resolve("nearest.tsv"));
        assertEquals(2,selected.size());
        assertTrue(selected.get(1).endsWith("\t1\ttrue\ttrue"));
    }

    @Test void outside() throws Exception {
        Path o = compare(0,"1_21_T_C","IBD","0.90");
        assertEquals(2,Files.readAllLines(o.resolve("unmapped.tsv")).size());
        assertEquals(1,Files.readAllLines(o.resolve("mapped.tsv")).size());
    }

    @Test void malformedLead() throws Exception { compare(2,"rs100","IBD","0.84"); }
    @Test void badProbability() throws Exception { compare(2,"1_15_T_C","IBD","NaN"); }
    @Test void missing() throws Exception {
        check(3,"compare","--input",dir.resolve("absent").toString(),"--regions",dir.toString());
    }
}
