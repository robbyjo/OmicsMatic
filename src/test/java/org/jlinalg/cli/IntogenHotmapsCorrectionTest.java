/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IntogenHotmapsCorrectionTest {
    @TempDir Path root;
    private final List<String> warnings = new ArrayList<>();
    private static final String H = "Structure\tTumor Type\tModel\tChain\tMutation Residues\tHotspot P-value\n";
    private static final String M = "pdb_id\tchain\tresidue\tReference Genomic Position\tHUGO symbol"
            + "\tReference Transcript\tChromosome\tReference Codon Position\tReference AA\n";
    private static final String OUT = "HUGO Symbol\tTumor Type\tSequence Ontology Transcript\tCRAVAT Res"
            + "\tRef AA\tchromosome\tgenomic position\tMin p-value\tq-value\n";
    private static final String ONE = "p\tTEST\t0\tA\t1\t0.05\n";
    private static final String FIRST = "p\tA\t1\t4,5,6\tG\tTX\tchr1\t1\tK\n";
    private static final String LAST = "q\tB\t1\t7,8,9\tZ\tTY\tchr1\t10\tV\n";

    private Map<String,Object> run(String hotspot, String mupit) throws IOException {
        Path h = Files.writeString(root.resolve("hotspots"), H + hotspot);
        Path m = Files.writeString(root.resolve("TEST.maf.mupit"), M + mupit);
        return IntogenHotmapsCorrection.run(h, m, root.resolve("mtco"), warnings);
    }

    @Test void minimumAcrossModelsAndStructuresUsesLastAnnotationAndNumericCodonOrder() throws IOException {
        String hotspot = "p\tTEST\t0,1,0,0\tA,A,B,A\t1,1,2,3\t0.4,0.02,0.01,0.8\n"
                + "p\tOTHER\t0\tA\t1\t0.0001\n"
                + "q\tTEST\t0,0\tB,A\t1,1\t0.0002,0.03\n";
        String mupit = LAST + "p\tA\t3\t70,71,72\tG\tTX\tchr1\t10\tT\n"
                + FIRST + "q\tA\t1\t4,5,6\tG\tTX\tchr1\t1\tK\n"
                + "p\tB\t2\t7,8,9\tG\tTX\tchr1\t2\tV\n"
                + "p\tB\t5\t10,11,12\tG\tTX\tchr1\t1\tW\n"
                + "p\tB\t8\t1,2,3\tX\tTX\tchr1\t1\tA\n";
        var stats = run(hotspot, mupit);
        assertEquals(6, stats.get("hotspot_values"));
        assertEquals(2, stats.get("missing"));
        assertEquals(5, stats.get("groups"));
        assertEquals(1, stats.get("empty_groups"));
        assertEquals(3, stats.get("emitted"));
        assertEquals(2, stats.get("significant"));
        assertEquals(.02, stats.get("p_cutoff"));
        assertEquals("Z/TY/10", stats.get("omitted_last"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("Z/TY/10")));
        assertEquals(OUT + "G\tTEST\tTX\t1\tW\tchr1\t10,11,12\t0.02\t0.03\n"
                + "G\tTEST\tTX\t2\tV\tchr1\t7,8,9\t0.01\t0.03\n"
                + "G\tTEST\tTX\t10\tT\tchr1\t70,71,72\t0.8\t0.8\n", Files.readString(root.resolve("mtco")));
    }

    @Test void preservesSourceOmissionEvenForOnlyGroup() throws IOException {
        var stats = run(ONE, FIRST);
        assertEquals(0, stats.get("emitted"));
        assertNull(stats.get("p_cutoff"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("header-only")));
        assertEquals(OUT, Files.readString(root.resolve("mtco")));
    }

    @Test void distinctTranscriptsAndInclusiveCutoff() throws IOException {
        var stats = run(ONE, FIRST + FIRST.replace("TX", "TY") + LAST);
        assertEquals(2, stats.get("significant"));
        assertEquals(.05, stats.get("p_cutoff"));
        assertEquals(OUT + "G\tTEST\tTX\t1\tK\tchr1\t4,5,6\t0.05\t0.05\n"
                + "G\tTEST\tTY\t1\tK\tchr1\t4,5,6\t0.05\t0.05\n", Files.readString(root.resolve("mtco")));
    }

    @Test void refusesMismatchedCohortMalformedArraysAndInvalidProbabilities() {
        for (String text : List.of("", ONE.replace("TEST", "OTHER"), ONE.replace("\tA\t", "\tA,B\t"),
                ONE.replace("0.05", "0.01,0.02"), ONE.replace("0.05", "NaN"),
                ONE.replace("0.05", "1.1"), ONE.replace("0.05", "-0.01"))) {
            assertThrows(IOException.class, () -> run(text, FIRST + LAST));
        }
        assertThrows(IOException.class, () -> run(ONE, FIRST.replace("\t1\tK", "\t1A\tK")));
        assertThrows(IOException.class, () -> run(ONE, ""));
        assertFalse(Files.exists(root.resolve("mtco")));
    }
}
