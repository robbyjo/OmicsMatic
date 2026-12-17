/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MetaboliteMasksCliTest {
    @TempDir Path dir;
    private static final String HEADER = "id gene chr position consequence plof loftee vep_impact cadd_phred revel maf\n";
    private static final String ROWS = """
            v1 G 1 8 stop_gained 1 HC HIGH NA NA 0.00005
            v2 G 1 6 frameshift_variant 1 LC HIGH NA NA 0.005
            v3 G 1 1 missense_variant 0 NA MODERATE 20 0.5 0.0051
            v4 G 1 9 missense_variant 0 NA MODERATE 20.01 NA 0.001
            v5 G 1 5 synonymous_variant 0 NA LOW NA NA 0.001
            v6 H X 3 missense_variant 0 NA MODERATE NA 0.501 NA
            """;

    Path check(int code, String name, String rows, String base, String fifth, String... extras) throws Exception {
        Path input = dir.resolve(name+".tsv"), output = dir.resolve(name);
        if (rows != null) Files.writeString(input,(HEADER+rows).replace(' ','\t'));
        var args = new ArrayList<>(List.of("build","--input",input.toString(),"--out",output.toString(),
                "--plof-base",base,"--mask-five",fifth));
        args.addAll(List.of(extras));
        var buffer = new ByteArrayOutputStream();
        try (var stream = new PrintStream(buffer)) {
            int actual = MetaboliteMasksCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(code,actual,buffer::toString);
        }
        String log = Files.readString(output.resolve("WARNINGS.md"));
        assertTrue(log.contains(code == 0 ? "PREPARATION ONLY" : code == 2 ? "FAIL2" : "SKIP3"));
        if (code != 0) assertFalse(Files.exists(output.resolve("sets.txt")));
        return output;
    }

    @Test void emitsSingleCategoriesAndPreservesOverlappingSets() throws Exception {
        Path p = check(0,"full",ROWS,"vep-high","damaging-missense");
        assertEquals("G\t1\t1\tv1,v2,v3,v4\nH\tX\t3\tv6\n",Files.readString(p.resolve("sets.txt")));
        assertEquals("G\t1\t5\tv5\n",Files.readString(p.resolve("syn-sets.txt")));
        assertEquals("SYN\tA64\n",Files.readString(p.resolve("syn-masks.txt")));
        assertEquals(5,Files.readAllLines(p.resolve("annotations.txt")).size());
        var audit = Files.readAllLines(p.resolve("membership.tsv"));
        assertTrue(audit.get(1).endsWith("M1,M2,M3a,M3b\t0.00005\t0.00005,0.005"));
        assertTrue(audit.get(2).endsWith("M2,M3a,M3b\t0.005\t0.005"));
        assertTrue(audit.get(3).endsWith("M3b,M4b\t0.0051\tNONE"));
        assertTrue(audit.get(4).contains("M3a,M3b,M4a,M4b"));
        assertTrue(audit.get(6).contains("M3a,M3b,M4a,M4b"));
    }

    @Test void profilesCanChangeAndChromosomesAreSelectable() throws Exception {
        Path p = check(0,"one",ROWS,"hc","vep-high","--chromosome","1","--cadd-cutoff","19");
        var audit = Files.readAllLines(p.resolve("membership.tsv"));
        assertEquals(6,audit.size());
        assertTrue(audit.get(2).contains("\tM2,M4a\t"));
        assertTrue(audit.get(3).contains("\tM3a,M3b,M4b\t"));
        assertFalse(Files.readString(p.resolve("annotations.txt")).contains("v6"));
    }

    @Test void noSilentImputationOrConflictingRecords() throws Exception {
        String missing = ROWS.replace("20 0.5","NA 0.5");
        check(2,"bad",missing,"hc","union");
        Path p = check(0,"partial",missing,"hc","union","--missing-scores","exclude");
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("decisive"));
        check(2,"dup",ROWS+ROWS,"hc","union");
        check(2,"contradiction",ROWS.replace("0 NA LOW","1 HC LOW"),"all","union");
        check(2,"badbins",ROWS,"hc","union","--bins","0.2,0.1");
        check(2,"ambiguous",ROWS,"hc","auto");
        check(2,"locus",ROWS.replace("v6 H","v1 H"),"hc","union");
    }

    @Test void missingInputOrNoSelectedDataSkips() throws Exception {
        check(3,"absent",null,"hc","union");
        check(3,"empty",ROWS,"hc","union","--chromosome","7");
        Path p = check(0,"syn",ROWS.lines().filter(s -> s.startsWith("v5")).findFirst().orElseThrow(),"hc","union");
        assertFalse(Files.exists(p.resolve("masks.txt")));
        assertTrue(Files.exists(p.resolve("syn-masks.txt")));
    }
}
