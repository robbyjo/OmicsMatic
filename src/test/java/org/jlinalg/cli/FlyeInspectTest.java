/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FlyeInspectTest {
    private static final String MODERN = "#seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\talt_group\tgraph_path\n";
    private static final String LEGACY = "seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\tgraph_path\n";
    @TempDir Path dir;

    private int inspect(String folder, String text, Path fasta) throws Exception {
        Path info = Files.writeString(dir.resolve(folder + ".txt"), text);
        var args = new ArrayList<>(List.of("inspect", "--info", info.toString(), "--out", dir.resolve(folder).toString()));
        if (fasta != null) args.addAll(List.of("--assembly", fasta.toString()));
        return FlyeInspect.run(args.toArray(String[]::new), System.out, System.err);
    }

    @Test void graphAnnotationsAndStrictHalfAreRetained() throws Exception {
        String info = MODERN + "scaffold_2\t10\t8\tN\tN\t1\t*\t*,4,-5,??,-2,*\n"
                + "contig_8\t6\t1\tY\tY\t2\t0\t8,-8\ncontig_7\t4\t2\tN\tN\t1\t0\t7\n";
        assertEquals(0, inspect("report", info, null));
        assertEquals("3\t20\t10\t6\t4\t1\t4\t6\t1\t1\t2\t1", Files.readAllLines(dir.resolve("report/summary.tsv")).get(1));
        assertEquals("scaffold_2\t10\t8\tfalse\tfalse\t1\t*\t*,4,-5,??,-2,*\t3\t1\ttrue\ttrue",
                Files.readAllLines(dir.resolve("report/fragments.tsv")).get(1));
    }

    @Test void genuineLegacyFlagsAndUnmeasuredAlternativeGroup() throws Exception {
        String info = LEGACY + "ctg_1\t4\t5\t+\t-\t1\t1\nctg_2\t2\t2\t-\t+\t2\t-2,*\n";
        Path fasta = dir.resolve("out.fa.gz");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(fasta))) {
            gzip.write(">ctg_2 description\nnn\n>ctg_1\naC\ngT\n".getBytes(StandardCharsets.UTF_8));
        }
        assertEquals(0, inspect("legacy", info, fasta));
        assertEquals("2\t6\t4\t4\t4\t0\t2\t2\t1\t1\tNA\tNA", Files.readAllLines(dir.resolve("legacy/summary.tsv")).get(1));
    }

    @Test void rejectsMissingAddedDuplicateAndLengthDiscordantFasta() throws Exception {
        String info = MODERN + "a\t4\t0\tN\tN\t1\t*\t*,1\nb\t2\t2\tN\tN\t1\t*\t2\n";
        List<String> bad = List.of(">b\nCC\n", ">a\nAAAA\n>b\nCC\n>c\nN\n",
                ">a\nAAAA\n>b\nCC\n>b\nCC\n", ">a\nAAA\n>b\nCC\n", ">a\nAAA!\n>b\nCC\n");
        for (int i = 0; i < bad.size(); i++) {
            assertEquals(2, inspect("bad" + i, info, Files.writeString(dir.resolve("bad.fa"), bad.get(i))));
            assertFalse(Files.exists(dir.resolve("bad" + i + "/fragments.tsv")));
        }
    }

    @Test void malformedPathsAndMismatchedSchemasFail() throws Exception {
        for (String path : List.of("1,??", "??,2", "*,*,1", "1,??,??,2", "2,3,*,-4", "-0", "*", "1,,2")) {
            assertEquals(2, inspect("p" + Math.abs(path.hashCode()), MODERN + "s\t1\t2\tN\tN\t1\t*\t" + path + "\n", null));
        }
        assertEquals(2, inspect("flags", MODERN + "s\t1\t2\t+\t-\t1\t*\t1\n", null));
        assertEquals(2, inspect("intermediate", "#seq_name\tlength\tcoverage\ns\t4\t5\n", null));
    }

    @Test void duplicateRowsFailAndHeaderAloneIsAnExplicitSkip() throws Exception {
        String row = "s\t1\t2\tN\tN\t1\t*\t1\n";
        assertEquals(2, inspect("dup", MODERN + row + row, null));
        assertEquals(3, inspect("empty", LEGACY, null));
        assertFalse(Files.exists(dir.resolve("empty/summary.tsv")));
    }
}
