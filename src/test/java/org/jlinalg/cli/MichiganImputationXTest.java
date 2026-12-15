/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MichiganImputationXTest {
    @TempDir Path dir;
    static final String HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n";

    private static String row(String chr, int pos) {
        return chr + "\t" + pos + "\t.\tT\tC\t.\tPASS\t.\tGT\t0|1\t.\n";
    }

    private int split(String name, String body, String build) throws Exception {
        Path input = Files.writeString(dir.resolve(name + ".vcf"), HEAD + body);
        return MichiganImputationCli.run(new String[]{"split-x", "--vcf", input.toString(), "--build",
                build, "--out", dir.resolve(name).toString()}, System.out, System.err);
    }

    private int join(String name, Path a, Path b) {
        return MichiganImputationCli.run(new String[]{"join-x", "--par", a.toString(), "--nonpar",
                b.toString(), "--build", "hg19", "--out", dir.resolve(name).toString()}, System.out, System.err);
    }

    @Test void inclusiveBoundsAndDifferentAllelesAreLossless() throws Exception {
        String p1 = row("XY",60001) + row("25",2699520);
        String p2 = row("chrX",154931044) + row("X",155260560);
        String mid = row("X",2699521) + row("X",2699521).replace("\tC\t","\tG\t") + row("23",154931043);
        String original = row("X",60000) + p1 + mid + p2 + row("X",155260561);
        assertEquals(0, split("ok", original, "hg19"));
        Path a = dir.resolve("ok/par.vcf"), b = dir.resolve("ok/nonpar.vcf");
        assertEquals(HEAD + p1 + p2, Files.readString(a));
        assertEquals(HEAD + row("X",60000) + mid + row("X",155260561), Files.readString(b));
        assertEquals(0, join("back", a, b));
        assertEquals(HEAD + original, Files.readString(dir.resolve("back/joined.vcf")));
        assertTrue(Files.readString(dir.resolve("back/summary.tsv")).contains("NONPAR\t5"));
        assertEquals(2, join("wrong", b, a));
        assertFalse(Files.exists(dir.resolve("wrong/joined.vcf")));
        Files.writeString(a, Files.readString(a).replace("\tA\tB\n","\tB\tA\n"));
        assertEquals(2, join("samples", a, b));
    }

    @Test void rejectWrongBuildChromosomeOrderWidthAndDuplicates() throws Exception {
        int i = 0;
        for (String body : List.of(row("Y",60001), row("25",3000000), row("chrX",155270561),
                row("X",6) + row("X",2), row("X",7) + row("X",7),
                row("X",5).replace("\t.\n","\n"))) {
            String name = "bad" + i++;
            assertEquals(2, split(name, body, "hg19"));
            assertFalse(Files.exists(dir.resolve(name + "/par.vcf")));
            assertTrue(Files.readString(dir.resolve(name + "/WARNINGS.md")).contains("FAIL2"));
        }
        assertEquals(2, split("assembly", row("X",7), "hg38"));
        assertEquals(0, split("sparse", row("X",7), "hg19"));
        assertTrue(Files.readString(dir.resolve("sparse/WARNINGS.md")).contains("No PAR2"));
    }
}
