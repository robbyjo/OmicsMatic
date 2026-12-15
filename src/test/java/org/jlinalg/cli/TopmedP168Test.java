/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class TopmedP168Test {
    @TempDir Path dir;

    private int run(String out, String... ds) throws Exception {
        StringBuilder v = new StringBuilder("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n");
        int i = 0;
        for (String d : ds) v.append("chr1\t").append(++i)
                .append("\t.\tA\tG\t.\tPASS\tAC=1\tGT:DS\t0/0:").append(d)
                .append(i <= 2 ? "\t0/0\n" : "\t1/1:2\n");
        Path f = Files.writeString(dir.resolve(out + ".vcf"), v);
        return TopmedImputationCli.run(new String[]{"hardcall-p168","--vcf",f.toString(),
                "--out",dir.resolve(out).toString()},System.out,System.err);
    }

    @Test void boundariesAndTenPercentAreInclusive() throws Exception {
        assertEquals(0, run("ok","0",".1",".9","1.1","1.9","2",".1001","0","1","2"));
        assertEquals(List.of("sample\tvariants\tcalled\tmissing\tretained","A\t10\t9\t1\ttrue",
                "B\t10\t8\t2\tfalse"), Files.readAllLines(dir.resolve("ok/samples.tsv")));
        var lines = Files.readAllLines(dir.resolve("ok/hardcalls.vcf"));
        assertTrue(lines.get(2).endsWith("\tFORMAT\tA"));
        assertEquals(List.of("0/0","0/0","0/1","0/1","1/1","1/1","./.","0/0","0/1","1/1"),
                lines.stream().skip(3).map(l -> l.split("\t")[9]).toList());
        assertTrue(lines.stream().skip(3).allMatch(l -> l.contains("\tPASS\t.\tGT\t")));
    }

    @Test void noPassingSamplesAndInvalidDosages() throws Exception {
        assertEquals(0,run("none",".",".89","1.11","1.899"));
        assertTrue(Files.readString(dir.resolve("none/WARNINGS.md")).contains("No samples"));
        assertFalse(Files.exists(dir.resolve("none/hardcalls.vcf")));
        for (String ds : List.of("NaN","2.01","-1","1,1")) {
            assertEquals(2,run("bad" + ds,ds));
            assertFalse(Files.exists(dir.resolve("bad" + ds + "/samples.tsv")));
        }
    }
}
