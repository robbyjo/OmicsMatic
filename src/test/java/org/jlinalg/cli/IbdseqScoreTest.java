/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IbdseqScoreTest {
    @TempDir Path root;
    private String row(String chrom, int pos, String alt, String samples) {
        return chrom + "\t" + pos + "\tm" + pos + "\tA\t" + alt + "\t.\tPASS\t.\tGT\t" + samples + "\n";
    }
    private void inputs() throws Exception {
        String columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\n";
        String repeated = "0/0\t1/1\t1/0\t0/1";
        Files.writeString(root.resolve("genotypes.vcf"), "##fileformat=VCFv4.1\n" + columns
                + row("1", 10, "G", repeated) + row("1", 20, "G", repeated)
                + row("1", 30, "G,T", "0|1\t2/2\t2/.\t./.")
                + row("1", 40, "G", "0/0\t0/0\t0/1\t0/0")
                + row("2", 80, "G", repeated) + row("2", 90, "G", repeated));
        Files.writeString(root.resolve("pairs.tsv"), "sample1\tsample2\nA\tB\nC\tC\nA\tA\nC\tD\n");
    }
    private int run(String dir, String... flags) {
        var args = new ArrayList<>(List.of("ibdseq", "score", "--vcf", root.resolve("genotypes.vcf").toString(),
                "--pairs", root.resolve("pairs.tsv").toString(), "--out", root.resolve(dir).toString(), "--no-config"));
        args.addAll(List.of(flags));
        return JLinAlgCli.run(args.toArray(String[]::new), System.out, System.err);
    }
    private List<String[]> rows(String name) throws Exception {
        return Files.readAllLines(root.resolve(name)).stream().skip(1).map(l -> l.split("\t", -1)).toList();
    }
    @Test void ldExclusionsKeepOppositeHomozygotesAndHbdHeterozygotes() throws Exception {
        inputs();
        assertEquals(0, run("trace"));
        var rows = rows("trace/markers.tsv");
        assertTrue(rows.stream().noneMatch(r -> r[3].equals("2") || r[4].equals("40")));
        var duplicate = rows.stream().filter(r -> r[4].equals("20")).toList();
        assertEquals(4, duplicate.size());
        for (var r : duplicate) {
            assertEquals("true", r[15]);
            boolean discordant = r[0].equals("A") && r[1].equals("B") || r[0].equals("C") && r[1].equals("C");
            assertEquals(discordant ? "discordant_at_ld_exclusion" : "ld_excluded", r[16]);
            assertEquals(discordant ? Double.parseDouble(r[17]) : 0, Double.parseDouble(r[18]));
        }
    }
    @Test void partiallyCalledAllelesContributeToPanelFrequencyButMissingDosesScoreZero() throws Exception {
        inputs();
        Files.writeString(root.resolve("genotypes.vcf"), Files.readString(root.resolve("genotypes.vcf"))
                .replace("0|1\t2/2\t2/.\t./.", "0|1\t2/2\t0/.\t./."));
        assertEquals(0, run("multi", "--r2-window", "0"));
        var tri = rows("multi/markers.tsv").stream().filter(r -> r[4].equals("30")).toList();
        assertEquals(4, tri.size());
        for (var r : tri) {
            assertEquals("2", r[8]); assertEquals("T", r[9]);
            assertEquals("2", r[10]); assertEquals("5", r[11]); assertEquals("0.4", r[12]);
            if (r[0].equals("C")) { assertEquals("-1", r[13]); assertEquals("0.0", r[18]); }
        }
    }
    @Test void regionAndTrimUseFloatPeakAndInclusiveEndpoints() throws Exception {
        inputs();
        String vcf = Files.readString(root.resolve("genotypes.vcf"));
        vcf = vcf.substring(0, vcf.indexOf("1\t10\t"));
        for (int pos = 10; pos <= 80; pos += 10) vcf += row("2", pos, "G", "1/1\t1/1\t0/0\t0/0");
        Files.writeString(root.resolve("genotypes.vcf"), vcf);
        assertEquals(0, run("trim", "--chrom", "2:20-70", "--r2-window", "0", "--ibd-lod", "0.2", "--ibd-trim", "0.5"));
        var ibd = rows("trim/segments.tsv").stream().filter(r -> r[0].equals("A") && r[1].equals("B")).findFirst().orElseThrow();
        assertEquals("30", ibd[4]); assertEquals("60", ibd[5]);
        assertEquals("20", ibd[7]); assertEquals("70", ibd[8]);
        assertTrue(Float.parseFloat(ibd[6]) > 1.7);
    }
    @Test void failedOrMissingInputsDoNotEmitScientificTables() throws Exception {
        assertEquals(3, run("skip"));
        inputs();
        Files.writeString(root.resolve("pairs.tsv"), "sample1\tsample2\nA\tMISSING\n");
        assertEquals(2, run("fail"));
        assertTrue(Files.readString(root.resolve("fail/WARNINGS.md")).contains("absent from the retained VCF"));
        assertFalse(Files.exists(root.resolve("fail/markers.tsv")));
    }
}
