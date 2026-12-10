/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MoscoverPanelTest {
    @TempDir Path dir;

    private Path file(String name, String text) throws IOException {
        return Files.writeString(dir.resolve(name), text);
    }

    private int run(String... args) {
        try (var quiet = new PrintStream(OutputStream.nullOutputStream())) {
            return MoscoverCli.run(args, quiet, quiet);
        }
    }

    private static String gene(String name, int start, int end, String biotype) {
        return "Y\tens\tgene\t" + start + "\t" + end + "\t.\t+\t.\tgene_name \"" + name
                + "\"; gene_biotype \"" + biotype + "\";\n";
    }

    @Test void selectsBothEndpointsInUnionIncludingEndpointsInDifferentGenes() throws IOException {
        var gtf = file("regions.gtf", gene("SRY", 3000000, 3000020, "protein_coding")
                + gene("KDM5D", 4000000, 4000020, "protein_coding")
                + gene("ZFY", 2781479, 2781500, "protein_coding")
                + gene("DDX3Y", 56887890, 56887903, "protein_coding")
                + gene("UTY", 3500000, 3500020, "lncRNA")
                + gene("OTHER", 3600000, 3600020, "protein_coding"));
        var bed = file("capture.bed", "chrY\t3000000\t3000020\nchrY\t3000019\t4000000\nchrY\t3100000\t4000000\n"
                + "chrY\t2781481\t2781491\nchrY\t56887891\t56887900\nchrY\t3500001\t3500005\nchrY\t3600001\t3600005\n");
        var out = dir.resolve("selected");
        assertEquals(0, run("select-targets", "--capture", bed.toString(), "--gtf", gtf.toString(), "--out", out.toString()));
        assertEquals(List.of("chrY\t3000000\t3000020", "chrY\t3000019\t4000000"), Files.readAllLines(out.resolve("targets.bed")));
        assertEquals(3, Files.readAllLines(out.resolve("genes.tsv")).size());
    }

    @Test void matchesHistoricalQuotedMcaAndRRowNamedTargetFormats() throws IOException {
        String seq = "AACCGGTT".repeat(6);
        var reference = file("genome.fa", ">chr1\n" + seq + "\n>chrY\n" + seq + "\n");
        file("genome.fa.fai", "chr1\t48\t6\t48\t49\nchrY\t48\t61\t48\t49\n");
        var mca = file("mca.tsv", "\"CHR\"\t\"start\"\t\"end\"\t\"n_gain\"\t\"n_loss\"\n"
                + "\"chr1\"\t1\t4\t0\t1\n\"chr1\"\t2\t6\t10\t10\n\"chr1\"\t8\t14\t1\t0\n"
                + "\"chr1\"\t30\t34\t0\t11\n\"chr1\"\t30\t36\t11\t0\n\"chr1\"\t32\t38\tNA\t0\n"
                + "\"chrY\"\t25\t34\t0\t0\n\"chrX\"\t25\t34\t0\t0\n");
        var targets = file("targets.tsv", "V1\tV2\tV3\n97\tchrY\t1\t4\n101\tchrY\t2\t6\n110\tchrY\t8\t14\n");
        var out = dir.resolve("panel");
        assertEquals(0, run("match-controls", "--targets", targets.toString(), "--candidates", mca.toString(),
                "--reference", reference.toString(), "--out", out.toString()));
        var groups = Files.readAllLines(out.resolve("groups.bed"));
        assertEquals(6, groups.size());
        var controlGroups = new TreeSet<String>();
        var targetGroups = new TreeSet<String>();
        for (String row : groups) {
            String[] cells = row.split("\t", -1);
            assertEquals(5, cells.length);
            assertEquals(cells[0].equals("chrY") ? "1" : "0", cells[3]);
            assertTrue(Integer.parseInt(cells[4]) > 0);
            (cells[0].equals("chrY") ? targetGroups : controlGroups).add(cells[4]);
        }
        assertEquals(3, controlGroups.size());
        assertEquals(targetGroups, controlGroups);
        assertEquals(6, Files.readAllLines(out.resolve("regions.bed")).size());
        assertEquals(7, Files.readAllLines(out.resolve("matching.tsv")).size());
    }

    @Test void invalidCaptureCoordinatesFailAndMissingIndexSkips() throws IOException {
        var gtf = file("valid.gtf", gene("SRY", 3000000, 3000020, "protein_coding"));
        var bad = file("bad.bed", "chrY\t3000010\t3000009\n");
        var out = dir.resolve("failure");
        assertEquals(2, run("select-targets", "--capture", bad.toString(), "--gtf", gtf.toString(), "--out", out.toString()));
        assertFalse(Files.exists(out.resolve("targets.bed")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Invalid interval"));
        var fasta = file("unindexed.fa", ">chrY\nACGG\n");
        var skipped = dir.resolve("unavailable");
        assertEquals(3, run("match-controls", "--targets", bad.toString(), "--candidates", bad.toString(),
                "--reference", fasta.toString(), "--out", skipped.toString()));
        assertTrue(Files.readString(skipped.resolve("WARNINGS.md")).contains("FASTA index"));
        assertFalse(Files.exists(skipped.resolve("groups.bed")));
        assertEquals(0, run("select-targets", "--help", "--no-config", "--no-log"));
    }
}
