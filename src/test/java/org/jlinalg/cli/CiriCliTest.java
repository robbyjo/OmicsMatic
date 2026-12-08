/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CiriCliTest {
    @TempDir Path root;
    private static final String ID = "chr1:100|150";
    private static String record(String name, int flag, String contig, int pos, int mapq, String cigar) {
        return String.join("\t", name, "" + flag, contig, "" + pos, "" + mapq, cigar, "*", "0", "0", "*", "*") + "\n";
    }
    private Path write(String name, String text) throws Exception {
        return Files.writeString(root.resolve(name), text);
    }
    private static String header(String contig, int length) {
        return "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:" + contig + "\tLN:" + length + "\n";
    }
    private void fixture() throws Exception {
        write("circles.bed", "chr1\t100\t150\t" + ID + "\t.\t+\n");
        StringBuilder junction = new StringBuilder(header(ID, 102));
        for (String q : List.of("kept", "equal", "linear", "secondary", "no-mate")) {
            junction.append(record(q, 65, ID, 42, 60, "20M"));
            if (!q.equals("no-mate")) junction.append(record(q, 145, ID, 70, 0, "10M"));
        }
        junction.append(record("low", 65, ID, 42, 10, "20M"));
        junction.append(record("low", 145, ID, 70, 60, "10M"));
        write("junction.sam", junction.toString());
        write("genome.sam", header("chr1", 1000)
                + record("equal", 65, "chr1", 10, 60, "5S15M")
                + record("linear", 65, "chr1", 10, 60, "10M")
                + record("secondary", 321, "chr1", 10, 60, "11S9M")
                + record("kept", 65, "chr1", 80, 60, "11S9M")
                + record("support", 65, "chr1", 97, 60, "20M")
                + record("support", 129, "chr1", 140, 60, "20M")
                + record("secondary-forward", 321, "chr1", 140, 60, "20M")
                + record("intron", 65, "chr1", 90, 60, "9M60N13M"));
    }
    private int run(String name, String... extra) {
        List<String> args = new ArrayList<>(List.of("quantify","--circles",root.resolve("circles.bed").toString(),
                "--junction-bam",root.resolve("junction.sam").toString(),"--genome-bam",root.resolve("genome.sam").toString(),
                "--out",root.resolve(name).toString()));
        args.addAll(List.of(extra));
        return CiriCli.run(args.toArray(String[]::new), System.out, System.err);
    }
    @Test void nativeCountsUsePairAndGenomeFiltersAndCollapseFragmentIds() throws Exception {
        fixture();
        assertEquals(0, run("normal"));
        String[] row = Files.readAllLines(root.resolve("normal/junctions.tsv")).get(1).split("\t");
        assertArrayEquals(new String[]{ID, "chr1", "100", "150", "+", "1", "2", "0.5"}, Arrays.copyOf(row, 8));
        assertEquals(2e6 / 6, Double.parseDouble(row[8]), 1e-9);
        assertEquals("true", row[9]);
        assertEquals(List.of("fragment\tcirc_id", "kept\t" + ID), Files.readAllLines(root.resolve("normal/bsj-fragments.tsv")));
        assertEquals(0, run("stranded", "--library-type", "1", "--no-fsj", "true"));
        assertTrue(Files.readString(root.resolve("stranded/junctions.tsv")).contains("\t1\t0\t1.0\t"));
        assertEquals(0, run("opposite", "--library-type", "2"));
        assertTrue(Files.readString(root.resolve("opposite/junctions.tsv")).contains("\t0\t2\t0.0\t"));
        assertTrue(Files.readString(root.resolve("opposite/WARNINGS.md")).contains("No circle"));
    }
    @Test void handleMissingInputsAndMismatchedContigs() throws Exception {
        assertEquals(3, run("skip"));
        assertTrue(Files.readString(root.resolve("skip/WARNINGS.md")).contains("SKIP3"));
        fixture();
        write("genome.sam", header("different", 1000));
        assertEquals(2, run("mismatch"));
        assertTrue(Files.readString(root.resolve("mismatch/WARNINGS.md")).contains("no chromosome names in common"));
        assertFalse(Files.exists(root.resolve("mismatch/junctions.tsv")));
    }
    @Test void sharedForwardMateUsesTheSourceRuntimeCandidateOrder() throws Exception {
        StringBuilder bed = new StringBuilder();
        for (int end = 176; end >= 170; end--)
            bed.append("chr1\t100\t").append(end).append("\tchr1:100|").append(end).append("\t.\t+\n");
        write("circles.bed", bed.toString());
        write("junction.sam", header("chr1:100|176", 154));
        write("genome.sam", header("chr1", 1000) + record("shared", 65, "chr1", 98, 60, "20M"));
        assertEquals(0, run("competing"));
        var rows = Files.readAllLines(root.resolve("competing/junctions.tsv"));
        assertEquals(2, rows.size());
        // Last key in the source's Python 2.7.18 dictionary with PYTHONHASHSEED=0.
        assertTrue(rows.get(1).startsWith("chr1:100|176\t"));
        assertTrue(Files.readString(root.resolve("competing/WARNINGS.md")).contains("1 mates support multiple"));
    }
    @Test void prefixMatchesUpstreamUnanchoredRegex() {
        assertEquals("first_1_extra", CiriJunctions.fragment("first_1_extra/2tail"));
        assertEquals("instrument", CiriJunctions.fragment("instrument-1:barcode"));
        assertEquals("instrument.1", CiriJunctions.fragment("instrument.1"));
    }
}
