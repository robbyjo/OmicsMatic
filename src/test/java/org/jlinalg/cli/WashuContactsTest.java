/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.omics.contact.JuicerHic8;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class WashuContactsTest {
    @TempDir Path tmp;

    @Test void choosesFirstEquidistantAndUsesStrictFiftyBinBoundary() throws Exception {
        var bins = List.of(100, 50, 10);
        assertEquals(100, WashuContacts.resolution(bins, "75", 1));
        assertEquals(50, WashuContacts.resolution(bins, "auto", 5000));
        assertEquals(100, WashuContacts.resolution(bins, "auto", 5001));
        assertEquals(10, WashuContacts.resolution(bins, "auto", 50));
    }

    @Test void fetchesMirroredBlocksOnceInBrowserTraversalOrder() {
        var blocks = List.of(10, 5, 0, 9, 4, 8).stream().map(n -> new JuicerHic8.Block(n, 100, 1)).toList();
        var zoom = new JuicerHic8.Zoom(1, 1, "BP", 0, 0, 0, 0, 0, 10, 2, 4, blocks);
        var span = new WashuRegion("1", 0, 60);
        assertEquals(List.of(0,4,8,5,9,10), WashuContacts.selectedBlocks(zoom, span, span)
                .stream().map(JuicerHic8.Block::number).toList());
        var partial = new WashuRegion("1", 0, 21);
        assertEquals(List.of(0), WashuContacts.selectedBlocks(zoom, partial, partial)
                .stream().map(JuicerHic8.Block::number).toList());
    }

    @Test void verifiesCompleteHumanChromosomesWhenTheHeaderIsAnInternalFilename() throws Exception {
        int[] hg38 = {248956422,242193529,198295559,190214555,181538259,170805979,159345973,145138636,
                138394717,133797422,135086622,133275309,114364328,107043718,101991189,90338345,83257441,
                80373285,58617616,64444167,46709983,50818468,156040895,57227415};
        var chromosomes = new ArrayList<JuicerHic8.Chromosome>();
        for (int i = 0; i < hg38.length; i++) {
            String label = i == 22 ? "X" : i == 23 ? "Y" : Integer.toString(i + 1);
            chromosomes.add(new JuicerHic8.Chromosome(i + 1, "chr" + label, hg38[i]));
        }
        String header = "/workflow/4DNFI823LSII.chrom.sizes";
        var result = WashuContactsAssembly.verify(header, chromosomes, "GRCh38");
        assertEquals("hg38", result.get("genome"));
        assertEquals(header, result.get("hic_genome_header"));
        assertThrows(java.io.IOException.class, () -> WashuContactsAssembly.verify(header, chromosomes, "hg19"));
        chromosomes.set(0, new JuicerHic8.Chromosome(1, "chr1", 248956421));
        assertThrows(java.io.IOException.class, () -> WashuContactsAssembly.verify(header, chromosomes, "hg38"));
    }

    @Test void indexedFetchCapsOverlappingAnchorsBeforeParsingMalformedMates() throws Exception {
        Path input = tmp.resolve("links.bed");
        try (var out = Files.newBufferedWriter(input)) {
            out.write("chr1\t0\t100\tchr2:2-3,100\n");
            for (int i = 0; i <= 100_000; i++) {
                String mate = i == 1 || i == 2 ? "invalid" : "chr2:2-3," + i;
                out.write("chr1\t100\t101\t" + mate + "\n");
            }
            out.write("chr1\t101\t110\tchr2:2-3,200\n");
        }
        Path hub = Files.createDirectory(tmp.resolve("hub"));
        WashuPrepareHub.run(Map.of("genome","hg38","bed",input.toString(),"type","longrange","name","links"),hub);
        Path indexed;
        try (var files = Files.walk(hub)) { indexed = files.filter(f -> f.toString().endsWith(".gz")).findFirst().orElseThrow(); }
        Path out = Files.createDirectory(tmp.resolve("indexed"));
        var report = WashuContacts.run("longrange", Map.of("bed",indexed.toString(),"index",indexed+".tbi","region","chr1:101-101"),out);
        assertEquals(100001L, report.get("candidate_rows"));
        assertEquals(100000L, report.get("selected_rows"));
        assertEquals(1L, report.get("malformed_mates"));
        assertEquals(99999L, report.get("records"));
        try (var lines = Files.newBufferedReader(out.resolve("contacts.tsv"))) {
            assertEquals(WashuContacts.HEADER.stripTrailing(),lines.readLine());
            assertTrue(lines.readLine().endsWith("\t0.0"));
            assertTrue(lines.readLine().endsWith("\t3.0"));
        }
    }

    @Test void textIndexYieldsCoarseBinsFirstWithBothSignsAndDuplicateRecords() throws Exception {
        Path bed = tmp.resolve("input.bed");
        Files.writeString(bed, """
                chr1	3000	3030	chr3:5-10,-5e-2
                chr1	0	20000	chr2:20-23,5
                chr1	3000	3030	chr3:5-10,-5e-2
                chr1	3333	3344	bad
                chr1	30000	30100	chr2:4-5,5
                chr2	10	20	chr1:10-20,3
                """);
        Path out = Files.createDirectory(tmp.resolve("result"));
        var data = WashuContacts.run("longrange", Map.of("bed", bed.toString(), "region", "chr1:11-100", "genome", "GRCh38"), out);
        assertEquals(3L, data.get("records"));
        assertEquals(2L, data.get("outside_viewport"));
        assertEquals(1L, data.get("malformed_mates"));
        assertEquals("hg38", data.get("declared_genome"));
        assertEquals(List.of(WashuContacts.HEADER.stripTrailing(), "chr1\t0\t20000\tchr2\t20\t23\t5.0",
                "chr1\t3000\t3030\tchr3\t5\t10\t-0.05", "chr1\t3000\t3030\tchr3\t5\t10\t-0.05"),
                Files.readAllLines(out.resolve("contacts.tsv")));
    }
}
