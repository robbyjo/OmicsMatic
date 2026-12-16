/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.StringWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import static org.junit.jupiter.api.Assertions.*;

class LocusZoomTracksTest {
    @TempDir Path temp;

    @Test void clipsRefFlatAndIntervalRatesOnInclusiveRegion() throws Exception {
        Path genes = temp.resolve("refFlat.tsv");
        Files.writeString(genes, "A&B\tNM1\tchr1\t-\t8\t22\t10\t20\t2\t8,18,\t12,22,\n"
                + "outside\tNM2\tchr1\t+\t20\t30\t20\t30\t1\t20,\t30,\n");
        Path rates = temp.resolve("map.tsv");
        Files.writeString(rates, "chrom\tchromStart\tchromEnd\tvalue\nchr1\t18\t20\t0.0\n1\t9\t11\t4.5\n");
        var tracks = LocusZoomTracks.load(Map.of("genes", genes.toString(), "recombination", rates.toString()), "1", 10, 20);
        tracks.export(temp);
        assertEquals("A&B\tNM1\t1\t-\t9\t22\t10\t20\t9-12,19-22", Files.readAllLines(temp.resolve("genes.tsv")).get(1));
        assertEquals(List.of("1\t10\t11\t10\t11\t4.5","1\t19\t20\t19\t20\t0.0"),
                Files.readAllLines(temp.resolve("recombination.tsv")).subList(1,3));
        var svg = new StringWriter();
        tracks.paint(svg,90,940,475);
        assertTrue(svg.toString().contains("A&amp;B"));
        assertTrue(svg.toString().contains("M90 503H175.0M855 558H940.0"));
        assertEquals(4, svg.toString().split("<rect ", -1).length - 1);
    }

    @Test void handlesSingleBaseRegionAndOverlappingRates() throws Exception {
        Path rates = temp.resolve("recomb.tsv");
        Files.writeString(rates, "chr\tpos\trecomb\tcm_pos\n1\t10\t0\t2.4\n");
        var tracks = LocusZoomTracks.load(Map.of("recombination",rates.toString()),"chr1",10,10);
        var out = new StringWriter();
        tracks.paint(out,90,940,475);
        assertTrue(out.toString().contains("cx=\"515\""));
        Files.writeString(rates, "chr\tpos\trecomb\n1\t10\t0\nchr1\t10\t0\n");
        assertThrows(IllegalArgumentException.class, () -> LocusZoomTracks.load(Map.of("recombination",rates.toString()),"1",10,10));
        Files.writeString(rates, "chrom\tchromStart\tchromEnd\tvalue\nchr1\t9\t11\t2\nchr1\t10\t12\t3\n");
        assertThrows(IllegalArgumentException.class, () -> LocusZoomTracks.load(Map.of("recombination",rates.toString()),"1",10,11));
    }

    @Test void adjacentBedIntervalsChangeVerticallyAtTheBoundary() throws Exception {
        Path rates = temp.resolve("rates.tsv");
        Files.writeString(rates,"chrom\tchromStart\tchromEnd\tvalue\n1\t9\t11\t2\n1\t11\t13\t0\n");
        var tracks = LocusZoomTracks.load(Map.of("recombination",rates.toString()),"1",10,13);
        var out = new StringWriter();
        tracks.paint(out,90,940,475);
        assertTrue(out.toString().contains("H373.0H657V558H940.0"));
    }

    @Test void labelsEmptyRegionsAndRejectsOverlappingExons() throws Exception {
        Path genes = temp.resolve("refFlat.tsv");
        Files.writeString(genes,"geneName\tname\tchrom\tstrand\ttxStart\ttxEnd\tcdsStart\tcdsEnd\texonCount\texonStarts\texonEnds\n");
        var tracks = LocusZoomTracks.load(Map.of("genes",genes.toString()),"1",100,110);
        var out = new StringWriter();
        tracks.paint(out,90,940,475);
        assertTrue(out.toString().contains("No transcripts in this interval"));
        Files.writeString(genes,"GENE\tNM1\tchr1\t-\t92\t110\t92\t110\t2\t92,100,\t104,110,\n");
        assertThrows(IllegalArgumentException.class, () -> LocusZoomTracks.load(Map.of("genes",genes.toString()),"1",100,110));
    }
}
