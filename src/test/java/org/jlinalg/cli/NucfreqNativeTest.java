/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.w3c.dom.Element;
import javax.xml.parsers.DocumentBuilderFactory;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import static org.junit.jupiter.api.Assertions.*;

class NucfreqNativeTest {
    @TempDir Path temp;

    private static SAMRecord record(SAMFileHeader header,String name,int pos,String cigar,String sequence,int flag) {
        var r = new SAMRecord(header);
        r.setReadName(name);
        r.setReferenceName("human");
        r.setAlignmentStart(pos);
        r.setCigarString(cigar);
        r.setReadString(sequence);
        r.setFlags(flag);
        r.setMappingQuality(0);
        return r;
    }

    private Path bam(boolean indexed) {
        var h = new SAMFileHeader();
        h.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        h.addSequence(new SAMSequenceRecord("human",100));
        h.addSequence(new SAMSequenceRecord("empty",10));
        Path f = temp.resolve("reads.bam");
        try (var out = new SAMFileWriterFactory().setCreateIndex(indexed).makeBAMWriter(h,true,f.toFile())) {
            for (int i = 0; i < 5; i++) {
                var r = record(h,"r"+i,10,"3M",List.of("ACG","CAT","CAG","AAN","AAN").get(i),
                        new int[]{0,256,512,1024,2048}[i]);
                r.setBaseQualities(new byte[]{0,0,0});
                out.addAlignment(r);
            }
        }
        return f;
    }

    private Map<String,Object> run(Path f,Map<String,String> opts,Path out,List<String> warnings) throws Exception {
        var options = new HashMap<>(opts);
        options.put("input",f.toString());
        var manifest = new HashMap<String,Object>();
        Files.createDirectory(out);
        NucfreqNative.run("count",options,out,manifest,warnings);
        return manifest;
    }

    @Test void ranksEveryMappedFlagAndUsesLiteralZeroWidthOutputCoordinates() throws Exception {
        Path dir = temp.resolve("out");
        var m = run(bam(true),Map.of("regions","human:8-13"),dir,new ArrayList<>());
        assertEquals(List.of("#contig\tstart\tend\tfirst\tsecond","human\t9\t9\t3\t2"),Files.readAllLines(dir.resolve("discordant.bed")));
        var rows = Files.readAllLines(dir.resolve("counts.tsv"));
        assertEquals("0\thuman\t9\t3\t2\t0\t0\t3\t2\t0\t0",rows.get(2));
        assertEquals("0\thuman\t11\t0\t0\t2\t1\t2\t1\t0\t0",rows.get(4));
        assertEquals(5L,m.get("positions"));
        assertEquals(1L,m.get("discordant_rows"));
        var doc = DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(dir.resolve("nucleotide-frequencies.svg").toFile());
        Element image = (Element) doc.getElementsByTagName("image").item(0);
        assertTrue(image.getAttribute("href").startsWith("data:image/png;base64,"));
    }

    @Test void explicitRegionsPrecedeBedAndKeepOverlapsAndClippedZeroes() throws Exception {
        var bed = temp.resolve("regions.bed");
        Files.writeString(bed,"# reference order\nempty\t8\t15\nhuman\t10\t12\n");
        Path dir = temp.resolve("out");
        var warnings = new ArrayList<String>();
        var m = run(bam(true),Map.of("regions","human:9-12","bed",bed.toString(),"minobed","0","zerostart","true"),dir,warnings);
        assertEquals(7L,m.get("positions"));
        assertEquals(7L,m.get("discordant_rows"));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("Clipped")));
        var rows = Files.readAllLines(dir.resolve("counts.tsv"));
        assertTrue(rows.get(4).startsWith("1\tempty\t8\t0\t0\t0\t0\t"));
        assertTrue(rows.get(6).startsWith("2\thuman\t10\t"));
    }

    @Test void inferredSpanUsesObservedReferencesAndNoHitIsExplicit() throws Exception {
        Path f = bam(true);
        var warnings = new ArrayList<String>();
        var a = run(f,Map.of("minobed","20"),temp.resolve("a"),warnings);
        assertEquals(3L,a.get("positions"));
        assertEquals(0L,a.get("discordant_rows"));
        assertTrue(warnings.getFirst().contains("No position"));
        var b = run(f,Map.of("all","true"),temp.resolve("b"),new ArrayList<>());
        assertEquals(100L,b.get("positions"));
    }

    @Test void paddedQueryUsesPysamCursorAndStopsBeforeUndefinedOffsets() throws Exception {
        var h = new SAMFileHeader();
        h.addSequence(new SAMSequenceRecord("human",100));
        var padded = record(h,"padded",11,"2M1P2M1S","ACGTA",0);
        long[][] counts = new long[4][4];
        NucfreqNative.add(padded,10,14,counts);
        assertArrayEquals(new long[]{1,0,0,1},counts[0]);
        assertArrayEquals(new long[]{0,0,1,0},counts[3]);
        var shortSequence = record(h,"overrun",11,"2M1P2M","ACGT",0);
        long[][] terminal = new long[4][4];
        NucfreqNative.add(shortSequence,10,14,terminal);
        for (long[] row : terminal) assertEquals(0,row[3]);
        var beyond = record(h,"beyond",11,"2M2P2M","ACGT",0);
        assertThrows(IOException.class,() -> NucfreqNative.add(beyond,10,14,new long[4][4]));
    }

    @Test void missingIndexIsActionableAndInvalidIntervalsFail() throws Exception {
        Path f = bam(false);
        assertThrows(VariantScoreAnalysis.Unavailable.class,() -> run(f,Map.of(),temp.resolve("a"),new ArrayList<>()));
        Files.delete(f);
        bam(true);
        for (String region : List.of("human:100-101","absent:0-5","human:9-8","human:1"))
            assertThrows(IOException.class,() -> run(f,Map.of("regions",region),Files.createTempDirectory(temp,"region").resolve("out"),new ArrayList<>()));
    }
}
