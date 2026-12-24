/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class SiriAnnotationTest {
    @TempDir Path dir;

    private static String exon(String gene, String transcript, String strand, int start, int end) {
        return "chr1\tref\texon\t" + start + "\t" + end + "\t.\t" + strand + "\t.\tgene_id \"" + gene
                + "\"; transcript_id \"" + transcript + "\";\n";
    }

    private static String intron(String gene, String transcript, String strand, int start, int end) {
        return exon(gene,transcript,strand,start-5,start-1) + exon(gene,transcript,strand,end+1,end+5);
    }

    private List<SiriAnnotation.Intron> read(String gtf, boolean unstranded) throws IOException {
        return SiriAnnotation.read(Files.writeString(dir.resolve("input.gtf"), gtf), unstranded);
    }

    @Test void preserveTranscriptOrderThenGenomicOrderAcrossStrandsAndGzip() throws Exception {
        String text = "# annotation\n" + exon("g1","b","-",501,550)
                + exon("g2","d","+",1001,1300).replace("\texon\t", "\ttranscript\t")
                + intron("g3","c","+",701,800) + exon("g1","b","-",301,350)
                + intron("g2","d","+",1101,1200) + exon("g1","b","-",401,450);
        var rows = read(text,false);
        assertEquals(List.of("chr1_351_400_-","chr1_451_500_-","chr1_1101_1200_+","chr1_701_800_+"),
                rows.stream().map(SiriAnnotation.Intron::id).toList());
        assertTrue(rows.stream().allMatch(r -> r.type().equals("U") && !r.annotated()));
        Path compressed = dir.resolve("input.gtf.gz");
        try (var gz = new GZIPOutputStream(Files.newOutputStream(compressed))) {
            gz.write(text.getBytes(UTF_8));
        }
        assertEquals(rows,SiriAnnotation.read(compressed,false));
    }

    @Test void exonCoveringAndPartialOverlapHaveDifferentSemantics() throws Exception {
        String base = intron("g","t","+",101,200);
        var covered = read(base + exon("g","a","+",100,201),false).get(0);
        assertTrue(covered.annotated());
        assertEquals("U",covered.type());
        for (int[] span : new int[][]{{101,201},{99,200},{101,200}}) {
            var exact = read(base + exon("g","b","+",span[0],span[1]),false).get(0);
            assertTrue(exact.annotated());
            assertEquals("E",exact.type());
        }
        for (int[] span : new int[][]{{95,101},{200,205},{150,151}}) {
            var partial = read(base + exon("other","b","+",span[0],span[1]),false).get(0);
            assertFalse(partial.annotated());
            assertEquals("E",partial.type());
        }
        var differentGene = read(base + exon("other","b","+",99,201),false).get(0);
        assertFalse(differentGene.annotated());
        assertEquals("U",differentGene.type());
    }

    @Test void nestedEventsUseAllPreviousEndsAndDoNotCountIdenticalIntronsTwice() throws Exception {
        String text = intron("g","outer","+",101,500)
                + intron("g","copy","+",101,500)
                + intron("g","left","+",151,199)
                + intron("g","right","+",271,299)
                + intron("g","next","+",601,650)
                + intron("g","next_copy","+",601,650);
        var rows = read(text,false);
        assertEquals(List.of("EI","I","I","U"),rows.stream().map(SiriAnnotation.Intron::type).toList());
        assertTrue(rows.stream().allMatch(r -> r.genes().equals("g") && r.strands().equals("+")));
    }

    @Test void unstrandedGroupsShareCoordinatesButRetainPerGeneAnnotation() throws Exception {
        String text = intron("g1","a","-",91,200) + intron("g1","b","-",91,200)
                + intron("g2","c","+",91,200) + intron("g3","d","+",91,200)
                + exon("g2","e","+",70,220);
        var separate = read(text,false);
        assertEquals(2,separate.size());
        assertEquals("chr1_91_200_-",separate.get(0).id());
        assertFalse(separate.get(0).annotated());
        assertTrue(separate.get(1).annotated());
        assertEquals("g2,g3",separate.get(1).genes());
        assertEquals("+,+",separate.get(1).strands());
        assertEquals(List.of(new SiriAnnotation.Intron("chr1",91,200,"unstrand","g1,g2,g3","-,+,+",true,"U")),
                read(text,true));
    }

    @Test void oppositeStrandCanChangeOverlapWithoutChangingAnnotation() throws Exception {
        String base = intron("g","a","+",101,200);
        String extra = exon("g","b","-",100,210) + exon("other","c","-",180,200);
        assertEquals("U",read(base + extra,false).get(0).type());
        var joined = read(base + extra,true).get(0);
        assertFalse(joined.annotated());
        assertEquals("E",joined.type());
        assertEquals("U",read(base + extra.replace("chr1\t","chr2\t"),true).get(0).type());
    }

    @Test void adjacentExonsContributeNoIntronButOneBaseGapDoes() throws Exception {
        String text = exon("g","a","+",1,11) + exon("g","a","+",12,20) + exon("g","a","+",22,33);
        var rows = read(text,false);
        assertEquals(1,rows.size());
        assertEquals("chr1_21_21_+",rows.get(0).id());
        assertEquals("U",rows.get(0).type());
    }

    @Test void rejectConflictingTranscriptAssignmentsOrOverlappingExons() {
        String first = exon("g","a","+",1,11);
        for (String next : List.of(exon("h","a","+",35,51),exon("g","a","-",35,51),
                exon("g","a","+",35,51).replace("chr1","chr2"),exon("g","a","+",11,15),first))
            assertThrows(IOException.class,()->read(first+next,true));
    }

    @ParameterizedTest
    @ValueSource(strings={"# empty", "chr1\tref\texon", "chr1\t.\texon\t1\t100\t.\t+\t.\tgene_id \"g\";",
            "chr1\t.\texon\t0\t4\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";",
            "chr1\t.\texon\t1\t4\t.\t.\t.\tgene_id \"g\"; transcript_id \"t\";",
            "chr1\t.\texon\t1\t4\t.\t+\t.\tgene_id \"g\"; gene_id \"h\"; transcript_id \"t\";"})
    void refuseMalformedOrMissingInput(String line) {
        assertThrows(IOException.class,()->read(line,false));
    }
}
