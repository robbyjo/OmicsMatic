/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.jlinalg.cli.MaxEntScanCli.*;
import static org.junit.jupiter.api.Assertions.*;

final class MaxEntScanCliTest {
    @TempDir Path dir;

    @Test void donorAndAcceptorLimitsBothStrands() {
        for (String strand:List.of("+","-")) {
            for (int i=60;i<245;i++) {
                Variant v=new Variant("19",100,220,strand,i,"C","T");
                if (strand.equals("+")) {
                    assertEquals(i>=97 && i<=105,v.window(true)!=null);
                    assertEquals(i>=201 && i<=223,v.window(false)!=null);
                } else {
                    assertEquals(i>=215 && i<=223,v.window(true)!=null);
                    assertEquals(i>=97 && i<=119,v.window(false)!=null);
                }
            }
        }
    }

    @Test void xab2MinusStrandCoordinates() {
        var v=new Variant("chr19",7623290,7623730,"-",7623728,"T","C");
        assertEquals(new Span("chr19",7623725,7623733),v.window(true));
        assertNull(v.window(false));
        assertEquals("GGACT",v.orient("AGTCC"));
    }

    @ParameterizedTest @ValueSource(ints={1,2,4,7,22,23,24,54})
    void nestedRequestsAcrossFastaLines(int width) throws IOException {
        String sequence="gtactcagcatgacacagtGATCGatgatcATGGCatcggcgactgcatcgct";
        Path path=dir.resolve("x.fa.gz");
        try (var writer=new PrintWriter(new GZIPOutputStream(Files.newOutputStream(path)))) {
            writer.println(">dummy");writer.println("N");
            writer.println(">19 description");
            for (int i=0;i<sequence.length();i+=width)
                writer.println(sequence.substring(i,Math.min(sequence.length(),i+width)));
        }
        var spans=new ArrayList<Span>();
        for (int i=1;i<=sequence.length();i++)
            for (int k:new int[]{23,9,1}) if (i+k-1<=sequence.length()) spans.add(new Span("19",i,i+k-1));
        var result=extract(path,spans);
        for (var s:spans) assertEquals(sequence.substring(s.lo()-1,s.hi()).toUpperCase(Locale.ROOT),result.get(s));
    }

    @ParameterizedTest @ValueSource(strings={">1\nAA\n>1\nAA\n",">chr1\nAA\n",">1\nAN\n",">1\nA\n>2\nA\n","ATGC"})
    void neverCrossContigsOrGuessNames(String content) throws IOException {
        var path=Files.writeString(dir.resolve("x.fa"),content);
        assertThrows(IOException.class,()->extract(path,List.of(new Span("1",1,2))));
    }

    @ParameterizedTest @ValueSource(strings={"chr1_8_26_-,+\tchr1_9_A_C_b38","chr1_26_8_-\tchr1_9_A_G_b38",
            "chr1_8_26_+\tchr1_9_T_C_b37","chr1_8_26_+\tchr2_9_T_C_b38","chr1_8_26_+\tchr1_9_T_T_b38"})
    void rejectMalformedTablePairs(String fields) throws IOException {
        var tab=Files.writeString(dir.resolve("s.tsv"),"Intron\tVariant\n"+fields+"\n");
        try (var parser=AnalysisFileSupport.open(tab,"Intron","Variant")) {
            assertThrows(IOException.class,()->parse(parser.iterator().next(),true));
        }
    }

    @Test void repeatedStrandsKeptAndBothSitesReported() throws IOException {
        var tab=Files.writeString(dir.resolve("s.tsv"),"Intron\tVariant\nchr1_60_65_-,-\tchr1_63_A_G_b38\n");
        Variant v;
        try (var parser=AnalysisFileSupport.open(tab,"Intron","Variant")) { v=parse(parser.iterator().next(),true); }
        assertEquals("-,-",v.strand());
        assertTrue(v.reverse());
        var seq=Map.of(v.base(),"A",v.window(true),"A".repeat(9),v.window(false),"A".repeat(23));
        var model=unitModel();
        report(dir,List.of(v,v),seq,model,new HashMap<>(),new ArrayList<>());
        var scores=Files.readAllLines(dir.resolve("scores.tsv"));
        assertEquals(5,scores.size());
        assertTrue(scores.get(1).contains("\tdonor\t"));
        assertTrue(scores.get(2).contains("\tacceptor\t"));
        assertEquals(scores.get(1).substring(1),scores.get(3).substring(1));
        assertEquals(1,Files.readAllLines(dir.resolve("excluded.tsv")).size());
    }

    private static MaxEntScanModel unitModel() {
        double[] d=new double[16384];
        Arrays.fill(d,1);
        return new MaxEntScanModel(d,new double[][]{d,d,d,d,d,d,d,d,d});
    }

    @Test void consensusAndContext() {
        var m=unitModel();
        assertEquals(Math.log(.9896*.9884/(.23*.27))/Math.log(2),m.score("AAAGTAAAA",true),1e-12);
        assertEquals(Math.log(.9903*.9905/(.27*.23))/Math.log(2),m.score("T".repeat(18)+"AGGAG",false),1e-12);
        assertThrows(IllegalArgumentException.class,()->m.score("A".repeat(23),true));
        assertThrows(IllegalArgumentException.class,()->m.score("N".repeat(23),false));
    }

    @Test void rejectReferenceMismatch() {
        var v=new Variant("1",60,100,"+",60,"C","T");
        assertThrows(IOException.class,()->report(dir,List.of(v),Map.of(v.base(),"A"),unitModel(),new HashMap<>(),new ArrayList<>()));
    }

    @ParameterizedTest @ValueSource(booleans={true,false})
    void unavailableOrDamagedModel(boolean present) throws Exception {
        var input=Files.writeString(dir.resolve("input.tsv"),"Intron\tVariant\nchr1_60_65_+\tchr1_63_A_G_b38\n");
        if (present) Files.writeString(dir.resolve("me2x5"),"1.0\n");
        Path dest=dir.resolve("out");
        var log=new ByteArrayOutputStream();
        String[] args={"maxentscan","--format","p193","--models",dir.toString(),"--input",input.toString(),"--out",dest.toString()};
        int code=StudyStatsCli.run(args,new PrintStream(log),new PrintStream(log));
        assertEquals(present?2:3,code,log.toString());
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(present?"FAIL2":"SKIP3"));
        assertFalse(Files.exists(dest.resolve("scores.tsv")));
        assertFalse(Files.exists(dest.resolve("work")));
    }
}
