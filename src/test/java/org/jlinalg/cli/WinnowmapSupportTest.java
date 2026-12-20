/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import htsjdk.samtools.TextCigarCodec;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import org.jlinalg.sequence.PafAlignments;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class WinnowmapSupportTest {
    @TempDir Path dir;

    private int call(String paf,String boundaries,String output,String... flags) throws IOException {
        Files.writeString(dir.resolve("in.paf"),paf);
        Files.writeString(dir.resolve("align.tsv"),"platform\tpaf\nHiFi\tin.paf\n");
        Files.writeString(dir.resolve("bound.tsv"),"id\ttarget\tposition\n"+boundaries);
        var args=new ArrayList<>(List.of("support","--alignments",dir.resolve("align.tsv").toString(),
            "--boundaries",dir.resolve("bound.tsv").toString(),"--out",dir.resolve(output).toString()));
        args.addAll(List.of(flags));
        try(var ps=new PrintStream(new ByteArrayOutputStream())) {
            return WinnowmapSupport.run(args.toArray(String[]::new),ps,ps);
        }
    }
    private static String row(String name,long start,int width,String strand,String type,int mapq) {
        return String.join("\t",name,""+width,"0",""+width,strand,"chr1","100",""+start,
            ""+(start+width),""+width,""+width,""+mapq,"tp:A:"+type,"cg:Z:"+width+"M")+"\n";
    }
    private static int evidence(String cigar,int left,int right) {
        return WinnowmapSupport.evidence(TextCigarCodec.decode(cigar).getCigarElements(),0,left,right);
    }

    @Test void distinguishesInsertionAtEndpointAndDeletionAcrossWindow() {
        assertEquals(7,evidence("4M2I5M",0,4));
        assertEquals(7,evidence("4M2I5M",4,8));
        assertEquals(3,evidence("4M2I5M",3,5));
        assertEquals(7,evidence("4M2D5M",0,4));
        assertEquals(1,evidence("4M2D5M",3,5));
        assertEquals(1,evidence("4M2N5M",5,7));
        assertEquals(7,evidence("4M2N5M",6,9));
        assertEquals(7,evidence("2=2X1M",0,5));
    }

    @Test void requiresOneAlignmentAndCountsDistinctOrientedReads() throws Exception {
        String paf=row("dup",7,6,"+","P",20)+row("dup",7,6,"-","I",20)
            +row("alt",7,6,"+","i",20)+row("unknown",7,6,"+","P",255)
            +row("split",7,3,"+","P",20)+row("split",10,3,"+","P",20);
        assertEquals(0,call(paf,"b\tchr1\t10\n","primary","--min-flank","3","--min-mapq","20"));
        assertTrue(Files.readString(dir.resolve("primary/support.tsv")).contains("observed-target\t2\t2\t2\t1\t1\t1\t1\t1"));
        assertTrue(Files.readString(dir.resolve("primary/platforms.tsv")).contains("HiFi\t6\t0\t1\t1\t1"));
        assertEquals(0,call(paf,"b\tchr1\t10\n","all","--min-flank","3","--alignments-type","all"));
        assertTrue(Files.readString(dir.resolve("all/support.tsv")).contains("observed-target\t4\t4\t4\t3\t3\t3\t3\t1"));
    }

    @Test void preservesZeroSupportAndReferenceEndStatus() throws Exception {
        String noHit="unmapped\t4\t0\t0\t*\t*\t0\t0\t0\t0\t0\t0\n";
        String saw=row("read1",7,6,"+","P",60)+noHit;
        assertEquals(0,call(saw,"a\tchr1\t0\nb\tchr1\t99\nc\tchr2\t5\n","result"));
        String res=Files.readString(dir.resolve("result/support.tsv"));
        assertTrue(res.contains("a\tchr1\t0\tHiFi\tinsufficient-reference-flank"));
        assertTrue(res.contains("b\tchr1\t99\tHiFi\tobserved-target\t0\t0\t0"));
        assertTrue(res.contains("c\tchr2\t5\tHiFi\ttarget-unseen-in-paf"));
        assertTrue(Files.readString(dir.resolve("result/platforms.tsv")).contains("HiFi\t2\t1\t0\t0\t0"));
        assertEquals(2,call(saw,"bad\tchr1\t101\n","bad"));
    }

    @Test void validatesNnAwareSourceBlockLengthsWithoutChangingExistingMinimapParser() throws Exception {
        String base="q\t5\t0\t5\t+\tt\t5\t0\t5\t0\t0\t20\ttp:A:P\tcg:Z:5M\tnn:i:5";
        var q=Map.of("q",5L);var t=Map.of("t",5L);
        assertEquals(0,PafAlignments.parseWinnowmap(base,q,t,true).blockLength());
        assertThrows(IOException.class,()->PafAlignments.parse(base,q,t,true));
        assertThrows(IOException.class,()->PafAlignments.parseWinnowmap(base.replace("nn:i:5","nn:i:3"),q,t,true));
        assertThrows(IOException.class,()->PafAlignments.parseWinnowmap(base.replace("nn:i:5","nn:f:5"),q,t,true));
    }

    @Test void requiresOriginalTypeCigarAndCorrectNoHitSentinel() throws Exception {
        String row=row("read1",7,6,"+","P",20);
        assertEquals(2,call(row.replace("\ttp:A:P",""),"a\tchr1\t10\n","missingType"));
        assertEquals(2,call(row.replace("\tcg:Z:6M",""),"a\tchr1\t10\n","missingCigar"));
        assertEquals(2,call("q\t3\t0\t1\t*\t*\t0\t0\t0\t0\t0\t0\n","a\tchr1\t10\n","badNoHit"));
    }

    @Test void rejectsConflictingReadLengthsAndSuppliedTargetDictionary() throws Exception {
        String row=row("read1",7,6,"+","P",20);
        assertEquals(2,call(row+row("read1",7,7,"+","P",20),"a\tchr1\t10\n","badLength"));
        Path sizes=dir.resolve("sizes.tsv");Files.writeString(sizes,"chr1\t99\n");
        assertEquals(2,call(row,"a\tchr1\t10\n","badTarget","--target-sizes",sizes.toString()));
    }
}
