/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DropEstNativeTest {
    @TempDir Path dir;
    private static String exon(String type,int start,int end,String gene,String tx) {
        return "1\ts\t"+type+"\t"+start+"\t"+end+"\t.\t+\t.\tgene_id \""+gene+"\"; transcript_id \""+tx+"\";\n";
    }
    private Path gtf(String s) throws Exception {Path p=dir.resolve("ref.gtf");Files.writeString(p,s);return p;}
    private static String read(String id,int flags,int pos,String cigar,String tags) {
        return id+"\t"+flags+"\t1\t"+pos+"\t0\t"+cigar+"\t*\t0\t0\t*\t*\t"+tags+"\n";
    }
    private Path sam(String s) throws Exception {
        Path p=dir.resolve("reads.sam");Files.writeString(p,"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:1\tLN:1000\n"+s);return p;
    }
    private int run(Path bam,String target,String... options) {
        var a=new ArrayList<>(List.of("count","--bam",bam.toString(),"--out",dir.resolve(target).toString(),"--min-genes-before","1","--min-genes-after","1"));
        a.addAll(List.of(options));return DropEstNative.run(a.toArray(String[]::new),System.out,System.err);
    }
    private long sum(String target,String layer) throws Exception {
        return Files.readAllLines(dir.resolve(target).resolve(layer).resolve("matrix.mtx")).stream().skip(2)
                .mapToLong(l->Long.parseLong(l.split(" ")[2])).sum();
    }

    @Test void gtfUsesBothEndpointsAndUnionsMoleculeEvidence() throws Exception {
        Path g=gtf(exon("exon",10,19,"G","T")+exon("exon",30,39,"G","T"));
        String s=read("r1",0,10,"1M","CB:Z:C\tUB:Z:U1")
                +read("r2",1024,20,"1M","CB:Z:C\tUB:Z:U1")
                +read("r3",0,10,"2M18N1M","CB:Z:C\tUB:Z:U2")
                +read("r4",0,26,"2M","CB:Z:C\tUB:Z:U3")
                +read("r5",0,8,"4M","CB:Z:C\tUB:Z:U4")
                +read("r6",2048,8,"15M","CB:Z:C\tUB:Z:U5")
                +read("r7",0,10,"1M","CB:Z:C\tUB:Z:U5")
                +read("r8",256,20,"1M","CB:Z:C\tUB:Z:U2")
                +read("r9",0,10,"1M","CB:Z:C")
                +read("dup",0,10,"1M","CB:Z:C\tUB:Z:U2").repeat(12);
        assertEquals(0,run(sam(s),"ok","--gtf",g.toString(),"--sort-records","10"));
        assertEquals(5,sum("ok","cm"));assertEquals(1,sum("ok","exon"));assertEquals(1,sum("ok","intron"));assertEquals(2,sum("ok","spanning"));
        assertEquals(List.of("C"),Files.readAllLines(dir.resolve("ok/cm/barcodes.tsv")));
        assertEquals(List.of("G"),Files.readAllLines(dir.resolve("ok/cm/genes.tsv")));
    }

    @Test void annotationPrioritizesUniqueExonsAndRespectsExplicitIntrons() throws Exception {
        String s=exon("exon",10,20,"G","T")+exon("exon",40,45,"G","T")+exon("exon",9,12,"H","S")+exon("exon",70,80,"H","S");
        var a=new DropEstAnnotation(gtf(s));
        assertEquals(new DropEstAnnotation.Match("",0),a.assign("1",10,11));
        assertEquals(new DropEstAnnotation.Match("G",1),a.assign("1",15,40));
        assertEquals(new DropEstAnnotation.Match("",0),a.assign("1",22,24));
        var b=new DropEstAnnotation(gtf(s+exon("intron",21,25,"G","T")));
        assertEquals(new DropEstAnnotation.Match("G",2),b.assign("1",21,25));
        assertEquals(new DropEstAnnotation.Match("",0),b.assign("1",26,39));
        assertEquals(new DropEstAnnotation.Match("G",6),b.assign("1",24,27));
    }

    @Test void taggedMoleculesUseAllMarksAndPreserveLiteralGene() throws Exception {
        String s=read("a",0,10,"1M","CB:Z:X\tUB:Z:U1\tGX:Z:G;H\tRE:A:E")
                +read("b",0,15,"1M","CB:Z:X\tUB:Z:U1\tGX:Z:G;H\tRE:A:I")
                +read("c",0,10,"1M","CB:Z:X\tUB:Z:U2\tGX:Z:G;H\tRE:A:I")
                +read("d",0,15,"1M","CB:Z:X\tUB:Z:U2\tGX:Z:G;H\tRE:A:O")
                +read("e",0,15,"1M","CB:Z:X\tUB:Z:U3\tGX:Z:G;H\tRE:A:O")
                +read("f",0,15,"1M","CB:Z:Y\tUB:Z:U4\tGX:Z:G;H");
        assertEquals(0,run(sam(s),"types","--type-tag","RE","--intron-value","I","--intergenic-value","O"));
        assertEquals(List.of("G;H"),Files.readAllLines(dir.resolve("types/cm/genes.tsv")));
        assertEquals(3,sum("types","cm"));assertEquals(1,sum("types","exon"));assertEquals(0,sum("types","intron"));assertEquals(1,sum("types","spanning"));
    }

    @Test void locationAndCellFiltersApplyBeforeLayerPublication() throws Exception {
        String s=read("a",0,10,"1M","CB:Z:Y\tUB:Z:U1\tGX:Z:G\tRE:A:E")
                +read("b",0,10,"1M","CB:Z:X\tUB:Z:U1\tGX:Z:H\tRE:A:I")
                +read("c",0,10,"1M","CB:Z:X\tUB:Z:U2\tGX:Z:Q\tRE:A:E");
        assertEquals(0,run(sam(s),"intron","--locations","iE","--type-tag","RE","--intron-value","I"));
        assertEquals(List.of("X"),Files.readAllLines(dir.resolve("intron/cm/barcodes.tsv")));
        assertEquals(List.of("H"),Files.readAllLines(dir.resolve("intron/cm/genes.tsv")));
        assertEquals(List.of("Q"),Files.readAllLines(dir.resolve("intron/exon/genes.tsv")));
        assertEquals(3,run(sam(s),"nothing","--locations","E","--type-tag","RE","--intron-value","I"));
        assertFalse(Files.exists(dir.resolve("nothing/cm/matrix.mtx")));
        assertEquals(2,run(sam(s),"gtf-required","--locations","i","--type-tag","RE","--intron-value","I"));
    }

    @Test void ambiguousUmisAndUnsupportedTagsCannotBecomePublishedCounts() throws Exception {
        Path a=sam(read("bad",0,10,"1M","CB:Z:X\tUB:Z:AN\tGX:Z:G"));
        assertEquals(3,run(a,"nskip"));assertFalse(Files.exists(dir.resolve("nskip/cm")));
        Path b=sam(read("bad",0,10,"1M","CB:Z:X\tUB:Z:U\tGX:Z:G\tRE:i:2"));
        assertEquals(2,run(b,"type-fail","--type-tag","RE","--intron-value","I"));
        assertEquals(2,run(b,"loc-fail","--locations","x"));
        Path numeric=sam(read("bad",0,10,"1M","CB:Z:X\tUB:Z:U\tGX:Z:G\tUQ:i:23"));
        assertEquals(3,run(numeric,"integer-quality"));assertEquals(0,run(numeric,"unused-quality","--umi-quality-tag","ZQ"));
    }
}
