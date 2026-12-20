/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.IsisManifest.*;
import static org.jlinalg.cli.IsisPanel.*;

class IsisTest {
    @TempDir Path root;
    static final String DNA="GCGTCGATCACCTTAGCGTGCCAGCACGTCAAGCACGCGATTCTCGAGTCTTTACACCGT";

    // Deliberately enumerate all gap lengths on a full grid instead of updating affine states.
    private static int optimum(String q,String s,int band) {
        int[][] h=new int[q.length()+1][s.length()+1];
        int best=0;
        for (int i=1;i<=q.length();i++) for (int j=1;j<=s.length();j++) {
            if (Math.abs(i-j)>band) continue;
            int value=h[i-1][j-1]+(q.charAt(i-1)==s.charAt(j-1) ? 100000 : -90000);
            for (int k=1;k<i;k++) value=Math.max(value,h[i-k][j]-150000-(k-1)*66667);
            for (int k=1;k<j;k++) value=Math.max(value,h[i][j-k]-150000-(k-1)*66667);
            best=Math.max(best,h[i][j]=Math.max(0,value));
        }
        return best;
    }

    private static String randomDna(Random rng) {
        int n=1+rng.nextInt(35);
        StringBuilder b=new StringBuilder();
        for (int i=0;i<n;i++) b.append("ACGT".charAt(rng.nextInt(4)));
        return b.toString();
    }

    @Test void randomizedScoresTracebackAndOrientation() {
        var rng=new Random(59201);
        for (int k=0;k<1000;k++) {
            String q=randomDna(rng), s=randomDna(rng);
            int band=1+rng.nextInt(13);
            boolean rev=k%2==0;
            var hit=IsisAlignment.align("CAA"+q,3,s,rev,band);
            int expected=optimum(q,rev ? rc(s) : s,band);
            assertEquals(expected,hit==null ? 0 : hit.score());
            if (hit==null) continue;
            String oriented=rev ? rc("CAA"+q) : "CAA"+q;
            int i=0,j=hit.offset(),score=0,nm=0;
            for (var e : TextCigarCodec.decode(hit.cigar()).getCigarElements()) {
                int length=e.getLength();
                switch (e.getOperator()) {
                    case M -> {
                        for (int z=0;z<length;z++) {
                            if (oriented.charAt(i++)==s.charAt(j++)) score+=100000;
                            else {score-=90000; nm++;}
                        }
                    }
                    case I, D -> {
                        if (e.getOperator()==CigarOperator.I) i+=length;
                        else j+=length;
                        score-=150000+(length-1)*66667;
                        nm+=length;
                    }
                    case S -> i+=length;
                    default -> fail("unexpected CIGAR");
                }
            }
            assertEquals(expected,score);
            assertEquals(nm,hit.edits());
            assertEquals(oriented.length(),i);
            assertEquals(j,hit.offset()+hit.span());
        }
    }

    @Test void leftAlignsRepeatFromBothDirections() {
        String ref="TCAGCGGGGGGATTC",query="TCAGCGGGATTC";
        for (boolean rev:List.of(true,false)) {
            var h=IsisAlignment.align(rev ? rc(query) : query,0,ref,rev,10);
            assertEquals("5M3D7M",h.cigar());
            assertEquals(3,h.edits());
            assertEquals(1200000-150000-2*66667,h.score());
        }
    }

    @Test void readsWithNoLocalMatch() {
        assertNull(IsisAlignment.align("CCNNNN",2,"ACGT",false,10));
        assertNull(IsisAlignment.align("ACGT",4,"ACGT",false,25));
    }

    private static Target target(int row,boolean reverse) {
        return new Target(row,"t","t",1,"chr1",93,DNA,reverse,"AAAAAA","TTTTTT");
    }

    @Test void fallbackAppliesOnlyWhenNoPrimaryProbeMatches() {
        var read=new Read("q","CCAAAA"+DNA,"",1);
        assertEquals("no_probe",call(read,List.of(target(1,false)),false).status());
        assertEquals("aligned",call(read,List.of(target(1,false)),true).status());
        assertEquals("no_probe",call(new Read("q","CCCCCC"+DNA,"",1),List.of(target(1,false)),true).status());
        var other=new Target(2,"x","x",1,"chr1",93,"AAAAA",false,"CCAAAA","TTTTTT");
        var chosen=call(read,List.of(target(1,false),other),true);
        assertEquals(1,chosen.candidates());
        assertEquals(2,chosen.target().row());
    }

    @Test void oneMismatchAndTiedRows() {
        var read=new Read("q","ATAAAA"+DNA,"",1);
        assertEquals(1,call(read,List.of(target(1,false)),false).mismatches());
        var hit=call(read,List.of(target(1,false),target(2,false)),false);
        assertEquals("ambiguous",hit.status());
        assertEquals(2,hit.ties());
        assertFalse(hit.aligned());
    }

    @Test void resolvedPairMustHaveSameTargetRow() {
        var a=call(new Read("q","AAAAAA"+DNA,"",1),List.of(target(1,false)),false);
        var b=new Read("q","TTTTTT"+rc(DNA),"",2);
        assertTrue(proper(a,call(b,List.of(target(1,false)),false)));
        assertFalse(proper(a,call(b,List.of(target(2,false)),false)));
        assertFalse(proper(a,null));
    }

    private static IsisAlignment.Hit hit(int aligned,int subs,int clip,int events,int max) {
        return new IsisAlignment.Hit(0,0,0,"",0,subs,events,max,clip,aligned);
    }

    @Test void explicitProfileThresholds() {
        assertEquals("aligned",decision(hit(50,2,0,3,25),25,false,0,60));
        assertEquals("indel_length",decision(hit(50,0,0,1,26),25,false,0,60));
        assertEquals("indel_count",decision(hit(50,0,0,4,2),25,false,0,60));
        assertEquals("aligned",decision(hit(50,2,0,0,0),10,true,0,60));
        assertEquals("substitutions",decision(hit(49,2,0,0,0),10,true,0,60));
        assertEquals("aligned",decision(hit(30,2,0,0,0),10,true,2,40));
        assertEquals("substitutions",decision(hit(30,2,0,0,0),10,true,3,40));
        assertEquals("aligned",decision(hit(44,0,6,0,0),10,true,0,60));
        assertEquals("internal_clipping",decision(hit(43,0,7,0,0),10,true,0,60));
    }

    private Path manifest(String build, String strand, String seq) throws IOException {
        String text="[Probes]\nTarget ID\tULSO Sequence\tDLSO Sequence\nt\tCCCCCT\tTGTG\n"
                +"[Targets]\nTargetA\tTargetB\tTarget Number\tChromosome\tStart Position\tEnd Position"
                +"\tProbe Strand\tSequence\tBuild ID\nt\tt\t1\tchr1\t100\t"+(109+seq.length())
                +"\t"+strand+"\t"+seq+"\t"+build+"\n";
        return Files.writeString(root.resolve("manifest.txt"),text);
    }

    @Test void layoutControlsWhichProbeIsLeft() throws IOException {
        var f=manifest("hg38","-",rc(DNA));
        var h=header("hg38");
        Target a=read(f,"hg38","read1",h).get(0), b=read(f,"hg38","read2",h).get(0);
        assertEquals(106,a.start());
        assertEquals(104,b.start());
        assertTrue(a.reverseR1());
        assertFalse(b.reverseR1());
        assertEquals(DNA,a.forward());
        assertEquals(DNA,b.forward());
        assertThrows(IOException.class,()->read(f,"hg19","read1",header("hg19")));
        assertThrows(IOException.class,()->read(f,"hg38","guess",h));
        Files.writeString(f,Files.readString(f).replace("chr1\t100","chr1\t101"));
        assertThrows(IOException.class,()->read(f,"hg38","read1",h));
    }

    private Path fastq(String name,String id,String seq) throws IOException {
        Path f=root.resolve(name+".fastq.gz");
        try (var gzip=new GZIPOutputStream(Files.newOutputStream(f))) {
            gzip.write(("@"+id+"\n"+seq+"\n+\n"+"I".repeat(seq.length())+"\n")
                    .getBytes(java.nio.charset.StandardCharsets.US_ASCII));
        }
        return f;
    }

    private Path invoke(int code,Path a,Path b,Path manifest) throws IOException {
        Path out=root.resolve("result"+code);
        var log=new ByteArrayOutputStream();
        var stream=new PrintStream(log);
        var args=new String[]{"isis","--input",a.toString(),"--mates",b.toString(),"--manifest",manifest.toString(),
                "--profile","truseq","--layout","read1","--build","hg38","--out",out.toString()};
        assertEquals(code,CloneTrackingCli.run(args,stream,stream),log::toString);
        String diagnostics=Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(diagnostics.contains("Original Isis execution skipped"));
        if (code!=0) {
            assertTrue(diagnostics.contains(code==2 ? "FAIL2" : "SKIP3"));
            try (var files=Files.list(out)) { assertEquals(3,files.count()); }
        }
        return out;
    }

    @Test void gzipPairedBamCanBeQueried() throws IOException {
        Path out=invoke(0,fastq("f","seq/1","CACA"+DNA),fastq("r","seq/2","CCCCCT"+rc(DNA)),
                manifest("hg38","+",DNA));
        try (var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT)
                .open(out.resolve("reads.bam").toFile()); var it=reader.query("chr1",104,115,false)) {
            assertTrue(reader.hasIndex());
            var f=it.next();
            var r=it.next();
            assertFalse(it.hasNext());
            assertEquals(104,f.getAlignmentStart());
            assertEquals(104,r.getAlignmentStart());
            assertEquals(Set.of(99,147),Set.of(f.getFlags(),r.getFlags()));
            assertEquals(Set.of("4S"+DNA.length()+"M",DNA.length()+"M6S"),Set.of(f.getCigarString(),r.getCigarString()));
            assertEquals(f.getAlignmentStart(),r.getMateAlignmentStart());
            assertEquals(0,r.getIntegerAttribute("NM"));
            assertFalse(f.hasAttribute("AS"));
        }
    }

    @Test void missingOrMismatchedMateHasNoPartialResults() throws IOException {
        var f=fastq("f","A/1",DNA);
        var m=manifest("hg38","+",DNA);
        invoke(3,f,root.resolve("absent"),m);
        invoke(2,f,fastq("r","B/2",DNA),m);
    }

    @Test void noMatchIsReportedAndUnmappedPairRetained() throws IOException {
        Path out=invoke(0,fastq("f","seq/1","NNNNNNNNNN"),fastq("r","seq/2","NNNNNNNNNN"),
                manifest("hg38","+",DNA));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
        try (var r=SamReaderFactory.makeDefault().open(out.resolve("reads.bam").toFile()); var it=r.iterator()) {
            for (int i=0;i<2;i++) {
                var rec=it.next();
                assertTrue(rec.getReadUnmappedFlag() && rec.getMateUnmappedFlag());
                assertFalse(rec.getProperPairFlag());
            }
            assertFalse(it.hasNext());
        }
    }

    @Test void mismatchedQualityAndMateAreRejected() {
        for (String s:List.of("@x\nAA\n+\nI\n","@x 2:N:0:A\nAA\n+\nII\n","@x/2\nAA\n+\nII\n",
                "@x\nAU\n+\nII\n","@x\nA\n+\n")) {
            assertThrows(IOException.class,()->next(new BufferedReader(new StringReader(s)),1,1));
        }
    }
}
