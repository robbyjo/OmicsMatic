package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ArribaVcfCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();
    private final PrintStream log = new PrintStream(messages, true, StandardCharsets.UTF_8);
    private static final String HEADER = String.join("\t", "#gene1","gene2","strand1(gene/fusion)","strand2(gene/fusion)",
            "breakpoint1","breakpoint2","site1","site2","type","split_reads1","split_reads2","discordant_mates",
            "coverage1","coverage2","confidence","reading_frame","tags","retained_protein_domains",
            "closest_genomic_breakpoint1","closest_genomic_breakpoint2","gene_id1","gene_id2","transcript_id1",
            "transcript_id2","direction1","direction2","filters","fusion_transcript","peptide_sequence","read_identifiers");

    private static String row(String d1, String d2, String strand, String site, String q, String sequence) {
        String[] c = new String[30];
        Arrays.fill(c, ".");
        c[0]="A"; c[1]="B"; c[2]=strand; c[3]="+/+"; c[4]="chr1:2"; c[5]="chr2:3"; c[6]=site; c[7]="exon";
        c[14]=q; c[20]="ENSG1"; c[21]="ENSG2"; c[24]=d1; c[25]=d2; c[27]=sequence;
        return String.join("\t", c);
    }

    private int run(Path calls, Path fasta, String result) {
        return ArribaVcfCli.run(new String[]{"--input",calls.toString(),"--assembly",fasta.toString(),
                "--out",dir.resolve(result).toString()}, log, log);
    }

    @Test void matchesUpstreamOrientationConfidenceIntergenicAndInsertedBases() throws Exception {
        Path fasta=Files.writeString(dir.resolve("human.fa"),">chr1 first\nacatg\n>chr2\nttgaa\n");
        String text=HEADER+"\n"+row("upstream","downstream","+/-","intergenic","low","AA|ignored|ag|GG")+"\n"
                +row("downstream","upstream","+/+","exon","high","AA|GG")+"\n"
                +row("downstream","downstream","+/+","exon","medium","A|t|C")+"\n"
                +row("upstream","upstream","+/+","exon","medium","A||C")+"\n";
        Path calls=dir.resolve("passing.tsv.gz");
        try(var out=new GZIPOutputStream(Files.newOutputStream(calls))) { out.write(text.getBytes(StandardCharsets.UTF_8)); }
        assertEquals(0,run(calls,fasta,"out"), messages.toString());
        var records=Files.readAllLines(dir.resolve("out/results/fusions.vcf")).stream().filter(s->!s.startsWith("#")).toList();
        assertEquals(8,records.size());
        assertEquals("chr1\t2\t1a\tC\t]chr2:3]CTC\t0.5\tPASS\tSVTYPE=BND;MATEID=1b;GENE_NAME=;GENE_ID=",records.get(0));
        assertEquals("chr2\t3\t1b\tG\tGCT[chr1:2[\t0.5\tPASS\tSVTYPE=BND;MATEID=1a;GENE_NAME=B;GENE_ID=ENSG2",records.get(1));
        assertEquals(List.of("C[chr2:3[","]chr1:2]G","CT]chr2:3]","GT]chr1:2]","[chr2:3[C","[chr1:2[G"),
                records.subList(2,8).stream().map(s->s.split("\t")[4]).toList());
        assertEquals(List.of("5","5","2","2","2","2"),records.subList(2,8).stream().map(s->s.split("\t")[5]).toList());
        assertFalse(Files.exists(Path.of(fasta+".fai")));
    }

    @Test void noCallsAndMalformedLateCallHaveDifferentOutcomes() throws Exception {
        Path fasta=Files.writeString(dir.resolve("human.fa"),">chr1\nacatg\n>chr2\nttgaa\n");
        Path calls=Files.writeString(dir.resolve("passing.tsv"),HEADER+"\n");
        assertEquals(0,run(calls,fasta,"empty"),messages.toString());
        assertEquals(6,Files.readAllLines(dir.resolve("empty/results/fusions.vcf")).size());
        String valid=row("upstream","downstream","+/+","exon","low",".");
        Files.writeString(calls,HEADER+"\n"+valid+"\n"+valid.replace("chr2:3","missing:3")+"\n");
        assertEquals(2,run(calls,fasta,"invalid"));
        assertFalse(Files.exists(dir.resolve("invalid/results/fusions.vcf")));
        assertTrue(Files.readString(dir.resolve("invalid/WARNINGS.md")).contains("matching FASTA"));
        assertEquals(2,run(calls,fasta,"empty"));
        assertEquals(6,Files.readAllLines(dir.resolve("empty/results/fusions.vcf")).size());
    }
}
