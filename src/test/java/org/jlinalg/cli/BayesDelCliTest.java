/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.BedGraphSignals.Segment;
import org.jlinalg.genetics.BigWigWriter;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BayesDelCliTest {
    @TempDir Path dir;
    private Path put(String name,String content) throws IOException {return Files.writeString(dir.resolve(name),content);}
    private int run(String out,String build,Path input,String...options) {
        var args=new ArrayList<>(List.of("annotate","--out",dir.resolve(out).toString(),"--input",input.toString(),"--build",build));
        args.addAll(List.of(options));
        var stream=new PrintStream(new ByteArrayOutputStream());
        return BayesDelCli.run(args.toArray(String[]::new),stream,stream);
    }
    private List<String[]> rows(String out) throws IOException {
        return Files.readAllLines(dir.resolve(out+"/annotations.tsv")).stream().skip(1).map(s->s.split("\t",-1)).toList();
    }

    @Test void originalAlleleLookupSeparatesModelsMultipleAltsAndForwardOrientations() throws IOException {
        Path variants=put("query.vcf","##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr13\t19748003\tx\tT\tA,C,G\t.\t.\t.\nchr13\t19748003\ty\tA\tT\t.\t.\t.\nchr13\t19748003\t.\tT\tTA\t.\t.\t.\n");
        Path a=put("add.tsv","#Chr\tStart\tref\talt\tBayesDel_nsfp33a_addAF\n13\t19748003\tT\tA\t-0.151409\n13\t19748003\tT\tC\t-0.123307\n");
        Path b=put("no.tsv","#Chr\tStart\tref\talt\tBayesDel_nsfp33a_noAF\n13\t19748003\tT\tC\t0\n");
        assertEquals(0,run("ok","hg19",variants,"--add-af",a.toString(),"--no-af",b.toString()));
        var r=rows("ok");
        assertEquals(5,r.size());assertEquals("-0.151409",r.get(0)[7]);assertEquals("alt_absent",r.get(0)[10]);
        assertEquals("2",r.get(1)[1]);assertEquals("0",r.get(1)[8]);
        assertEquals("source_ref_mismatch",r.get(3)[9]);assertEquals("unsupported_allele",r.get(4)[9]);
        assertTrue(Files.readString(dir.resolve("ok/WARNINGS.md")).contains("forward REF/ALT"));
    }

    @Test void dbnsfpPreservesRawScoresRanksPredAndMissing() throws IOException {
        Path input=put("q","chrom\tpos\tref\talt\nchr11\t130\tG\tA\nchr11\t131\tG\tT\n");
        Path table=put("source","#chr\tpos(1-based)\tref\talt\thg19_pos(1-based)\tBayesDel_addAF_score\tBayesDel_addAF_rankscore\tBayesDel_addAF_pred\tBayesDel_noAF_score\n11\t130\tG\tA\t155\t0.1\t0.7\tD\t.\n");
        assertEquals(0,run("ok","GRCh38",input,"--dbnsfp",table.toString()));
        var r=rows("ok");assertEquals("0.1",r.get(0)[7]);assertEquals("0.7",r.get(0)[11]);assertEquals("D",r.get(0)[13]);
        assertEquals("score_missing",r.get(0)[10]);assertEquals("no_score",r.get(1)[9]);
        assertEquals(2,run("bad","hg19",input,"--dbnsfp",table.toString()));
        assertFalse(Files.exists(dir.resolve("bad/annotations.tsv")));
    }

    @Test void bigWigRequiresIndexedMatchingReferenceAndDistinguishesZeroFromMissing() throws Exception {
        Path v=put("v","chrom\tpos\tref\talt\n1\t2\tC\tA\n1\t2\tG\tA\n1\t3\tG\tA\n1\t4\tT\tT\n");
        Path fa=put("hg19.fa",">chr1\nACGT\n");put("hg19.fa.fai","chr1\t4\t6\t4\t5\n");
        BigWigWriter.write(dir.resolve("NoAFBayesDelMutA.bw"),Map.of("chr1",4L),List.of(new Segment("chr1",1,2,0)),
                new BigWigWriter.Options(true,256,256,100000,true,false),()->{});
        assertEquals(2,run("noref","GRCh37",v,"--model","noAF","--tracks",dir.toString()));
        assertEquals(0,run("good","GRCh37",v,"--model","noAF","--tracks",dir.toString(),"--reference",fa.toString()));
        var r=rows("good");assertEquals("0.0",r.get(0)[8]);assertEquals("ref_mismatch",r.get(1)[10]);
        assertEquals("no_score",r.get(2)[10]);assertEquals("ref_equals_alt",r.get(3)[10]);
    }

    @Test void scoreTableConflictsWrongModelsAbsentSourcesAndExistingOutputsAreActionable() throws IOException {
        Path q=put("q","chrom\tpos\tref\talt\n1\t12\tA\tC\n");
        Path t=put("GRCh37-noAF.tsv","#Chr\tStart\tref\talt\tBayesDel_nsfp33a_noAF\n1\t12\tA\tC\t0.5\n1\t12\tA\tC\t0.6\n");
        assertEquals(2,run("conflict","GRCh37",q,"--model","noAF","--no-af",t.toString()));
        assertTrue(Files.readString(dir.resolve("conflict/WARNINGS.md")).contains("Conflicting duplicate"));
        assertEquals(2,run("flavor","GRCh37",q,"--model","addAF","--add-af",t.toString()));
        assertEquals(3,run("absent","GRCh37",q,"--model","noAF","--no-af",dir.resolve("missing").toString()));
        assertEquals(2,run("absent","GRCh37",q,"--model","noAF","--no-af",t.toString()));
        assertFalse(Files.exists(dir.resolve("absent/annotations.tsv")));
    }

    @Test void metadataConflictsAndUnsupportedAuthorBuildAreRejected() throws IOException {
        Path input=put("v","##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t3\t.\tC\tA\t.\t.\t.\n");
        Path scores=put("GRCh38-noAF.tsv","#Chr\tStart\tref\talt\tBayesDel_nsfp33a_noAF\n1\t3\tC\tA\t-0.11\n");
        assertEquals(2,run("mismatch","GRCh37",input,"--model","noAF","--no-af",scores.toString()));
        assertEquals(0,run("match","GRCh38",input,"--model","noAF","--no-af",scores.toString()));
        assertEquals("-0.11",rows("match").get(0)[8]);
        assertEquals(2,run("unavailable","GRCh38",input,"--model","addAF","--add-af",scores.toString()));
    }
}
