/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Vest4CliTest {
    @TempDir Path root;
    static final String HEADER="#chr\tpos(1-based)\tref\talt\thg19_chr\thg19_pos(1-based)\tEnsembl_transcriptid\tEnsembl_proteinid\taaref\taapos\taaalt\tHGVSp_VEP\tVEST4_score\tVEST4_rankscore\n";
    static final String ROW="11\t10\tA\tG\t11\t2\tENST1;ENST2;ENST3\tENSP1;ENSP2;ENSP3\tR\t1;2;3\tQ\tp.R1Q;.;p.R3Q\t0.25;.;0.95\t0.99\n";
    Path file(String name,String content) throws IOException {return Files.writeString(root.resolve(name),content);}
    int run(String dir,Path input,Path source,String build,String... extra) {
        var args=new ArrayList<>(List.of("annotate","--input",input.toString(),"--out",root.resolve(dir).toString(),"--build",build,"--dbnsfp",source.toString()));
        args.addAll(List.of(extra));
        var stream=new PrintStream(new ByteArrayOutputStream());return Vest4Cli.run(args.toArray(String[]::new),stream,stream);
    }
    List<Map<String,String>> read(String name,String tab) throws IOException {
        var lines=Files.readAllLines(root.resolve(name+"/"+tab+".tsv"));
        String[] header=lines.get(0).split("\t");
        var output=new ArrayList<Map<String,String>>();
        for (String row:lines.subList(1,lines.size())) {
            String[] cells=row.split("\t",-1);assertEquals(header.length,cells.length);
            Map<String,String> map=new HashMap<>();for (int i=0;i<header.length;i++) map.put(header[i],cells[i]);output.add(map);
        }
        return output;
    }

    @Test void retainsOrderedTranscriptVectorsAndKeepsAlleleRankDistinctFromRawScore() throws IOException {
        Path db=file("db",HEADER+ROW);
        Path q=file("q","chrom\tpos\tref\talt\ttranscript\tprotein\nchr11\t10\tA\tG\t.\t.\n11\t10\tA\tG\tENST1\tENSP1\n11\t10\tA\tG\tENST1.1\t.\n11\t10\tA\tG\tENST1\tENSP2\n");
        assertEquals(0,run("all",q,db,"GRCh38"));var tx=read("all","transcripts");var a=read("all","annotations");
        assertEquals(List.of("0.25","NA","0.95","0.25"),tx.stream().map(r->r.get("VEST4_score")).toList());
        assertTrue(tx.stream().allMatch(r->r.get("dbNSFP_variant_rankscore").equals("0.99")));
        assertEquals(List.of("scored","scored","profile_absent","profile_absent"),a.stream().map(r->r.get("status")).toList());
        assertEquals("NA",a.get(0).get("aggregated_score"));assertEquals("2",a.get(0).get("finite_effects"));
        assertTrue(Files.readString(root.resolve("all/WARNINGS.md")).contains("lack a score"));
    }

    @Test void streamsAnotherAssemblyOrZeroBasedIndexAndUsesPrimaryContigAliases() throws IOException {
        var query=file("queries","chrom\tpos\tref\talt\nchr11\t10\tA\tG\n");
        var formats=List.of(new htsjdk.tribble.index.tabix.TabixFormat(0,5,6,6,'#',0),
                new htsjdk.tribble.index.tabix.TabixFormat(htsjdk.tribble.index.tabix.TabixFormat.ZERO_BASED,1,2,2,'#',0),
                new htsjdk.tribble.index.tabix.TabixFormat(0,1,2,2,'#',0));
        for (int i=0;i<formats.size();i++) {
            Path source=root.resolve("data"+i+".tsv.gz");
            var index=new htsjdk.tribble.index.tabix.TabixIndexCreator(formats.get(i));
            try (var bg=new htsjdk.samtools.util.BlockCompressedOutputStream(source.toFile())) {
                bg.write(HEADER.getBytes(java.nio.charset.StandardCharsets.UTF_8));
                int pos=i==0?2:i==1?11:10;
                index.addFeature(new htsjdk.samtools.util.Interval("11",pos,pos),bg.getFilePointer());
                bg.write(ROW.getBytes(java.nio.charset.StandardCharsets.UTF_8));
                index.finalizeIndex(bg.getFilePointer()).write(Path.of(source+".tbi"));
            }
            String label="axis"+i;
            assertEquals(0,run(label,query,source,"GRCh38","--aggregate","max"));
            assertEquals("0.95",read(label,"annotations").get(0).get("aggregated_score"));
            assertEquals(i<2,Files.readString(root.resolve(label+"/WARNINGS.md")).contains("another column or coordinate convention"));
        }
    }

    @Test void computesExplicitMaxMeanOnDistinctConsequencesAndKeepsSourceRowMultiplicity() throws IOException {
        Path q=file("q","chrom\tpos\tref\talt\n11\t10\tA\tG\n");
        Path db=file("db",HEADER+ROW+ROW);
        assertEquals(0,run("mean",q,db,"GRCh38","--aggregate","mean"));
        var r=read("mean","annotations").get(0);assertEquals("6",r.get("matched_slots"));
        assertEquals("0.6",r.get("aggregated_score"));assertEquals("2",r.get("finite_effects"));
        assertEquals("0.99;0.99",r.get("source_record_variant_rankscores"));
        assertEquals(0,run("max",q,db,"GRCh38","--aggregate","max"));
        assertEquals("0.95",read("max","annotations").get(0).get("aggregated_score"));
    }

    @Test void secondaryBuildMatchesActualIndexedFastaAndSecondaryCoordinates() throws IOException {
        Path db=file("db",HEADER+ROW);
        Path q=file("q","chrom\tpos\tref\talt\n11\t2\tA\tG\n11\t2\tC\tG\n");
        Path fa=file("hg19.fa",">11\nCACG\n");file("hg19.fa.fai","11\t4\t4\t4\t5\n");
        assertEquals(2,run("needsRef",q,db,"hg19"));
        assertEquals(0,run("mapped",q,db,"GRCh37","--reference",fa.toString(),"--aggregate","max"));
        var r=read("mapped","annotations");assertEquals("0.95",r.get(0).get("aggregated_score"));assertEquals("ref_mismatch",r.get(1).get("status"));
    }

    @Test void rejectsShortScoreVectorsAndConflictsAndSkipsUnavailableReference() throws IOException {
        Path q=file("q","chrom\tpos\tref\talt\n11\t10\tA\tG\n");
        Path db=file("malformed.tsv",HEADER+ROW.replace("0.25;.;0.95","0.25;0.95"));
        assertEquals(2,run("bad",q,db,"GRCh38"));assertFalse(Files.exists(root.resolve("bad/transcripts.tsv")));
        assertTrue(Files.readString(root.resolve("bad/WARNINGS.md")).contains("Ensembl transcripts"));
        Path ok=file("good",HEADER+ROW+ROW.replace("0.25;","0.24;"));
        assertEquals(2,run("conflicts",q,ok,"GRCh38"));assertTrue(Files.readString(root.resolve("conflicts/WARNINGS.md")).contains("Conflicting"));
        assertEquals(3,run("absent",q,root.resolve("not-there"),"GRCh38"));
    }

    @Test void distinguishesUncoveredWrongReferenceIndelAndMultiallelicAlternates() throws IOException {
        Path q=file("q.vcf","##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n11\t10\tx\tA\tG,T,A,AT\t.\t.\t.\n11\t11\ty\tA\tT\t.\t.\t.\n11\t10\tz\tC\tG\t.\t.\t.\n");
        Path db=file("db",HEADER+ROW);assertEquals(0,run("ok",q,db,"GRCh38"));var rows=read("ok","annotations");
        assertEquals(List.of("scored","alt_absent","ref_equals_alt","unsupported_allele","position_absent","source_ref_mismatch"),
                rows.stream().map(r->r.get("status")).toList());assertEquals("4",rows.get(3).get("alt_index"));
        String prior=Files.readString(root.resolve("ok/annotations.tsv"));
        assertEquals(2,run("ok",q,db,"GRCh38"));assertEquals(prior,Files.readString(root.resolve("ok/annotations.tsv")));
    }
}
