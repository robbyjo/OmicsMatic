/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.nio.charset.StandardCharsets;
import java.security.MessageDigest;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class InterproscanCliTest {
    @TempDir Path dir;
    static String md5(String s) throws Exception {
        return HexFormat.of().formatHex(MessageDigest.getInstance("MD5").digest(s.getBytes(StandardCharsets.US_ASCII)));
    }
    static String row(String signature,String start,String end,String score,String go) throws Exception {
        return String.join("\t","p1",md5("MAVTV"),"5","Pfam",signature,"domain",start,end,score,"T","03-12-2026","IPR000001","description",go,"-")+"\n";
    }
    int run(String... args) { return InterproscanCli.run(args,System.out,System.err); }

    @Test void overlapsMissingProteinsAndScoreTextRule() throws Exception {
        Path fa=Files.writeString(dir.resolve("proteins.fa"),">p0\nMA\n>p1 description\nma\nvtv\n");
        Path tsv=Files.writeString(dir.resolve("hits.tsv"),row("PF00001","1","3","2.0","GO:0000001(InterPro)")+
                row("PF00002","3","5","10.0","GO:0000002|GO:0000001(PANTHER)")+
                row("PF00002","4","5","10.0","GO:0000003"));
        Path out=dir.resolve("out");
        assertEquals(0,run("--method","summarize","--matches",tsv.toString(),"--fasta",fa.toString(),
                "--wheat-selection","true","--out",out.toString()));
        var r=out.resolve("results");
        assertEquals(List.of("p1\tGO:0000002|GO:0000001(PANTHER)"),Files.readAllLines(r.resolve("wheat-example-go.tsv")));
        var proteins=Files.readAllLines(r.resolve("proteins.tsv"));
        assertTrue(proteins.get(1).endsWith("\t2\t0\t\t0\t\t0"));
        assertTrue(proteins.get(2).endsWith("\t5\t3\tPfam\t2\tIPR000001\t5"));
        assertEquals("p1\tGO:0000001\tInterPro,PANTHER",Files.readAllLines(r.resolve("protein-go.tsv")).get(1));
        assertEquals(4,Files.readAllLines(r.resolve("pfam-domains.tsv")).size());
    }
    @Test void rejectWrongSequencesAndMalformedLateCoordinates() throws Exception {
        Path t=Files.writeString(dir.resolve("hits"),row("PF00001","1","3","4.0","GO:0000002"));
        Path fa=Files.writeString(dir.resolve("query"),">p1\nAAAAA\n");
        Path bad=dir.resolve("bad");
        assertEquals(2,run("--method","summarize","--matches",t.toString(),"--fasta",fa.toString(),"--out",bad.toString()));
        assertFalse(Files.exists(bad.resolve("results")));
        assertTrue(Files.readString(bad.resolve("WARNINGS.md")).contains("MD5 mismatch"));
        Files.writeString(t,row("PF00002","2","6","-","-"),StandardOpenOption.APPEND);
        Path late=dir.resolve("late");
        assertEquals(2,run("--method","summarize","--matches",t.toString(),"--out",late.toString()));
        assertFalse(Files.exists(late.resolve("collecting")));
    }
    @Test void missingDependencyAndEmptyMatches() throws Exception {
        var out=dir.resolve("skip");
        assertEquals(3,run("--method","scan","--edition","5.52-86.0","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("setup.py"));
        var nohits=Files.createFile(dir.resolve("nohits.tsv"));
        var empty=dir.resolve("empty");
        assertEquals(0,run("--method","summarize","--matches",nohits.toString(),"--out",empty.toString()));
        assertTrue(Files.readString(empty.resolve("WARNINGS.md")).contains("No signature"));
    }
    @Test void pathwayOnlyColumnRequiresExplicitInterpretation() throws Exception {
        String[] fields=row("PF00001","1","3","2.0","-").stripTrailing().split("\t",-1);
        fields[13]="Reactome: R-HSA-1";
        var path=Files.writeString(dir.resolve("pathways"),String.join("\t",Arrays.copyOf(fields,14))+"\n");
        assertEquals(2,run("--method","summarize","--matches",path.toString(),"--out",dir.resolve("auto").toString()));
        assertEquals(0,run("--method","summarize","--matches",path.toString(),"--extra-column","pathways","--out",dir.resolve("pathways-ok").toString()));
    }
}
