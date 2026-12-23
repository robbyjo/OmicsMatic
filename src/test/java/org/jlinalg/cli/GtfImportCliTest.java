/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GtfImportCliTest {
    @TempDir Path root;

    private static final String GTF = """
            ##description: test
            chr2\tT\texon\t2\t5\t.\t+\t.\tgene_id "G.1"; gene_name "B"; tag "first"; tag "last";
            chr2\tT\tgene\t1\t5\t2.5\t-\t0\tgene_id "G.1"; gene_name "A";
            chr2\t.\tCDS\t2\t3\t.\t.\t1\tgene_id "G.2"; gene_name "B";
            chr2\tA\tgene\t2\t9\t.\t+\t.\tgene_id "other"; gene_id "G.1"; gene_name "B";
            chr3\tA\tgene\t4\t9\t.\t+\t.\tgene_id "G.3";
            chr3\tA\tgene\t4\t9\t.\t+\t.\tgene_name "NA";
            """;

    private Path run(int code,String method,String gtf,String results,String... extra) throws Exception {
        var dir = root.resolve("out");
        var args = new ArrayList<>(List.of("--out",dir.toString(),"--method",method,"--no-log","--no-config"));
        if (gtf!=null) {
            Path path=root.resolve("data.gtf.gz");
            try (var stream = new GZIPOutputStream(Files.newOutputStream(path))) {
                stream.write(gtf.getBytes(java.nio.charset.StandardCharsets.UTF_8));
            }
            args.addAll(List.of("--gtf",path.toString()));
        }
        if (results!=null)
            args.addAll(List.of("--results",Files.writeString(root.resolve("in.tsv"),results).toString()));
        args.addAll(Arrays.asList(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code,RtracklayerCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        if (code!=0) {
            String token = code==3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(token));
            assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains(token));
            try (var files = Files.list(dir)) {
                assertFalse(files.anyMatch(f -> f.toString().endsWith(".tsv")));
            }
        }
        return dir;
    }

    @Test void distinctAcrossAllRowsWithoutChangingIdentifiers() throws Exception {
        Path d = run(0,"gtf",GTF,null);
        assertEquals(List.of("gene_id\tgene_name","G.1\tB","G.1\tA","G.2\tB","G.3\tNA","NA\tNA"),
                Files.readAllLines(d.resolve("genes.tsv")));
        assertEquals("5\ttrue\tfalse",Files.readAllLines(d.resolve("gene-status.tsv")).get(5));
        assertFalse(Files.exists(d.resolve("annotated.tsv")));
        String warn = Files.readString(d.resolve("WARNINGS.md"));
        assertTrue(warn.contains("REPEATED ATTRIBUTES") && warn.contains("MULTIPLE NAMES"));
    }

    @Test void exactLeftJoinRetainsDuplicatesUnmatchedMissingAndBlankFields() throws Exception {
        String input = "count\tgene_id\tqc\n003\tG.1\t\n-2\tG\tA\n5\tG.3\tB\n0\tG.1\tC\n4\t\tD\n1\tNA\tE\n";
        Path d = run(0,"gtf",GTF,input);
        assertEquals(List.of("count\tgene_id\tqc\tgene_name","003\tG.1\t\tB","003\tG.1\t\tA",
                "-2\tG\tA\tNA","5\tG.3\tB\tNA","0\tG.1\tC\tB","0\tG.1\tC\tA","4\t\tD\tNA",
                "1\tNA\tE\tNA"), Files.readAllLines(d.resolve("annotated.tsv")));
        var log = Files.readAllLines(d.resolve("join-audit.tsv"));
        assertEquals("3\t2\tNA\t0\tunmatched",log.get(3));
        assertEquals("4\t3\t4\t1\tmissing_name",log.get(4));
        assertEquals("7\t5\t5\t1\tmatched",log.get(7));
        assertEquals("8\t6\tNA\t0\tunmatched",log.get(8));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("EXPANDED"));
    }

    @Test void existingNamesReceiveSuffixes() throws Exception {
        var d = run(0,"gtf",GTF,"gene_name\tgene_id\nother\tG.2\n");
        assertEquals("gene_name.x\tgene_id\tgene_name.y\nother\tG.2\tB\n",Files.readString(d.resolve("annotated.tsv")));
    }

    @Test void exactRangesAndLastAttribute() throws Exception {
        var d = run(0,"gtf-ranges",GTF,null,"--attributes","gene_id,tag,extra");
        var r = Files.readAllLines(d.resolve("ranges.tsv"));
        assertEquals(7,r.size());
        assertEquals("chr2\t2\t5\t4\t+\tT\texon\tNA\tNA\tG.1\tlast\tNA",r.get(1));
        assertEquals("chr2\t1\t5\t5\t-\tT\tgene\t2.5\t0\tG.1\tNA\tNA",r.get(2));
        assertEquals("chr2\t2\t3\t2\t*\tNA\tCDS\tNA\t1\tG.2\tNA\tNA",r.get(3));
        assertFalse(Files.exists(d.resolve("genes.tsv")));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("ABSENT ATTRIBUTES"));
    }

    @Test void headerOnly() throws Exception {
        var d = run(0,"gtf",GTF,"gene_id\n");
        assertEquals("gene_id\tgene_name\n",Files.readString(d.resolve("annotated.tsv")));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("EMPTY INPUT"));
    }

    @Test void noFile() throws Exception { run(3,"gtf",null,null); }
    @Test void missingTable() throws Exception { run(3,"gtf",GTF,null,"--results",root.resolve("missing").toString()); }
    @Test void lateMalformedRecord() throws Exception { run(2,"gtf-ranges",GTF+"malformed\n",null); }
    @Test void lateRaggedResults() throws Exception { run(2,"gtf",GTF,"gene_id\tp\nG.1\t1\nG.2\n"); }
    @Test void wrongKey() throws Exception { run(2,"gtf",GTF,"gene\tp\nG\t1\n"); }
    @Test void duplicateKey() throws Exception { run(2,"gtf",GTF,"gene_id\tgene_id\nG\t1\n"); }
    @Test void noNames() throws Exception { run(2,"gtf",GTF.replace("gene_name","other_name"),null); }
    @Test void repeatedAttributes() throws Exception { run(2,"gtf-ranges",GTF,null,"--attributes","tag,tag"); }
    @Test void reservedAttribute() throws Exception { run(2,"gtf-ranges",GTF,null,"--attributes","type"); }
    @Test void misplacedJoin() throws Exception { run(2,"gtf-ranges",GTF,"gene_id\n"); }
    @Test void emptyRanges() throws Exception { run(2,"gtf-ranges","# header only\n",null); }
}
