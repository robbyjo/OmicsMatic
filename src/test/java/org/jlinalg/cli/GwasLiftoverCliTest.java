/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GwasLiftoverCliTest {
    @TempDir Path tmp;
    private static final String CHAIN = """
            chain 40000000000 chr1 30 + 2 13 chr2 30 + 10 20 2
            5 2 1
            4

            chain 800 chr1 30 + 3 5 chr3 100 - 20 22 5
            2

            chain 300 chrX 20 + 1 6 chr2 30 - 12 17 6
            5
            """;
    private Path file(String name, String content) throws Exception {
        return Files.writeString(tmp.resolve(name),content);
    }
    private Path run(int expected, String... args) throws Exception {
        Path dest = tmp.resolve("result");
        var command = new ArrayList<>(List.of(args));
        command.addAll(List.of("--out",dest.toString()));
        var err = new ByteArrayOutputStream();
        assertEquals(expected,GwasLiftoverCli.run(command.toArray(String[]::new),System.out,new PrintStream(err)),err.toString());
        if (expected != 0) {
            assertTrue(err.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
            assertTrue(Files.exists(dest.resolve("WARNINGS.md")));
            assertFalse(Files.exists(dest.resolve("mappings.tsv")));
            assertFalse(Files.exists(dest.resolve("alleles.tsv")));
        }
        return dest;
    }
    private String target() throws Exception {
        var p = file("target.fa",">chr2\n"+"A".repeat(30)+"\n");
        file("target.fa.fai","chr2\t30\t6\t30\t31\n");
        return p.toString();
    }
    private String chain() throws Exception { return file("test.chain",CHAIN).toString(); }
    private String snvs(String data) throws Exception {
        return file("snv.tsv","id\tchrom\tpos\tstrand\tref\talt\tbeta\teaf\n"+data).toString();
    }

    @Test void inclusiveStartExclusiveEndAndGap() throws Exception {
        var map = new GwasLiftoverIndex(Path.of(chain()));
        assertTrue(map.lookup("chr1",1,"+").isEmpty());
        assertEquals(10,map.lookup("chr1",2,"+").get(0).position());
        assertEquals(14,map.lookup("chr1",6,"+").get(0).position());
        assertTrue(map.lookup("chr1",7,"+").isEmpty());
        assertTrue(map.lookup("chr1",8,"+").isEmpty());
        assertEquals(16,map.lookup("chr1",9,"+").get(0).position());
        assertEquals(19,map.lookup("chr1",12,"+").get(0).position());
        assertTrue(map.lookup("chr1",13,"+").isEmpty());
    }
    @Test void negativeOrientationAndLongScore() throws Exception {
        var hits = new GwasLiftoverIndex(Path.of(chain())).lookup("chr1",4,"-");
        assertEquals(2,hits.size());
        assertEquals(40000000000L,hits.get(0).score());
        assertEquals("-",hits.get(0).strand());
        assertEquals(78,hits.get(1).position());
        assertEquals("+",hits.get(1).strand());
    }
    @Test void unknownIsDistinctFromGapAndDuplicatesRemain() throws Exception {
        var p = file("x.tsv","id\tchrom\tpos\na\tchr1\t4\na\tchr1\t4\nb\t1\t5\nc\tchr1\t9\n");
        var d = run(0,"points","--input",p.toString(),"--chain",chain());
        assertEquals(5,Files.readAllLines(d.resolve("mappings.tsv")).size());
        String statuses = Files.readString(d.resolve("status.tsv"));
        for (String s : List.of("unknown-contig","unmapped","ambiguous")) assertTrue(statuses.contains(s));
        assertTrue(Files.exists(d.resolve("WARNINGS.md")));
    }
    @Test void zeroCoordinates() throws Exception {
        var p = file("p.tsv","id\tchrom\tpos\nx\tchrX\t1\n");
        var d = run(0,"points","--base","0","--input",p.toString(),"--chain",chain());
        assertEquals("1\tx\t1\tchr2\t17\t-\t300\t6",Files.readAllLines(d.resolve("mappings.tsv")).get(1));
    }
    @Test void correctOnlyUniqueSnvs() throws Exception {
        var d = run(0,"alleles","--input",snvs("a\tchr1\t3\t+\tG\tA\t1.25\t0.25\n"
                +"b\tchrX\t2\t+\tT\tG\t2\t0.5\nc\tchr1\t4\t+\tA\tC\t0\t0.5\n"),
                "--target",target(),"--chain",chain());
        var lines = Files.readAllLines(d.resolve("alleles.tsv"));
        assertEquals(3,lines.size());
        assertEquals("1\ta\tchr2\t11\tA\tG\t-1.25\t0.75\tswap",lines.get(1));
        assertEquals("2\tb\tchr2\t18\tA\tC\t2.0\t0.5\tkeep-complement",lines.get(2));
        assertTrue(Files.readString(d.resolve("status.tsv")).contains("ambiguous"));
    }
    @Test void sameBuildAndWrongReference() throws Exception {
        var d = run(0,"alleles","--input",snvs("x\tchr2\t5\t+\tG\tC\t0\t0.4\ny\tchr2\t31\t+\tA\tC\t1\t0.5\n"
                +"z\tchr2\t1\t+\tAA\tG\t1\t0.5\n"),"--target",target());
        assertEquals(1,Files.readAllLines(d.resolve("alleles.tsv")).size());
        String status = Files.readString(d.resolve("status.tsv"));
        for (var s : List.of("reference-mismatch","outside-reference","unsupported-alleles")) assertTrue(status.contains(s));
    }
    @Test void invalidFrequency() throws Exception {
        run(2,"alleles","--input",snvs("a\tchr2\t4\t+\tA\tG\t0\t1.2\n"),"--target",target());
    }
    @Test void wrongBounds() throws Exception {
        run(2,"points","--chain",chain(),"--input",file("x","id\tchrom\tpos\nx\tchr1\t0\n").toString());
    }
    @Test void malformedChain() throws Exception {
        run(2,"points","--chain",file("bad",CHAIN.replace("5 2 1","5 1 1")).toString(),"--input",snvs(""));
    }
    @Test void missingIndex() throws Exception {
        run(3,"alleles","--target",file("ref.fa",">chr2\nA\n").toString(),"--input",snvs(""));
    }
    @Test void missingChain() throws Exception {
        run(3,"points","--input",snvs(""),"--chain",tmp.resolve("absent").toString());
    }
    @Test void missingProvider() throws Exception {
        run(3,"transanno-genes","--transanno",tmp.resolve("absent").toString(),"--chain",chain(),"--format","gtf",
            "--input",file("x.gtf","chr1\tt\tgene\t1\t8\t.\t+\t.\tgene_id \"x\";\n").toString());
    }
    @Test void invalidVcf() throws Exception {
        run(2,"bcftools","--bcftools","absent","--chain",chain(),"--input",file("bad.vcf","chr1\t1\tbad\n").toString(),
                "--source",target(),"--target",target());
    }
}
