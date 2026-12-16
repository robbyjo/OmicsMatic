/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class HaploviewPairsTest {
    @TempDir Path dir;
    private static final String SAME="0|1\t0|1\t0|1\t0|1\t0|1\t0|1\t0|0\t1|1";
    private static final String FLIP="1|0\t1|0\t1|0\t0|1\t0|1\t0|1\t0|0\t1|1";

    private void vcf(String... records)throws IOException {
        Files.writeString(dir.resolve("input.vcf"),"##fileformat=VCFv4.2\n##contig=<ID=1,length=1000000>\n"+
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"+
            "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n"+
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\tS1\tS2\tS3\tS4\tS5\tS6\tS7\n"+
            String.join("\n",records)+"\n");
    }
    private String row(int pos,String name,String calls) {
        return "1\t"+pos+"\t"+name+"\tA\tC\t.\tPASS\t.\tGT\t"+calls;
    }
    private int run(String folder,String... options) {
        var args=new ArrayList<>(List.of("pairs","--vcf",dir.resolve("input.vcf").toString(),"--chr","1","--out",dir.resolve(folder).toString()));
        args.addAll(List.of(options));
        return HaploviewCli.run(args.toArray(String[]::new),System.out,System.err);
    }

    @Test void originalPhasedAndUnphasedCellsAndTint() throws IOException {
        vcf(row(100,"m1",SAME),row(200,"m2",FLIP),row(300,"m3",SAME));
        assertEquals(0,run("em"));
        assertEquals(List.of("m1\tm2\t1.0\t3.01\t1.0\t0.61\t1.0\t100\t6.02",
            "m1\tm3\t1.0\t3.01\t1.0\t0.61\t1.0\t200\t-",
            "m2\tm3\t1.0\t3.01\t1.0\t0.61\t1.0\t100\t6.02"),Files.readAllLines(dir.resolve("em/pairs.LD")).subList(1,4));
        assertEquals(0,run("phase","--phase","phased"));
        var table=Files.readAllLines(dir.resolve("phase/pairs.LD"));
        assertEquals("m1\tm2\t0.25\t0.22\t0.062\t0.02\t0.6\t100\t5.04",table.get(1));
        assertEquals("m1\tm3\t1.0\t4.82\t1.0\t0.67\t1.0\t200\t-",table.get(2));
    }

    @Test void duplicatePositionStrictDistanceAndExactRosters() throws IOException {
        vcf(row(20,"early",SAME),row(20,"winner",SAME),row(1019,"just-in",SAME),row(1020,"edge",FLIP),
            row(5000,"unselected",SAME));
        Files.writeString(dir.resolve("ids"),"S0\nS1\nS2\nS3\nS4\nS5\nS6\nS7\n");
        Files.writeString(dir.resolve("names"),"early\nwinner\njust-in\nedge\n");
        assertEquals(0,run("boundary","--samples",dir.resolve("ids").toString(),"--markers",dir.resolve("names").toString(),"--max-distance-kb","1"));
        var lines=Files.readAllLines(dir.resolve("boundary/pairs.LD"));
        assertEquals(3,lines.size());assertTrue(lines.get(1).startsWith("winner\tjust-in\t"));assertTrue(lines.get(2).startsWith("just-in\tedge\t"));
        assertTrue(Files.readString(dir.resolve("boundary/markers.tsv")).contains("false\tduplicate_position"));
        Files.writeString(dir.resolve("names"),"absent\n");assertEquals(2,run("bad","--markers",dir.resolve("names").toString()));
        assertFalse(Files.exists(dir.resolve("bad/pairs.LD")));
    }

    @Test void rejectsUnknownPhaseAndOnlyPublishesDiagnostics() throws IOException {
        vcf(row(100,"unphased",SAME.replace('|','/')));
        assertEquals(2,run("unsafe","--phase","phased"));assertFalse(Files.exists(dir.resolve("unsafe/markers.tsv")));
        String a=row(100,"a",SAME).replace("GT\t","GT:PS\t").replaceAll("([01]\\|[01])","$1:100");
        vcf(a,a.replace("100\ta","101\tb").replace(":100",":101"));
        assertEquals(2,run("split","--phase","phased"));assertTrue(Files.readString(dir.resolve("split/WARNINGS.md")).contains("Phase-set change"));
        Files.delete(dir.resolve("input.vcf"));assertEquals(3,run("missing"));assertFalse(Files.exists(dir.resolve("missing/pairs.LD")));
    }

    @Test void qcAndPairDegeneracy() throws IOException {
        vcf(row(100,"a","0|0\t0|0\t0|0\t0|0\t1|1\t1|1\t.|.\t.|."),
            row(200,"b","0|0\t0|0\t0|0\t0|0\t.|.\t.|.\t1|1\t1|1"));
        assertEquals(0,run("pair","--min-hwe","0","--min-call-rate","0.759"));
        assertEquals("a\tb\t1.0\t0.0\t0.0\t0.0\t0.0\t100\t0.0",Files.readAllLines(dir.resolve("pair/pairs.LD")).get(1));
        assertEquals(0,run("qc","--min-call-rate","0.9"));
        assertEquals(1,Files.readAllLines(dir.resolve("qc/pairs.LD")).size());assertTrue(Files.readString(dir.resolve("qc/WARNINGS.md")).contains("No polymorphic marker pairs"));
    }
}
