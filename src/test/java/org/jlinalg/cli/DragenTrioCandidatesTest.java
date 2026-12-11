/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DragenTrioCandidatesTest {
    @TempDir Path dir;
    static final String HEADER="""
            ##fileformat=VCFv4.2
            ##INFO=<ID=MAXAF,Number=A,Type=Float,Description="Population frequency">
            ##INFO=<ID=ABS,Number=A,Type=Integer,Description="Confirmed absent from both population versions">
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMother\tChild\tFather
            """;
    static final String PARENT="0/0:20,0:10:20:PASS:.:.";
    static final String CHILD="0/1:11,9:10:20:PASS:DeNovo:2.01";
    String row(int pos,String alt,String qual,String info,String child,String mother,String father) {
        return String.join("\t","1",Integer.toString(pos),".","G",alt,qual,"PASS",info,"GT:AD:DP:GQ:FT:DN:DQ",mother,child,father)+"\n";
    }
    int run(Path vcf,String dest,String profile,String... extra) {
        var args=new ArrayList<>(List.of("--input",vcf.toString(),"--out",dir.resolve(dest).toString(),
                "--mother","Mother","--child","Child","--father","Father","--profile",profile,
                "--maf-info","MAXAF","--absent-info","ABS"));
        args.addAll(List.of(extra));
        return DragenTrioCandidates.run(args.toArray(String[]::new),System.out,System.err);
    }
    List<String> decisions(String dest,String file) throws IOException {
        return Files.readAllLines(dir.resolve(dest).resolve(file)).stream().skip(1)
                .map(r->r.split("\t",-1)[28]).toList();
    }
    @Test void thresholdsAndMissingEvidence() throws Exception {
        var rows=HEADER
                +row(1,"A","30","MAXAF=0.0009",CHILD,PARENT,PARENT)
                +row(2,"A","30","MAXAF=0.001",CHILD,PARENT,PARENT)
                +row(3,"A","30","ABS=1",CHILD,PARENT,PARENT)
                +row(4,"A","30",".",CHILD,PARENT,PARENT)
                +row(5,"A","30","ABS=1",CHILD,PARENT.replace("20,0","19,1"),PARENT)
                +row(6,"A","30","ABS=1",CHILD.replace("2.01","2"),PARENT,PARENT)
                +row(7,"A","30","ABS=1",CHILD,PARENT.replace("PASS","."),PARENT)
                +row(8,"A","30","ABS=1",CHILD,PARENT.replace("0/0","0"),PARENT)
                +row(9,"A","30","ABS=1",CHILD,PARENT.replace("20,0","."),PARENT)
                +row(10,"A","30","MAXAF=0.005",CHILD,PARENT,PARENT)
                +row(11,"<NON_REF>",".",".",CHILD,PARENT,PARENT);
        Path file=dir.resolve("in.gz");
        try(var stream=new GZIPOutputStream(Files.newOutputStream(file))) { stream.write(rows.getBytes(java.nio.charset.StandardCharsets.UTF_8)); }
        assertEquals(0,run(file,"p208","p208"));
        assertEquals(List.of("CANDIDATE","FREQUENCY_EXCLUDED","CANDIDATE","FREQUENCY_UNASSESSED","QC_FAILED",
                "QC_FAILED","QC_UNASSESSED","QC_FAILED","QC_UNASSESSED","FREQUENCY_EXCLUDED"),decisions("p208","audit.tsv"));
        assertEquals(2,decisions("p208","candidates.tsv").size());
        assertEquals(0,run(file,"p222","p222","--parent-ft","site-if-missing"));
        assertEquals(4,decisions("p222","candidates.tsv").size());
        assertEquals(0,run(file,"strict","p208","--qual-rule","greater-than"));
        assertEquals(0,decisions("strict","trio-qc.tsv").size());
    }
    @Test void multiallelicAndAmbiguousGenotypes() throws Exception {
        var m="0|0:95,5,0:100:99:PASS:.:.";
        var c="0/2:15,0,2:17:30:PASS:DeNovo:4";
        Path vcf=Files.writeString(dir.resolve("multi.vcf"),HEADER
                +row(1,"A,C","55","MAXAF=0.9,0.00001",c,m,m)
                +row(2,"A,C","55","MAXAF=0,0",c.replace("0/2","1/2"),m.replace("95,5","100,0"),m.replace("95,5","100,0"))
                +row(3,"A,C","55","MAXAF=0,0",c.replace("0/2","./2"),m,m));
        assertEquals(0,run(vcf,"allele","p208"));
        assertEquals(List.of("QC_FAILED","CANDIDATE","QC_UNASSESSED","QC_UNASSESSED","QC_FAILED","QC_UNASSESSED"),decisions("allele","audit.tsv"));
        assertEquals(0,run(vcf,"all","p208","--parent-ab","all-alt"));
        assertTrue(decisions("all","candidates.tsv").isEmpty());
    }
    @Test void failsTransactionOnConflictingOrMalformedEvidence() throws Exception {
        for (var bad:List.of("ABS=1;MAXAF=0.01","MAXAF=0.8,0.2","MAXAF=1.01","ABS=2")) {
            Path vcf=Files.writeString(dir.resolve("bad.vcf"),HEADER+row(1,"A","31","MAXAF=0",CHILD,PARENT,PARENT)
                    +row(2,"A","31",bad,CHILD,PARENT,PARENT));
            String dest="fail"+bad.hashCode();
            assertEquals(2,run(vcf,dest,"p208"));
            assertFalse(Files.exists(dir.resolve(dest).resolve("candidates.tsv")));
            assertTrue(Files.readString(dir.resolve(dest).resolve("WARNINGS.md")).contains("FAIL2"));
        }
    }
}
