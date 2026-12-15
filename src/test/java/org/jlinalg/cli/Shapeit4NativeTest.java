/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Shapeit4NativeTest {
    @TempDir Path work;
    String header(String names) {
        return "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+names+"\n";
    }
    String row(String chr,int pos,String format,String calls) {
        return chr+"\t"+pos+"\t.\tA\tG\t.\tPASS\t.\t"+format+"\t"+calls+"\n";
    }
    Path file(String name,String data) throws IOException {
        var p=work.resolve(name);
        if (name.endsWith(".gz")) {
            try(var out=new GZIPOutputStream(Files.newOutputStream(p))) { out.write(data.getBytes(java.nio.charset.StandardCharsets.UTF_8)); }
        } else Files.writeString(p,data);
        return p;
    }
    int run(Path a,Path b,String name) {
        return Shapeit4Native.run(new String[]{"--estimated",a.toString(),"--truth",b.toString(),"--out",
                work.resolve(name).toString()},System.out,System.err);
    }
    List<String> lines(String product) throws IOException { return Files.readAllLines(work.resolve(product)); }
    Map<String,String> summary(String output) throws IOException {
        var file=lines(output+"/summary.tsv");
        var keys=file.get(0).split("\t");var vals=file.get(1).split("\t");
        var result=new HashMap<String,String>();
        for (int i=0;i<keys.length;i++) result.put(keys[i],vals[i]);
        return result;
    }
    @Test void interveningHomozygotesAndNoCallsDoNotCreateOrErasePhaseSwitches() throws IOException {
        String[] e={"0|1","1|1","0/1","1|0","0/.","0|1","1|0","1"};
        String[] t={"1|0","1/1","1|0","1|0","1|0","0|1","1|1","1"};
        var a=new StringBuilder(header("P"));var b=new StringBuilder(header("P"));
        for(int i=0;i<e.length;i++) { a.append(row("1",i+1,"GT",e[i])); b.append(row("1",i+1,"GT",t[i])); }
        assertEquals(0,run(file("a.vcf.gz",a.toString()),file("b.vcf",b.toString()),"x"));
        var v=summary("x");assertEquals("6",v.get("paired_genotypes")); assertEquals("5",v.get("concordant_genotypes"));
        assertEquals("1",v.get("missing_genotypes"));assertEquals("1",v.get("nondiploid_genotypes"));
        assertEquals("1",v.get("unphased_heterozygotes"));assertEquals("2",v.get("switch_opportunities"));
        assertEquals("1",v.get("switch_errors"));assertEquals("0.5",v.get("switch_error_rate"));
        assertTrue(lines("x/switches.tsv").contains("P\t1\t.\t.\t1\t4"));
    }
    @Test void globallyReversedHaplotypesHaveZeroSwitchesAndSamplesJoinByName() throws IOException {
        var a=new StringBuilder(header("B\tA\tonly_a"));var b=new StringBuilder(header("A\tonly_b\tB"));
        for (int i=1;i<=3;i++) {
            a.append(row("20",i,"GT","1|0\t0|1\t0/0"));
            b.append(row("20",i,"GT","1|0\t0/0\t0|1"));
        }
        assertEquals(0,run(file("a",a.toString()),file("b",b.toString()),"x"));
        assertEquals("0",summary("x").get("switch_errors"));assertEquals("4",summary("x").get("switch_opportunities"));
        assertTrue(lines("x/membership.tsv").containsAll(List.of("A\tSHARED","B\tSHARED","only_a\tESTIMATED_ONLY","only_b\tTRUTH_ONLY")));
    }
    @Test void explicitSetsCanInterleaveAndAnImplicitSetAndChromosomeStartNewBlocks() throws IOException {
        var a=new StringBuilder(header("P"));var b=new StringBuilder(header("P"));
        String[] ap={"1","2","1","1",".","1"}, bp={"q","q","q","r","q","q"};
        for(int i=0;i<ap.length;i++){
            String c=i==5?"2":"1";
            a.append(row(c,i+1,"GT:PS",(i<2?"0|1":"1|0")+":"+ap[i]));
            b.append(row(c,i+1,"GT:PS","0|1:"+bp[i]));
        }
        assertEquals(0,run(file("a",a.toString()),file("b",b.toString()),"x"));
        assertEquals("5",summary("x").get("phase_blocks"));assertEquals("1",summary("x").get("switch_opportunities"));
        assertEquals("1",summary("x").get("switch_errors"));assertTrue(lines("x/switches.tsv").contains("P\t1\t1\tq\t1\t3"));
    }
    @Test void literalAllelesDuplicateKeysAndMultipleMatchedKeysAtOnePosition() throws IOException {
        String first=row("1",1,"GT","0|1");
        String second=first.replace("\tG\t","\tT\t");
        String dup=row("1",2,"GT","0|1");
        String multi=row("1",3,"GT","0|1").replace("\tG\t","\tG,T\t");
        Path a=file("a",header("P")+first+second+dup+dup+multi+row("1",4,"GT","0|1"));
        Path b=file("b",header("P")+second+first+dup+row("1",4,"GT","0|1").replace("\tA\tG\t","\tG\tA\t"));
        assertEquals(0,run(a,b,"x"));
        var v=summary("x");assertEquals("2",v.get("paired_genotypes"));assertEquals("2",v.get("ambiguous_position_heterozygotes"));
        assertEquals("NA",v.get("switch_error_rate"));
        var issues=lines("x/unmatched.tsv");
        assertEquals(3,issues.stream().filter(s->s.endsWith("\tDUPLICATE_KEY")).count());
        assertEquals(2,issues.stream().filter(s->s.endsWith("\tALLELE_MISMATCH")).count());
        assertTrue(issues.stream().anyMatch(s->s.endsWith("\tMULTIALLELIC")));
    }
    @Test void emptySharedSampleSetAndAbsentGtHaveHonestDenominators() throws IOException {
        var a=file("a",header("P")+row("chrX",7,"DS","0.6"));
        var b=file("b",header("P")+row("chrX",7,"GT","1/0"));
        assertEquals(0,run(a,b,"missing"));
        assertEquals("1",summary("missing").get("missing_genotypes"));assertEquals("NA",summary("missing").get("genotype_concordance"));
        var c=file("c",header("Q")+row("chrX",7,"GT","0|1"));
        assertEquals(0,run(a,c,"disjoint"));assertEquals("0",summary("disjoint").get("matched_calls"));
        assertEquals(1,lines("disjoint/samples.tsv").size());
    }
    @Test void invalidInputsProduceNoScientificOutputs() throws IOException {
        var b=file("b",header("P")+row("20",4,"GT","1|0"));
        var a=file("a",header("P")+row("20",4,"GT","0|2"));
        assertEquals(2,run(a,b,"failgt"));assertFalse(Files.exists(work.resolve("failgt/summary.tsv")));
        var c=file("c",header("P")+row("20",4,"GT","0/1")+row("20",3,"GT","0/1"));
        assertEquals(2,run(c,b,"sort"));assertEquals(3,run(work.resolve("lost"),b,"absent"));
        assertEquals(2,run(b,b,"same"));
    }
}
