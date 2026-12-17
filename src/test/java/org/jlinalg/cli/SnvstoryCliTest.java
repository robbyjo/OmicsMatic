/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.*;
import static org.junit.jupiter.api.Assertions.*;

class SnvstoryCliTest {
    @TempDir Path root;
    static final String H = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n";
    static final String R = "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT:DP\t1|1:4\t0/.:4\n";

    @ParameterizedTest
    @CsvSource({"1|1,2","1/1:31,2","0/1,1","1|0,1","0|0,0","./.,0",".|.,0","0/.,1","1/2,1","2/2,2"})
    void genotypeCoding(String g,int expected) throws IOException {
        assertEquals(expected,SnvstoryCli.genotype(g));
    }

    @ParameterizedTest
    @ValueSource(strings={"1","0|11","A/G","1-1","0/1/1","1:20"})
    void malformed(String g) {
        assertThrows(IOException.class,()-> SnvstoryCli.genotype(g));
    }

    @Test void orderAndConversion() throws Exception {
        var list=List.of(new SnvstoryCli.Sample("b",10),new SnvstoryCli.Sample("a",9));
        var p=Files.writeString(root.resolve("test.vcf"),H+R);
        var g=SnvstoryCli.genotypes(p,list,Map.of("1_90_A_G",1,"2_42_C_T",0),Map.of("chr1_100_A_G","1_90_A_G"));
        assertEquals(1,g.matched());
        assertEquals(1,g.partial());
        assertArrayEquals(new byte[]{0,1},g.dosage()[0]);
        assertArrayEquals(new byte[]{0,2},g.dosage()[1]);
    }

    @Test void repeatedHeaderWithReorderedSamples() throws Exception {
        String reversed=H.replace("\ta\tb\n","\tb\ta\n");
        var p=Files.writeString(root.resolve("joined.vcf"),H+R+reversed+R);
        var ex=assertThrows(IOException.class,()->SnvstoryCli.genotypes(p,
                List.of(new SnvstoryCli.Sample("a",9)),Map.of("chr1_100_A_G",0),Map.of()));
        assertTrue(ex.getMessage().contains("Repeated #CHROM"));
    }

    @Test void changedSelectionBetweenPasses() throws Exception {
        var p=Files.writeString(root.resolve("changed.vcf"),H+R);
        var ex=assertThrows(IOException.class,()->SnvstoryCli.genotypes(p,
                List.of(new SnvstoryCli.Sample("a",10)),Map.of("chr1_100_A_G",0),Map.of()));
        assertTrue(ex.getMessage().contains("sample columns changed"));
    }

    @Test void lastWins() throws Exception {
        var p=Files.writeString(root.resolve("test.vcf"),H+R+R.replace("1|1","0/0"));
        var g=SnvstoryCli.genotypes(p,List.of(new SnvstoryCli.Sample("a",9)),Map.of("chr1_100_A_G",0),Map.of());
        assertEquals(1,g.matched());
        assertEquals(1,g.repeated());
        assertEquals(0,g.nonzero()[0]);
    }

    private int invoke(String... args) {
        var sink=new PrintStream(new ByteArrayOutputStream());
        return SnvstoryCli.run(args,sink,sink);
    }

    @ParameterizedTest
    @CsvSource({"37,all,17","38,all,16","37,continental,8","38,continental,7","37,gnomad,6","38,gnomad,7"})
    void referenceOrder(String build,String profile,int size) throws Exception {
        Path dir=root.resolve("refs");
        assertEquals(0,invoke("references","--build",build,"--models",profile,"--out",dir.toString()));
        var lines=Files.readAllLines(dir.resolve("references.tsv"));
        assertEquals(size+1,lines.size());
        var names=new HashSet<String>();
        for (var line:lines.subList(1,lines.size())) {
            String[] v=line.split("\t");
            assertTrue(names.add(v[0]));
            assertTrue(Long.parseLong(v[1])>0);
            assertTrue(v[2].matches("[a-f0-9]{64}"));
            assertTrue(v[3].endsWith(v[0]));
        }
    }

    @ParameterizedTest
    @CsvSource({"valid,3","bad,2","missing,3","dup,2","absent,2","corrupt,2"})
    void failureOnly(String kind,int code) throws Exception {
        Path vcf=root.resolve("test.vcf"),dir=root.resolve("fit");
        if (!kind.equals("missing"))
            Files.writeString(vcf, switch(kind) {
                case "bad" -> "invalid";
                case "dup" -> H.replace("\tb\n","\ta\n")+R;
                default -> H+R;
            });
        if (kind.equals("corrupt")) {
            Path order=root.resolve("continental/matrix_attributes/77402_ordered_snps.txt");
            Files.createDirectories(order.getParent());
            Files.writeString(order,"changed");
        }
        assertEquals(code,invoke("predict","--input",vcf.toString(),"--models","gnomad","--build","37",
                "--sample",kind.equals("absent")?"x":"b","--resources",root.toString(),"--out",dir.toString()));
        try (var files=Files.list(dir)) {
            assertEquals(List.of("WARNINGS.md","analysis-status.json","manifest.yaml"),
                    files.map(x->x.getFileName().toString()).sorted().toList());
        }
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains(code==2?"FAIL2":"SKIP3"));
    }
}
