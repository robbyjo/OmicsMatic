/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SelscanXpEhhTest {
    @TempDir Path root;

    Path vcf(String name,String[][] genotypes) throws IOException {
        var text=new StringBuilder("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
        for (int i=0;i<genotypes[0].length;i++) text.append("\tS").append(i);
        text.append('\n');
        int[] bp={10,20,40};
        for (int i=0;i<genotypes.length;i++) text.append("1\t").append(bp[i]).append("\tv").append(i+1)
                .append("\tA\tG\t.\tPASS\t.\tGT\t").append(String.join("\t",genotypes[i])).append('\n');
        return Files.writeString(root.resolve(name),text);
    }
    Path first() throws IOException {return vcf("A",new String[][]{{"0|0","1|1"},{"0|0","1|1"},{"0|0","1|1"}});}
    Path second() throws IOException {return vcf("B",new String[][]{{"0|0","1|1"},{"0|1","0|1"},{"0|1","1|0"}});}
    Path map() throws IOException {return Files.writeString(root.resolve("data.map"),"1 one 0 10\n1 two 1 20\n1 three 2 40\n");}
    int run(String name,Path a,Path b,String... extra) throws IOException {
        var args=new ArrayList<>(List.of("xpehh","--vcf",a.toString(),"--vcf-ref",b.toString(),"--out",root.resolve(name).toString()));
        args.addAll(Arrays.asList(extra));
        try (var sink=new PrintStream(new ByteArrayOutputStream())) { return SelscanXpEhh.run(args.toArray(String[]::new),sink,sink); }
    }
    String[] score(String dir,String id) throws IOException {
        return Files.readAllLines(root.resolve(dir+"/xpehh.tsv")).stream().map(s->s.split("\t")).filter(s->s[0].equals(id)).findFirst().orElseThrow();
    }
    @Test void handEnumeratedPairsSwapOrientationAndPreserveMapIdentifiers() throws Exception {
        Path a=first(),b=second(),m=map();
        assertEquals(0,run("ab",a,b,"--map",m.toString(),"--max-extend","1"));
        assertEquals(0,run("ba",b,a,"--map",m.toString(),"--max-extend","1"));
        var ab=score("ab","two");var ba=score("ba","two");
        assertEquals(2.0/3,Double.parseDouble(ab[4]),1e-15);
        assertEquals(1.0/3,Double.parseDouble(ab[6]),1e-15);
        assertEquals(Math.log10(2),Double.parseDouble(ab[7]),1e-15);
        assertEquals(-Double.parseDouble(ab[7]),Double.parseDouble(ba[7]),1e-15);
        assertEquals(2,Files.readAllLines(root.resolve("ab/xpehh.tsv")).size());
    }
    @Test void replacementProbabilitiesAndPhysicalGapRescaling() throws Exception {
        Path a=first(),b=second(),m=map();
        assertEquals(0,run("alt",a,b,"--map",m.toString(),"--alt","true","--trunc-ok","true"));
        var score=score("alt","two");
        assertEquals(1.0,Double.parseDouble(score[4]),1e-15);
        assertEquals(.75,Double.parseDouble(score[6]),1e-15);
        assertEquals(0,run("scale",a,b,"--map",m.toString(),"--gap-scale","5","--trunc-ok","true"));
        assertEquals(.25,Double.parseDouble(score("scale","two")[4]),1e-15);
        assertEquals(0,run("physical",a,b,"--pmap","true","--trunc-ok","true"));
        assertEquals(20,Double.parseDouble(score("physical","v2")[2]));
        assertEquals(10,Double.parseDouble(score("physical","v2")[4]),1e-14);
    }
    @Test void pooledCutoffAndOverLimitGapsYieldDistinctAdmissions() throws Exception {
        Path a=first(),b=second(),m=map();
        assertEquals(0,run("zero",a,b,"--map",m.toString(),"--cutoff","0.5","--trunc-ok","true"));
        assertEquals(1,Files.readAllLines(root.resolve("zero/xpehh.tsv")).size());
        assertTrue(Files.readString(root.resolve("zero/loci.tsv")).contains("zero_ihh\tcutoff"));
        assertEquals(0,run("gap",a,b,"--map",m.toString(),"--max-gap","19","--trunc-ok","true"));
        assertTrue(Files.readString(root.resolve("gap/loci.tsv")).contains("two\t20\tmax_gap"));
        assertEquals(0,run("equal",a,b,"--map",m.toString(),"--max-gap","20","--trunc-ok","true"));
        assertEquals(4,Files.readAllLines(root.resolve("equal/xpehh.tsv")).size());
    }
    @Test void unphasedUsesGenotypeStringsAndCountsBothAlleles() throws Exception {
        String[] pattern={"0/0","0/0","1/1","1/1"};
        Path a=vcf("uA",new String[][]{pattern,pattern,pattern});
        Path b=vcf("uB",new String[][]{pattern,{"0/0","1/1","0/0","1/1"},{"0/0","1/1","1/1","0/0"}});
        assertEquals(0,run("dose",a,b,"--pmap","true","--unphased","true","--trunc-ok","true"));
        assertEquals(Math.log10(2),Double.parseDouble(score("dose","v2")[7]),1e-15);
        Path h=vcf("hets",new String[][]{pattern,{"0/1","1/0","0/0","0/0"},pattern});
        assertEquals(0,run("het",a,h,"--pmap","true","--unphased","true","--trunc-ok","true"));
        assertEquals(.25,Double.parseDouble(score("het","v2")[5]),1e-15);
        assertEquals(2,run("phase-required",a,b,"--pmap","true"));
    }
    @Test void fixedVariantsAreKeptAndInputMismatchesRemainErrors() throws Exception {
        String[] fixed={"0|0","0|0"};
        Path a=vcf("fixed",new String[][]{fixed,fixed,fixed});
        assertEquals(0,run("monomorphic",a,a,"--pmap","true","--trunc-ok","true"));
        assertEquals(0,Double.parseDouble(score("monomorphic","v2")[3]));
        Path b=second();
        Files.writeString(b,Files.readString(b).replace("1\t20\tv2","1\t21\tv2"));
        assertEquals(2,run("misposition",a,b,"--pmap","true"));
        Path missing=vcf("missing",new String[][]{fixed,{"0|.","0|0"},fixed});
        assertEquals(2,run("invalid",a,missing,"--pmap","true"));
        assertFalse(Files.exists(root.resolve("invalid/xpehh.tsv")));
        assertEquals(2,run("cutoff",a,a,"--cutoff","1","--pmap","true"));
    }
}
