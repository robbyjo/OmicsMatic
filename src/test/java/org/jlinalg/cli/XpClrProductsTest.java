/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class XpClrProductsTest {
    @TempDir Path root;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();
    private Path file(String name,String contents) throws IOException {
        return Files.writeString(root.resolve(name),contents);
    }
    private int run(String op, String dir, String... options) {
        var args = new ArrayList<>(List.of(op,"--out",root.resolve(dir).toString()));
        args.addAll(List.of(options));
        var out = new PrintStream(messages);
        return XpClrCli.run(args.toArray(String[]::new),out,out);
    }
    private List<String> source() throws IOException {
        String v = "##fileformat=VCFv4.2\n##contig=<ID=1A,length=1000>\n"
                +"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                +"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tp1\tp2\tref\n"
                +"1A\t10\t.\tA\tG\t.\tPASS\t.\tGT\t0|1\t1|.\t0/0\n"
                +"1A\t20\trs2\tT\tC\t.\tPASS\t.\tGT\t1/0\t./.\t0|1\n"
                +"1A\t25\tm\tT\tA,C\t.\tPASS\t.\tGT\t2/0\t1/1\t0/1\n"
                +"1A\t30\trs3\tA\tAC\t.\tPASS\t.\tGT\t1/1\t0/0\t1/1\n";
        return new ArrayList<>(List.of("--vcf",file("x.vcf",v).toString(),"--samples-a",
                file("a","p2\np1\n").toString(),"--samples-b",file("b","ref\n").toString(),"--chr","1A"));
    }
    @Test void printsScanHelpWithGlobalLoggingOptions() {
        var out = new PrintStream(messages);
        assertEquals(0,XpClrCli.run(new String[]{"scan","--help","--no-config","--no-log"},out,out));
        assertTrue(messages.toString().contains("xpclr scan"));
    }
    @Test void exportsMappedAllelesInRosterOrderAndPreservesTheHardingMissingCode() throws Exception {
        var opts=source();
        opts.addAll(List.of("--map",file("map","CHROM\tPOS\tCM\n1A\t10\t0\n1A\t30\t2\n").toString()));
        assertEquals(0,run("export-text","harding",opts.toArray(String[]::new)),messages::toString);
        assertEquals(List.of("1 -1 0 1","-1 -1 1 0","0 0 1 1"),Files.readAllLines(root.resolve("harding/pop-a.geno")));
        assertEquals(List.of("1A:10:A:G\t1A\t0.0\t10\tA\tG","rs2\t1A\t0.01\t20\tT\tC","rs3\t1A\t0.02\t30\tA\tAC"),
                Files.readAllLines(root.resolve("harding/map.snp")));
        assertTrue(Files.readString(root.resolve("harding/WARNINGS.md")).contains("unphased heterozygotes"));
    }
    @Test void exportsClassicMissingAndFinalDelimiterAndRequiresNumericContig() throws Exception {
        var opts=source();
        opts.addAll(List.of("--target","chen"));
        assertEquals(2,run("export-text","bad",opts.toArray(String[]::new)));
        opts.addAll(List.of("--output-chr","1"));
        assertEquals(0,run("export-text","chen",opts.toArray(String[]::new)),messages::toString);
        assertEquals("1 9 0 1 \n9 9 1 0 \n",Files.readString(root.resolve("chen/pop-a.geno")));
        assertEquals("0 0 \n0 1 \n",Files.readString(root.resolve("chen/pop-b.geno")));
        assertEquals(2,Files.readAllLines(root.resolve("chen/map.snp")).size());
    }
    @Test void refusesToInventPhaseOrExtrapolateBeyondTheGeneticMap() throws Exception {
        var opts=source();
        var copies=new ArrayList<>(opts);
        copies.addAll(List.of("--require-phased","true"));
        assertEquals(2,run("export-text","phase",copies.toArray(String[]::new)));
        assertFalse(Files.exists(root.resolve("phase/map.snp")));
        opts.addAll(List.of("--map",file("map","CHROM\tPOS\tMORGAN\n1A\t11\t0.001\n1A\t33\t0.003\n").toString()));
        assertEquals(2,run("export-text","outside",opts.toArray(String[]::new)));
        assertFalse(Files.exists(root.resolve("outside/pop-b.geno")));
    }

    private static final String HEADER="id\tchrom\tstart\tstop\tpos_start\tpos_stop\tmodelL\tnullL\tsel_coef\tnSNPs\tnSNPs_avail\txpclr\txpclr_norm\n";
    private String row(String id, String chr,int start,int stop,int n,double score,double norm) {
        return String.join("\t",id,chr,""+start,""+stop,""+start,""+stop,"-1","-2","0.001",""+n,"50",""+score,""+norm)+"\n";
    }
    @Test void ranksRawScoresByUsedMarkersAndMergesBookEndedWindows() throws Exception {
        var p=file("scores",HEADER+row("a","1",10,20,5,8.0,-1)+row("b","1",20,30,6,4.0,-2)
                +row("z","2",40,50,6,4.0,9)+row("c","2",5,15,2,100,100)+row("zz","2",60,70,5,1,200));
        assertEquals(0,run("select-windows","selected","--input",p.toString(),"--count","3"),messages::toString);
        var selected=Files.readAllLines(root.resolve("selected/selected.tsv"));
        assertEquals(List.of("a","z","b"),selected.stream().skip(1).map(l->l.split("\t")[0]).toList());
        assertEquals(List.of("1\t10\t30\t6.0","2\t40\t50\t4.0"),Files.readAllLines(root.resolve("selected/regions.bed")));
        assertEquals(0,run("select-windows","tie","--input",p.toString(),"--fraction","0.5","--rounding","floor"));
        assertTrue(Files.readString(root.resolve("tie/WARNINGS.md")).contains("score tie"));
        assertEquals(2,run("select-windows","round","--input",p.toString(),"--fraction","0.05"));
        assertEquals(3,run("select-windows","missing","--input",root.resolve("absent").toString(),"--count","2"));
    }
    @Test void excludesSparseNineSnpWindowsAsInThePublishedAwkFilter() throws Exception {
        Path p=file("sparse.tsv",HEADER+"sparse\t1\t30\t40\t0\t0\t\t\t\t9.0\t9.0\t\t\n"
                + row("fit","1",10,20,10,2,0));
        assertEquals(0,run("select-windows","got","--input",p.toString(),"--count","5"),messages::toString);
        assertEquals(List.of("1\t10\t20\t2.0"),Files.readAllLines(root.resolve("got/regions.bed")));
        assertTrue(Files.readString(root.resolve("got/WARNINGS.md")).contains("1 sparse Harding"));
    }
    @Test void acceptsRelativeChromosomeListsAndMatchesBedtoolsZeroLengthBehavior() throws Exception {
        file("first.tsv",HEADER+row("x","1",10,10,5,3,0)+row("y","1",11,12,5,5,0));
        file("second.tsv",HEADER+row("single","2",20,20,8,10,0));
        Path list=file("list","first.tsv\nsecond.tsv\n");
        assertEquals(0,run("select-windows","zero","--list",list.toString(),"--fraction","1","--rounding","ceiling"),messages::toString);
        assertEquals(List.of("1\t9\t12\t4.0","2\t20\t20\t10.0"),Files.readAllLines(root.resolve("zero/regions.bed")));
    }
}
