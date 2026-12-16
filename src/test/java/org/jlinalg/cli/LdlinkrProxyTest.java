/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.jlinalg.genetics.DiploidPairLd;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class LdlinkrProxyTest {
    @TempDir Path root;
    final ByteArrayOutputStream messages = new ByteArrayOutputStream();
    static final String HEADER = "##fileformat=VCFv4.2\n##reference=GRCh37\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tb\ta\tx\tc\n";

    String site(int pos, String id, String ref, String alt, String gts) {
        return "1\t" + pos + "\t" + id + "\t" + ref + "\t" + alt + "\t.\tPASS\t.\tGT\t" + gts.replace(' ','\t') + "\n";
    }

    int run(String input, String query, String population, String name, String... more) throws Exception {
        Path vcf = Files.writeString(root.resolve("ref.vcf"), HEADER + input);
        Path panel = Files.writeString(root.resolve("panel"), "sample\tpop\tsuper_pop\tgender\n"
                + "a\tCEU\tEUR\tF\nb\tGBR\tEUR\tM\nc\tCHB\tEAS\tM\nx\tYRI\tAFR\tF\n");
        var args = new ArrayList<>(List.of("--input",vcf.toString(),"--panel",panel.toString(),"--query",query,
                "--population",population,"--build","grch37","--out",root.resolve(name).toString()));
        args.addAll(Arrays.asList(more));
        var stream = new PrintStream(messages);
        return LdlinkrProxy.run(args.toArray(String[]::new),stream,stream);
    }

    @Test void sourceHaplotypeMathAndStrictCorrelatedAlleleBoundary() {
        var weak = LdlinkrProxyStats.fromCounts(1,2,7,8);
        assertEquals(.01, weak.r2());
        assertEquals("NA", weak.correlated("C","A","G","T"));
        var limit = LdlinkrProxyStats.fromCounts(1,1,2,14);
        assertEquals(.1, limit.r2());
        assertEquals("NA", limit.correlated("C","A","G","T"));
        var negative = LdlinkrProxyStats.fromCounts(0,2,4,0);
        assertEquals(1,negative.r2());
        assertEquals(-1,negative.signedDprime());
        assertEquals("C=T,A=G",negative.correlated("C","A","G","T"));
        assertTrue(Double.isNaN(LdlinkrProxyStats.fromCounts(0,0,0,0).r2()));
        byte[] a = {0,1,2,3}, b = {0,0,2,3};
        assertEquals(DiploidPairLd.compute(a,b,DiploidPairLd.Estimator.HAPLOTYPE).rSquared(),
                LdlinkrProxyStats.fromCounts(4,0,1,3).r2(), 1e-15);
    }

    @Test void ranksSourceAllelesAndUsesOnlyDeclaredSamples() throws Exception {
        String vcf = site(95,"rs2","G","T","1|1 0|0 2/2 1|0")
                + site(100,"rs1","C","A","0|0 1|1 2/2 0|1")
                + site(105,"rs3","A","ATG","0|0 1|1 2/2 0|1")
                + site(104,"rs4","C","G","0|0 0|0 2/2 0|0")
                + site(108,"rs5","A","G,T","2/2 0|1 2/2 1|1");
        assertEquals(0,run(vcf,"rs1","EUR+CEU+CHB","fit","--window","10"),messages.toString());
        var r=Files.readAllLines(root.resolve("fit/proxy.tsv"));
        assertEquals(4,r.size());
        String[] self = r.get(1).split("\t"), first = r.get(2).split("\t"), last = r.get(3).split("\t");
        assertEquals("rs1",self[0]);
        assertEquals("6",self[12]);
        assertEquals("true",self[17]);
        assertEquals("rs2",first[0]);
        assertEquals("-5",first[4]);
        assertEquals("-1.0",first[14]);
        assertEquals("C=T,A=G",first[7]);
        assertEquals("rs3",last[0]);
        assertEquals("(-/TG)",last[2]);
        assertEquals("C=-,A=TG",last[7]);
        assertTrue(Files.readString(root.resolve("fit/WARNINGS.md")).contains("constant allele"));
        assertEquals(0,run(vcf,"chr1:100","EUR","strict","--r2-gt","1"));
        assertEquals(2,Files.readAllLines(root.resolve("strict/proxy.tsv")).size());
    }

    @Test void partialAndHaploidCallsCountOnlyComparableChromosomes() throws Exception {
        String vcf = site(100,"rs1","C","A","0|. 1 0|0 .|1") + site(103,"rs3","G","T","0|1 1 0|0 0|1");
        assertEquals(0,run(vcf,"rs1","EUR+EAS","fit"));
        String[] row=Files.readAllLines(root.resolve("fit/proxy.tsv")).get(2).split("\t");
        assertArrayEquals(new String[]{"1","0","0","2","3"},Arrays.copyOfRange(row,8,13));
        assertEquals(1,Double.parseDouble(row[16]));
    }

    @Test void refusesAmbiguityUnphasedCallsAndConflictingPhaseSets() throws Exception {
        String first=site(100,"rs1","C","A","0|1 1|0 0|0 1|1");
        assertEquals(2,run(first+site(100,"rs2","T","G","0|1 1|0 0|0 1|1"),"chr1:100","EUR","dup"));
        assertEquals(2,run(first+site(101,"rs2","A","T","0/1 1|0 0|0 1|1"),"rs1","EUR","unphased"));
        String ps1=first.replace("\tGT\t","\tGT:PS\t").replace("0|1\t1|0\t0|0\t1|1","0|1:1\t1|0:1\t0|0:1\t1|1:1");
        String ps2=ps1.replace("rs1","rs2").replace("\t100\t","\t101\t").replace("0|1:1","0|1:2");
        assertEquals(2,run(ps1+ps2,"rs1","EUR","phase"));
        assertFalse(Files.exists(root.resolve("phase/proxy.tsv")));
        assertEquals(3,run(first,"rs99","EUR","missing"));
    }

    @Test void retainsSourceSymbolicAlleleAndExcludesEndRecords() throws Exception {
        String input=site(100,"rs1","C","A","0|0 1|1 0|0 1|0")
                + site(104,"ins","A","<INS:ME:ALU>","0|0 1|1 0|0 1|0")
                + site(105,"del","A","<DEL>","0|0 1|1 0|0 1|0").replace("PASS\t.\tGT","PASS\tEND=110\tGT");
        assertEquals(0,run(input,"rs1","EUR","symbolic"));
        var rows=Files.readAllLines(root.resolve("symbolic/proxy.tsv"));
        assertEquals(3,rows.size());
        String[] proxy=rows.get(2).split("\t");
        assertEquals("(-/INS:ME:ALU>)",proxy[2]);
        assertEquals("<INS:ME:ALU>",proxy[19]);
    }

    @Test void enforcesDeclaredPanelMembershipAndHeaderBuild() throws Exception {
        String first=site(100,"rs1","C","A","0|1 1|0 0|0 1|1");
        assertEquals(2,run(first,"rs1","eur","pop"));
        assertThrows(java.io.IOException.class, ()->LdlinkrHap.checkBuild("##reference=hg38","grch37"));
        Path p=Files.writeString(root.resolve("badpanel"),"sample\tpop\tsuper_pop\na\t\tEUR\n");
        assertThrows(java.io.IOException.class, ()->LdlinkrPanel.select(p,"EUR",new String[]{"a"}));
        Path complete=Files.writeString(root.resolve("full"),"sample\tpop\tsuper_pop\na\tCEU\tEUR\nb\tCEU\tEUR\n");
        assertThrows(java.io.IOException.class, ()->LdlinkrPanel.select(complete,"EUR",new String[]{"a"}));
        assertArrayEquals(new int[]{0,2},LdlinkrPanel.select(complete,"EUR+CEU",new String[]{"b","x","a"}));
    }
}
