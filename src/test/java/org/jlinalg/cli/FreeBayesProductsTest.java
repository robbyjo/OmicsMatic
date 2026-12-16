/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class FreeBayesProductsTest {
    @TempDir Path tmp;
    private Path vcf(String name, String... rows) throws IOException {
        var h = new StringBuilder("##fileformat=VCFv4.2\n##contig=<ID=1,length=500>\n##contig=<ID=X,length=500>\n");
        for (String[] def : new String[][]{{"TYPE","A","String"},{"AC","A","Integer"},{"AN","1","Integer"},{"RO","1","Integer"},{"AO","A","Integer"},{"AF","A","Float"},{"n_alt_alleles","A","Integer"}})
            h.append("##INFO=<ID=%s,Number=%s,Type=%s,Description=\"value\">\n".formatted((Object[])def));
        for (String[] def : new String[][]{{"GT","1","String"},{"DP","1","Integer"},{"RO","1","Integer"},{"AO","A","Integer"}})
            h.append("##FORMAT=<ID=%s,Number=%s,Type=%s,Description=\"value\">\n".formatted((Object[])def));
        h.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n");
        for(String r : rows) h.append(r.replace(" ", "\t")).append('\n');
        return Files.writeString(tmp.resolve(name+".vcf"), h);
    }

    private int run(String op, Path input, String dir, String... options) {
        var args = new ArrayList<>(List.of(op,"--vcf",input.toString(),"--out",tmp.resolve(dir).toString()));
        args.addAll(List.of(options));
        return FreeBayesCli.run(args.toArray(String[]::new), System.out,System.err);
    }

    private List<String[]> table(String file) throws IOException {
        return Files.readAllLines(tmp.resolve(file)).stream().skip(1).map(row->row.split("\t",-1)).toList();
    }

    @Test void multiallelicAndMonomorphicSupportAndPhaseArePreserved() throws Exception {
        Path calls=vcf("calls","1 5 . C G,T 24 . . GT:RO:AO:DP 2|1:4:2,6:14",
                "1 6 . G . . . . GT:RO:DP 0/0:9:10","1 7 . A T . . RO=91;AO=45 GT:DP ./1:4");
        assertEquals(0,run("allele-table",calls,"out"));
        var rows=table("out/allele-table.tsv");
        assertEquals(4,rows.size());
        assertEquals("2|1",rows.get(0)[6]);
        assertEquals("2",rows.get(0)[9]);
        assertEquals(2.0/12,Double.parseDouble(rows.get(0)[11]));
        assertEquals(2.0/6,Double.parseDouble(rows.get(0)[12]));
        assertEquals(2.0/14,Double.parseDouble(rows.get(0)[13]));
        assertEquals(".",rows.get(2)[3]);
        assertEquals("9",rows.get(2)[8]);
        assertEquals(".",rows.get(3)[8]);
        assertEquals(".",rows.get(3)[9]);
        assertEquals(0,run("allele-table",calls,"het","--heterozygous","call"));
        assertEquals(2,table("het/allele-table.tsv").size());
    }

    @Test void panelGateUsesTheKnownPhasedSampleAndExactAlleles() throws Exception {
        Path calls=vcf("c","1 5 . C A 0 . . GT:RO:AO 0/0:9:1","1 6 . T G 0 . . GT 0/1");
        Path panel=vcf("p","1 5 . C A 0 . . GT 1|0","1 6 . T C 0 . . GT 1|0");
        assertEquals(0,run("allele-table",calls,"out","--panel",panel.toString(),"--heterozygous","panel"));
        var rows=table("out/allele-table.tsv");
        assertEquals(1,rows.size());
        assertEquals("0/0",rows.get(0)[6]); assertEquals("1|0",rows.get(0)[7]);
    }

    @Test void spermMethodsAndReleasedScriptSelectDifferentCalls() throws Exception {
        Path calls=vcf("par","X 1 . A C 21 . TYPE=snp;AC=2;AN=4;RO=1;AO=3 GT 0",
                "X 2 . A C 21 . TYPE=snp;AC=1;AN=6;RO=9;AO=3 GT 1",
                "X 3 . A C 20 . TYPE=snp;AC=2;AN=6;RO=4;AO=4 GT 1",
                "X 4 . A C 21 . TYPE=snp;AC=2;AN=3;RO=4;AO=4 GT 1");
        assertEquals(0,run("par-filter",calls,"p","--frequency-source","read-support","--bounds","inclusive"));
        var d=table("p/decisions.tsv");
        assertEquals(List.of("true","false","false","false"), d.stream().map(r->r[11]).toList());
        assertEquals(List.of("false","true","false","true"),d.stream().map(r->r[12]).toList());
        assertEquals(0,run("par-filter",calls,"e","--frequency-source","read-support","--bounds","exclusive"));
        assertEquals("false",table("e/decisions.tsv").get(1)[12]);
    }

    @Test void bafReproducesPrintedTailDepthPanelAndUserChosenBoundary() throws Exception {
        Path calls=vcf("b","1 1 . A T 99 . . GT:RO:AO:DP 1/1:1:39:40","1 2 . C G 99 . . GT:RO:AO:DP 0/1:19:1:25",
                "1 3 . A C 99 . . GT:RO:AO:DP 0/1:10:10:20","1 4 . G A 99 . . GT:RO:AO:DP 0/1:11:12:23",
                "X 4 . G A 99 . . GT:RO:AO:DP 0/1:11:12:23","1 7 . A G 99 . . GT:RO:AO:DP 0/1:11:12:23");
        Path panel=vcf("panel","1 1 . A T . . . GT 0/1","1 2 . C G . . . GT 0/1","1 3 . A C . . . GT 0/1","1 4 . G C . . . GT 0/1","1 7 . A G . . n_alt_alleles=2 GT 0/1");
        assertEquals(0,run("baf",calls,"r","--panel",panel.toString(),"--denominator","allele-support","--bounds","inclusive"));
        var rows=table("r/baf.tsv");
        assertEquals("1/1",rows.get(0)[5]);
        assertEquals("homozygous_reference",rows.get(0)[10]);
        assertEquals(List.of("frequency_outside_range","pass","depth_at_most_20","absent_from_panel","not_autosomal","multiallelic_panel_site"),rows.stream().map(r->r[12]).toList());
        assertEquals(0,run("baf",calls,"d","--panel",panel.toString(),"--denominator","depth","--bounds","exclusive"));
        assertEquals(.04,Double.parseDouble(table("d/baf.tsv").get(1)[9]));
        assertTrue(Files.readString(tmp.resolve("r/WARNINGS.md")).contains("both frequency tails"));
    }

    @Test void unavailablePanelAndMalformedCountsPublishActionableStatusOnly() throws Exception {
        Path calls=vcf("bad","1 1 . A T,G . . . GT:RO:AO 1/2:3:2");
        assertEquals(3,run("baf",calls,"skip","--panel",tmp.resolve("absent.vcf").toString(),"--denominator","depth","--bounds","inclusive"));
        assertEquals(2,run("allele-table",calls,"fail"));
        assertFalse(Files.exists(tmp.resolve("fail/allele-table.tsv")));
        assertTrue(Files.readString(tmp.resolve("fail/WARNINGS.md")).contains("cardinality"));
    }
}
