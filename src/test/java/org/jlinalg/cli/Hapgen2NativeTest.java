/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Hapgen2NativeTest {
    @TempDir Path dir;
    private Path file(String name,String contents) throws IOException {
        Path p=dir.resolve(name);
        if (name.endsWith(".gz")) try (var stream=new GZIPOutputStream(Files.newOutputStream(p))) {
            stream.write(contents.getBytes(java.nio.charset.StandardCharsets.UTF_8));
        } else Files.writeString(p,contents);
        return p;
    }
    private int run(String op,String out,String... pairs) {
        var args=new ArrayList<>(List.of(op,"--out",dir.resolve(out).toString()));
        args.addAll(Arrays.asList(pairs));
        return Hapgen2Native.run(args.toArray(String[]::new),System.out,System.err);
    }
    private static final String HEADER="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n";
    private static final String LEG="id position a0 a1\na 1 A C\nb 2 G T\nc 3 C T\n";

    @Test void preparePreservesPhaseSampleOrderAndMap() throws Exception {
        var v=file("a.vcf.gz",HEADER
                +"22\t150\ta\tA\tG\t.\tPASS\t.\tDP:GT\t2:0|1\t2:./.\t9:1|0\n"
                +"22\t161\tx\tA\tGC\t.\tPASS\t.\tGT\t0|0\t./.\t0|0\n"
                +"22\t250\tb\tT\tG\t.\tPASS\t.\tGT\t1|1\t./.\t0|0\n");
        var ids=file("ids","S3\nS1\n");
        var map=file("m","Position(bp) Rate(cM/Mb) Map(cM) Filtered\n100 0 0 0\n200 7 1 1\n300 1 1 0\n");
        assertEquals(0,run("prepare","out","--vcf",v.toString(),"--samples",ids.toString(),"--map",map.toString()));
        assertEquals(List.of("0 1 1 0","1 1 0 0"),Files.readAllLines(dir.resolve("out/panel.haps")));
        assertEquals(List.of("ID_1 ID_2 missing","0 0 0","S1 S1 0","S3 S3 0"),Files.readAllLines(dir.resolve("out/panel.sample")));
        assertEquals(List.of("id position a0 a1","a 150 A G","b 250 T G"),Files.readAllLines(dir.resolve("out/panel.legend")));
        var m=Files.readAllLines(dir.resolve("out/panel.map"));
        assertEquals("150 5000.0 0.5",m.get(1)); assertEquals("250 0.0 1.0",m.get(2));
    }

    @Test void rejectsLossySelectionAndMapExtrapolation() throws Exception {
        Path ids=file("ids","S1\n");
        String prefix="22\t12\tm\tC\tT\t.\tPASS\t.\tGT\t";
        int i=0;
        for (String gt:List.of("0/1","0/.","0|.","2|1","1","1|1|0")) {
            Path v=file("t.vcf",HEADER+prefix+gt+"\t0|1\t1|1\n");
            String out="failed"+(i++);
            assertEquals(2,run("prepare",out,"--vcf",v.toString(),"--samples",ids.toString()));
            assertFalse(Files.exists(dir.resolve(out+"/panel.haps")));
        }
        Path v=file("t.vcf",HEADER+prefix+"1|1\t0|1\t1|1\n");
        assertEquals(2,run("prepare","no-id","--vcf",v.toString(),"--samples",ids.toString(),"--variants",file("var","absent\n").toString()));
        assertEquals(2,run("prepare","map-limits","--vcf",v.toString(),"--samples",ids.toString(),"--map",
                file("map","position rate cm\n5 1 0\n10 1 1\n").toString()));
    }

    @Test void realignsSwappedAllelesAndPreservesSignedLd() throws Exception {
        Path l=file("a.leg",LEG), reverse=file("b.leg",LEG.replace("b 2 G T","b 2 T G"));
        Path a=file("a.haps.gz","0 1 1 0\n1 0 0 1\n0 0 0 0\n");
        Path b=file("b.haps","0 1 1 0\n0 1 1 0\n0 0 0 0\n");
        assertEquals(0,run("audit","fit","--haps",a.toString(),"--legend",l.toString(),"--comparison-haps",b.toString(),
                "--comparison-legend",reverse.toString(),"--ld-window","2"));
        var fs=Files.readAllLines(dir.resolve("fit/frequencies.tsv"));
        assertEquals("b\t2\tG\tT\tcomparison\t4\t2\t0\t2\t0\t2\t0.5\t0.5\ttrue",fs.get(4));
        var pairs=Files.readAllLines(dir.resolve("fit/ld.tsv"));
        assertEquals(7,pairs.size()); assertEquals("a\t1\tb\t2\tprimary\t4\t0\t2\t2\t0\t-0.25\t-1.0\t-1.0\t1.0",pairs.get(1));
        assertEquals(pairs.get(1).replace("primary","comparison"),pairs.get(2));
        assertTrue(pairs.get(3).endsWith("\t0.0\tNA\tNA\tNA"));
    }

    @Test void unequalPanelsCrossBitWordBoundary() throws Exception {
        var l=file("leg","id position a0 a1\na 1 A G\nb 2 A G\n");
        var lr=file("lr","id position a0 a1\na 1 G A\nb 2 A G\n");
        Path p=file("p","0 1\n1 0\n"), q=file("q","1 0 ".repeat(33).strip()+"\n"+"1 0 ".repeat(33).strip()+"\n");
        assertEquals(0,run("audit","wide","--legend",l.toString(),"--haps",p.toString(),
                "--comparison-legend",lr.toString(),"--comparison-haps",q.toString()));
        assertTrue(Files.readAllLines(dir.resolve("wide/ld.tsv")).get(2).contains("\t66\t0\t33\t33\t0\t-0.25\t-1.0\t-1.0\t1.0"));
    }

    @Test void detectsBrokenPairsOrderAndNonbinaryInput() throws Exception {
        Path l=file("leg",LEG), h=file("h","0 1\n1 0\n0 0\n");
        var swapped=file("sw",LEG.replace("a 1 A C","other 1 A C"));
        assertEquals(2,run("audit","order","--legend",l.toString(),"--haps",h.toString(),"--comparison-legend",swapped.toString(),"--comparison-haps",h.toString()));
        int i=0;
        for (String s:List.of("0 1\n1 0\n","0 1 1\n1 0 1\n0 0 0\n","0 1\n1 .\n0 0\n","0 1\n1 0 0 0\n0 0\n")) {
            assertEquals(2,run("audit","bad"+i++,"--legend",l.toString(),"--haps",file("bad.haps",s).toString()));
        }
    }
}
