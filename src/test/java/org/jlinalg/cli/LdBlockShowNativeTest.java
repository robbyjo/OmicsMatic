/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LdBlockShowNativeTest {
    @TempDir Path root;

    Path vcf(String prefix, String... rows) throws Exception {
        return Files.writeString(root.resolve(prefix+".vcf"),"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\n"+
                String.join("\n",rows)+"\n");
    }
    static String row(String chr,int pos,String id,String alt,String gt) {
        return chr+"\t"+pos+"\t"+id+"\tA\t"+alt+"\t.\tPASS\t.\tGT\t"+gt.replace(' ','\t');
    }
    int run(Path p,String output,String... options) {
        var args=new ArrayList<>(List.of("plot","--vcf",p.toString(),"--region","1:10-60","--out",root.resolve(output).toString()));
        args.addAll(List.of(options)); return LdBlockShowNative.run(args.toArray(String[]::new),System.out,System.err);
    }
    @Test void globalPhasePrecedesRegionAndMajorFirstHeterozygotesChangeLd() throws Exception {
        String a=row("1",10,"a","G","0|0 0|1 1|0 1|1");
        String b=row("1",30,"b","G","0|0 1|0 0|1 1|1");
        String c=row("1",60,"c","G","0|0 0|0 1|1 1|1");
        for (boolean phase:List.of(false,true)) {
            String name=phase?"phased":"unphased";
            Path p=vcf(name,row("2",99,"other","G",phase?"0|0 0|0 0|0 0|0":"0/0 0/0 0/0 0/0"),a,b,c);
            assertEquals(0,run(p,name,"--measure","both"));
            String[] first=Files.readAllLines(root.resolve(name+"/pairs.tsv")).get(1).split("\t");
            assertEquals(List.of("10","30"),Arrays.asList(first).subList(0,2));
            assertEquals(phase?List.of("2","2","2","2"):List.of("4","0","0","4"),Arrays.asList(first).subList(2,6));
            assertEquals(phase?0:1,Double.parseDouble(first[7])); assertEquals(phase?0:1,Double.parseDouble(first[8]));
            assertTrue(Files.size(root.resolve(name+"/heatmap-r2.svg"))>500);
        }
    }
    @Test void multiallelicObservedAllelesPartialCallsAndFirstDuplicateAreExplicit() throws Exception {
        Path p=vcf("mixed",row("1",10,"admit","C,G","2|2 1|2 1|1 .|1"),
                row("1",10,"discard","T","1|1 1|0 0|1 0|0"),
                row("1",20,"partial","T","0|. 0|0 0|0 0|0"),
                row("1",30,"missing","C","./. ./. ./. ./."),
                row("1",40,"indel","TT","0|1 0|0 0|0 0|1"),row("1",60,"end","C","1|0 1|0 0|1 0|0"));
        assertEquals(0,run(p,"result","--missing","1"));
        var s=Files.readAllLines(root.resolve("result/sites.tsv"));
        assertEquals(4,s.size());
        assertTrue(s.get(1).startsWith("1\t10\tadmit\tA\tC,G\tC\tG\t3\t1\t0.5\t"));
        assertTrue(s.get(2).startsWith("1\t20\tpartial\tA\tT\tA\t.\t4\t1\t0.125\t"));
        assertTrue(Files.readString(root.resolve("result/WARNINGS.md")).contains("all-missing"));
    }
    @Test void undefinedPairCannotBorrowEarlierResultOrGenerateBlocks() throws Exception {
        Path p=vcf("missing",row("1",10,"a","T","0|0 0|1 .|. .|."),
                row("1",20,"b","C","0|0 0|1 0|0 0|0"),row("1",31,"c","G",".|. .|. 0|0 0|1"));
        assertEquals(0,run(p,"result","--missing","0.5","--block-method","cutoff"));
        var pairs=Files.readAllLines(root.resolve("result/pairs.tsv"));
        assertTrue(pairs.get(1).endsWith("\t1.0\t1.0\tok"));
        assertTrue(pairs.get(2).endsWith("\t0\tNaN\tNaN\tundefined"));
        assertEquals(1,Files.readAllLines(root.resolve("result/blocks.tsv")).size());
        assertTrue(Files.readString(root.resolve("result/WARNINGS.md")).contains("Block inference skipped"));
    }
    @Test void strictBlockBoundariesRepeatedEndSpineAndTagEquality() throws Exception {
        var ids=new ArrayList<LdHeatmapData.Marker>();
        for (int i=0;i<4;i++) ids.add(new LdHeatmapData.Marker("v"+i,10+20*i,i));
        var d=new LdHeatmapData(ids,false,4,0);
        d.values[0]=new double[]{1,0,1}; d.values[1]=new double[]{1,0}; d.values[2]=new double[]{0};
        assertArrayEquals(new int[]{0,3},LdBlockShowNative.blocks(d,"spine",.9,.8,10).get(0));
        assertArrayEquals(new int[]{0,2},LdBlockShowNative.blocks(d,"cutoff",.9,.8,10).get(0));
        assertTrue(LdBlockShowNative.blocks(d,"spine",1,.8,10).isEmpty());
        assertTrue(LdBlockShowNative.blocks(d,"cutoff",.9,.8,40).isEmpty());
        String g="0|0 0|1 1|0 1|1";
        Path p=vcf("tags",row("1",10,"a","T",g),row("1",30,"b","C",g),row("1",60,"c","G",g));
        assertEquals(0,run(p,"tags","--block-method","spine","--tag-ld","1"));
        assertTrue(Files.readString(root.resolve("tags/blocks.tsv")).contains("1\t10\t60\t3\t10,30,60\n"));
    }
    @Test void hweAndMinimumSitesAndUnsupportedPloidyProduceActionableResults() throws Exception {
        String g="0|0 0|0 1|1 1|1";
        Path p=vcf("hwe",row("1",10,"a","T",g),row("1",20,"b","C",g),row("1",30,"c","G",g));
        assertEquals(0,run(p,"r2","--measure","r2","--hwe","0.08"));
        double hwe=Double.parseDouble(Files.readAllLines(root.resolve("r2/sites.tsv")).get(1).split("\t")[10]);
        assertEquals(3.0/35,hwe,1e-14);
        assertEquals(3,run(p,"strict","--hwe",".09"));
        Path h=vcf("haploid",row("1",10,"a","T","0 0 1 1"));
        assertEquals(2,run(h,"bad"));
        assertTrue(Files.readString(root.resolve("bad/WARNINGS.md")).contains("diploid"));
    }
}
