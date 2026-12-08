/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IbdseqPanelPrepareTest {
    @TempDir Path dir;
    static final String TOPO="##fileformat=VCFv4.2\n##contig=<ID=3,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    static String row(int bp,String ref,String alt,String info,String sample) {
        return "3\t"+bp+"\trs"+bp+"\t"+ref+"\t"+alt+"\t.\tPASS\t"+info+"\tDP:GT\t"+sample+"\n";
    }
    int run(String out,String... extra) {
        var args=new ArrayList<>(List.of("--study",dir.resolve("study.vcf").toString(),"--reference",dir.resolve("ref.vcf").toString(),"--out",dir.resolve(out).toString()));
        args.addAll(List.of(extra));
        return IbdseqPanelPrepare.run(args.toArray(String[]::new),System.out,System.err);
    }
    @Test void strictThresholdsOrientationAndSampleOrder() throws Exception {
        String ok="AF=0.2;INFO=0.95";
        Files.writeString(dir.resolve("study.vcf"),TOPO+"Z\n"+row(10,"A","C",ok,"9:0|1")
                +row(20,"G","T","AF=0.99;INFO=1","8:0/1")+row(30,"A","G",ok,"2:1/1")
                +row(40,"T","C","AF=0.3;INFO=0.8","3:0/0")+row(50,"G","C",ok,"7:0/1")
                +row(60,"T","A",ok,"2:./.")+row(70,"T","G","AF=.;INFO=1","3:0/1"));
        Files.writeString(dir.resolve("ref.vcf"),TOPO+"B\n"+row(10,"A","C",".","6:1/.")+row(30,"A","G",".","1:0|1")
                +row(50,"C","G",".","4:0/0"));
        assertEquals(0,run("all"));
        var file=Files.readAllLines(dir.resolve("all/panel.vcf"));
        assertTrue(file.get(3).endsWith("\tZ\tB"));
        assertEquals(List.of("3\t10\trs10\tA\tC\t.\t.\t.\tGT\t0|1\t1/.","3\t30\trs30\tA\tG\t.\t.\t.\tGT\t1/1\t0|1"),file.subList(4,6));
        String counts=Files.readString(dir.resolve("all/panel-summary.tsv"));
        for(String name:List.of("ordered_alleles_mismatched","locus_absent_from_reference","frequency_at_or_below_cutoff","quality_at_or_below_cutoff","missing_frequency"))
            assertTrue(counts.contains(name+"\t1\n"));
        assertEquals(0,run("tv","--transversions","true"));
        assertEquals(5,Files.readAllLines(dir.resolve("tv/panel.vcf")).size());
    }
    @Test void malformedOrOverlappingInputsCannotPublishAPanel() throws Exception {
        assertEquals(3,run("missing"));
        String r=row(10,"A","C","AF=.2;INFO=.9","0:0/0");
        Files.writeString(dir.resolve("study.vcf"),TOPO+"X\n"+r);
        Files.writeString(dir.resolve("ref.vcf"),TOPO+"X\n"+r);
        assertEquals(2,run("overlap"));
        Files.writeString(dir.resolve("ref.vcf"),TOPO+"Y\n"+r+r);
        assertEquals(2,run("double"));
        assertFalse(Files.exists(dir.resolve("double/panel.vcf")));
    }
}
