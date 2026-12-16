/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PopLdDecayStatsTest {
    @TempDir Path root;
    private static final String HEADER="##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\tE\tF\n";
    private static String site(int pos,String alt,String gt) {
        return "1\t"+pos+"\ts"+pos+"\tA\t"+alt+"\t.\tPASS\t.\tGT\t"+gt.replace(' ','\t')+"\n";
    }
    private static String records() {
        return site(100,"G","1|0 1|0 1|1 0|0 0|1 0|0")+site(110,"G","0|1 1|1 1|0 0|0 1|0 1|1")
                +site(140,"G","1|1 .|. 1|0 0|0 1|1 1|0")+site(105,"G","0|0 0|0 0|0 0|0 0|0 0|0")
                +site(1100,"G","1|0 0|0 1|1 0|1 1|1 1|1");
    }
    private int run(Path input,String destination,String... opts) {
        var args=new ArrayList<>(List.of("stats","--vcf",input.toString(),"--out",root.resolve(destination).toString(),"--max-distance-kb","1"));
        args.addAll(List.of(opts));
        try (var log=new PrintStream(new ByteArrayOutputStream())) {
            return PopLdDecayCli.run(args.toArray(String[]::new),log,log);
        }
    }
    private List<String> read(String out,String file) throws Exception {
        try (var r=FollowupSupport.textReader(root.resolve(out).resolve(file))) { return r.lines().toList(); }
    }

    @Test void reproducesStockPhaseAndHistoricalAlleleOrdering() throws Exception {
        Path phased=Files.writeString(root.resolve("p.vcf"),HEADER+records());
        Path unphased=Files.writeString(root.resolve("u.vcf"),HEADER+records().replace('|','/'));
        for (String ed:List.of("3.41","3.42")) {
            assertEquals(0,run(phased,"p"+ed,"--edition",ed));
            assertEquals("1000\t0.0571\tNA\t0.0571\tNA\t1",read("p"+ed,"decay.stat.gz").get(6));
            assertEquals(0,run(unphased,"u"+ed,"--edition",ed));
            assertEquals("1000\t0.0143\tNA\t0.0143\tNA\t1",read("u"+ed,"decay.stat.gz").get(6));
        }
        assertEquals(0,run(unphased,"legacy","--edition","3.26","--out-type","1"));
        assertEquals("1000\t0.0571\tNA\t0.0571\tNA\t1",read("legacy","decay.stat.gz").get(6));
        assertTrue(read("legacy","decay.LD.gz").contains("1\t100\t1100\t0.0571\t1000"));
    }

    @Test void retainsSourceHistogramDistanceOffsetAndPairOutputColumns() throws Exception {
        Path p=Files.writeString(root.resolve("p.vcf"),HEADER+records());
        assertEquals(0,run(p,"hist","--out-type","4"));
        var hist=read("hist","decay.stat.gz");
        assertEquals("#2SampleSize\t12",hist.get(1));
        assertEquals("11\t0.09\t1\t0.09\t0",hist.get(2));
        assertEquals("11\t0.31\t0\t0.31\t1",hist.get(3));
        assertTrue(hist.stream().noneMatch(s->s.startsWith("1001\t")));
        assertEquals(0,run(p,"pair","--out-type","3"));
        assertEquals("1000\t0.0571\t0.0000\t0.0571\t0.0000\t1",read("pair","decay.stat.gz").get(6));
        assertEquals(0,run(p,"joint","--out-type","6"));
        assertEquals("1000\t0.0571\tNA\t0.0571\tNA\t1",read("joint","decay.stat.gz").get(6));
        assertEquals("#chr\tSite1\tSite2\tD'\tr^2\tDist",read("joint","decay.LD.gz").get(0));
    }

    @Test void filtersTheSelectedSamplesAndKeepsFirstPassingRecordAtPosition() throws Exception {
        String r=records()+site(100,"G","1|1 0|0 1|1 0|0 1|1 0|0")+site(120,"AT","1|1 0|0 1|1 0|0 1|1 0|0");
        Path file=Files.writeString(root.resolve("p.vcf"),HEADER+r);
        Path list=Files.writeString(root.resolve("samples.txt"),"# a comment\nF A\nD A\n");
        assertEquals(0,run(file,"subset","--samples",list.toString(),"--miss","0","--het","1"));
        assertEquals(List.of("sample","A","D","F"),Files.readAllLines(root.resolve("subset/selected-samples.tsv")));
        String m=Files.readString(root.resolve("subset/manifest.yaml"));
        assertTrue(m.contains("later_duplicate_positions: 1"));
        assertTrue(m.contains("multibase_allele_exclusions: 1"));
        assertTrue(m.contains("selected_samples: 3"));
    }

    @Test void explainsMalformedInputsAndKeepsPartialResultsUnpublished() throws Exception {
        Path file=Files.writeString(root.resolve("p.vcf"),HEADER+records()+site(150,"G","0/0/0/1 0/0 0/0 0/0 1/1 0/1"));
        assertEquals(2,run(file,"poly"));
        assertTrue(Files.readString(root.resolve("poly/WARNINGS.md")).contains("diploid-coded"));
        assertFalse(Files.exists(root.resolve("poly/decay.stat.gz")));
        assertEquals(3,run(root.resolve("absent.vcf"),"absent"));
        assertTrue(Files.readString(root.resolve("absent/WARNINGS.md")).contains("absent.vcf"));
        assertEquals(2,run(file,"roster","--samples",Files.writeString(root.resolve("ids"),"A B C Z\n").toString()));
        assertTrue(Files.readString(root.resolve("roster/WARNINGS.md")).contains("absent sample"));
    }

    @Test void acceptsMissingGtWithTrailingFormatFields() throws Exception {
        String singleton=records().replace("\tGT\t","\tGT:DP\t").replace(".|.",".:0");
        Path f=Files.writeString(root.resolve("single.vcf"),HEADER+singleton);
        assertEquals(0,run(f,"single"));
        assertEquals("40\t0.0625\tNA\t0.0625\tNA\t1",read("single","decay.stat.gz").get(3));
    }
}
