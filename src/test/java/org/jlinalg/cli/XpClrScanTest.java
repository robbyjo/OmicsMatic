/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.stats.NumpyRandomState;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class XpClrScanTest {
    @TempDir Path root;
    private static final String HEADER="##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA1\tA2\tB1\tB2\tB3\n";
    private static final String[] GENOTYPES={"1|1 1|1 0|1 0|1 0|0","0|0 0|0 1|1 1|1 0|0",
        "1|1 .|1 0|0 1|0 1|.","0|0 0|0 0|1 1|0 1|1","1|1 0|1 0|0 1|0 1|1"};
    private Path vcf(String filename,String[] rows) throws IOException {
        StringBuilder text=new StringBuilder(HEADER);
        for (int i=0;i<rows.length;i++)
            text.append("1\t").append(100*(i+1)).append("\t.\tA\tG\t.\tPASS\t.\tGT\t")
                .append(rows[i].replace(' ','\t')).append('\n');
        return Files.writeString(root.resolve(filename),text);
    }
    private int scan(Path input,String name,String... more) {
        var args=new ArrayList<>(List.of("scan","--vcf",input.toString(),"--samples-a","A1,A2",
            "--samples-b","B1,B2,B3","--chr","1","--size","500","--step","500","--start","1",
            "--stop","1001","--min-snps","2","--out",root.resolve(name).toString()));
        args.addAll(List.of(more));
        try (var log=new PrintStream(new ByteArrayOutputStream())) {
            return XpClrCli.run(args.toArray(String[]::new),log,log);
        }
    }

    @Test void phasedAndDosageModesReproduceIndependentOriginalIncludingPartialCalls() throws Exception {
        Path input=vcf("panel.vcf",GENOTYPES);
        for (boolean phased:new boolean[]{false,true}) {
            String name=String.valueOf(phased);
            assertEquals(0,scan(input,name,"--phased",name));
            var lines=Files.readAllLines(root.resolve(name+"/xpclr.tsv"));
            var row=lines.get(1).split("\t",-1);
            assertArrayEquals(new String[]{"100","400"},Arrays.copyOfRange(row,4,6));
            assertEquals(phased?-2.989248016082468:-1.470924328860008,Double.parseDouble(row[6]),1e-10);
            assertEquals(phased?-7.03331350703944:-3.3513300247022153,Double.parseDouble(row[7]),1e-10);
            assertEquals(.001,Double.parseDouble(row[8]));
            assertEquals("4.0",row[10]);
            assertEquals("",row[12]);
            assertEquals("1_00000501_00001000\t1\t501\t1000\t0\t0\t\t\t\t0.0\t0.0\t\t",lines.get(2));
        }
    }

    @Test void matchesTwoConsecutiveNumpyChoices() {
        var rng=new NumpyRandomState(17);
        assertArrayEquals(new int[]{102,103,105,110},XpClrScan.sample(100,115,4,rng));
        assertArrayEquals(new int[]{21,25,30},XpClrScan.sample(21,31,3,rng));
    }

    @Test void invalidPloidyAndMissingFilesHaveActionableAtomicStatus() throws Exception {
        Path bad=vcf("bad.vcf",new String[]{"0|0|1 0|0 0|1 0|1 0|0"});
        assertEquals(2,scan(bad,"ploidy"));
        assertTrue(Files.readString(root.resolve("ploidy/WARNINGS.md")).contains("Polyploid GT"));
        assertFalse(Files.exists(root.resolve("ploidy/xpclr.tsv")));
        assertEquals(3,scan(root.resolve("absent.vcf"),"missing"));
        assertFalse(Files.exists(root.resolve("missing/xpclr.tsv")));
    }

    @Test void zeroDriftAndAbsentEligibleSitesAreDistinguished() throws Exception {
        Path equal=vcf("equal.vcf",new String[]{"1|0 0|1 1|0 1|0 0|1","1|0 0|1 1|0 1|0 0|1"});
        assertEquals(2,scan(equal,"zero"));
        assertTrue(Files.readString(root.resolve("zero/WARNINGS.md")).contains("omega"));
        Path equalSparse=vcf("one.vcf",new String[]{"1|0 0|1 1|0 1|0 0|1"});
        assertEquals(0,scan(equalSparse,"sparse"));
        assertTrue(Files.readString(root.resolve("sparse/WARNINGS.md")).contains("fewer than"));
        Path fixed=vcf("fixed.vcf",new String[]{"0|0 1|1 1|1 1|1 0|1"});
        assertEquals(2,scan(fixed,"fixed"));
        assertTrue(Files.readString(root.resolve("fixed/WARNINGS.md")).contains("No eligible sites"));
    }

    @Test void subcommandHelpListsBothFormatsAndTheSeed() {
        var buffer=new ByteArrayOutputStream();
        try (var log=new PrintStream(buffer)) {
            assertEquals(0,XpClrCli.run(new String[]{"scan","--help"},log,log));
        }
        String help=buffer.toString();
        assertTrue(help.contains("--vcf") && help.contains("--map") && help.contains("--seed"));
    }
}
