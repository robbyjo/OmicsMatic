/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class GrapeBenchmarkTest {
    @TempDir Path tmp;
    private Path vcf(String file,int length,String sample,String alt) throws IOException {
        return Files.writeString(tmp.resolve(file),"##fileformat=VCFv4.2\n##contig=<ID=chr1,length="+length+">\n"+
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+sample+
                "\nchr1\t1\t.\tA\t"+alt+"\t.\tPASS\t.\tGT\t1/1\n");
    }
    @Test void exactInterpretation() {
        assertEquals(List.of("truvari","bench","-b","base.vcf.gz","-c","comp.vcf.gz","--includebed","regions.bed",
                "--pick","multi","-r","1000","-C","1000","-O","0.0","-p","0.0","-P","0.3",
                "-s","50","-S","15","--sizemax","100000","-o","benchmark"),
                GrapeBenchmark.command("truvari"));
    }
    @Test void compareTwoVcfs() throws IOException {
        Path a=vcf("a",110,"sample","C"), b=vcf("b",110,"sample","G");
        Path bed=Files.writeString(tmp.resolve("regions"),"chr1\t0\t110\n");
        assertEquals("sample",GrapeBenchmark.validate(a,b,bed));
        assertThrows(IOException.class,()->GrapeBenchmark.validate(a,a,bed));
        assertThrows(IOException.class,()->GrapeBenchmark.validate(a,vcf("m",109,"sample","C"),bed));
        assertThrows(IOException.class,()->GrapeBenchmark.validate(a,vcf("n",110,"different","C"),bed));
        assertThrows(IOException.class,()->GrapeBenchmark.validate(a,vcf("o",110,"sample","C,G"),bed));
        assertThrows(IOException.class,()->GrapeBenchmark.validate(a,vcf("p",110,"sample\tother","C"),bed));
    }
    @ParameterizedTest @ValueSource(strings={"","# empty\n","chr1\t-1\t50","chr1\t0\t0","chr1\t0\t111",
            "chr2\t1\t2","chr1\t3\t10\nchr1\t9\t20","chr1\t20\t25\nchr1\t2\t3","bad"})
    void invalidRegions(String intervals) throws IOException {
        Path a=vcf("a",110,"sample","C"), b=vcf("b",110,"sample","G");
        Path bed=Files.writeString(tmp.resolve("x"),intervals);
        assertThrows(IOException.class,()->GrapeBenchmark.validate(a,b,bed));
    }
}
