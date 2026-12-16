/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import io.jhdf.HdfFile;
import io.jhdf.object.datatype.StringData;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ScikitAllelConvertTest {
    @TempDir Path dir;
    private static final String HEADER="##fileformat=VCFv4.2\n"
            +"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            +"##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Genotype probabilities\">\n"
            +"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private int run(Path file,String dest,String... options) {
        var args=new ArrayList<>(List.of("convert","--vcf",file.toString(),"--out",dir.resolve(dest).toString()));
        args.addAll(Arrays.asList(options));
        return ScikitAllelConvert.run(args.toArray(String[]::new),System.out,System.err);
    }
    @Test void sourceWidthsMissingFillPhasingAndSampleOrder() throws Exception {
        Path file=dir.resolve("multi.vcf");
        Files.writeString(file,HEADER+"C\tA\tB\n"
                +"3\t7\t.\tC\tT,A,G,N\t.\tPASS\t.\tGT:GP\t1|4|3:0,.2,.,.8\t0:1\t.|1:.,.3\n"
                +"3\t7\t.\tC\t.\t.\tPASS\t.\tGT\t0/0\t0/0\t.\n"
                +"3\t8\tx\tG\tA\t.\tPASS\t.\tGT:GP\t1:0,1\t.:.\t0/1:0,1,0\n");
        Path samples=dir.resolve("samples");
        Files.writeString(samples,"B\nC\n");
        assertEquals(0,run(file,"result","--fields","GT,GP","--samples",samples.toString(),"--region","3:7-7"));
        try (var h=new HdfFile(dir.resolve("result/genotypes.h5"))) {
            assertArrayEquals(new String[]{"C","B"},(String[])h.getDatasetByPath("/samples").getDataFlat());
            assertEquals(StandardCharsets.US_ASCII,((StringData)h.getDatasetByPath("/samples").getDataType()).getCharset());
            assertArrayEquals(new String[]{"T","A","G","","",""},(String[])h.getDatasetByPath("/variants/ALT").getDataFlat());
            assertArrayEquals(new byte[]{1,4,-1,1,0,0,-1,-1},(byte[])h.getDatasetByPath("/calldata/GT").getDataFlat());
            assertArrayEquals(new float[]{0,.2f,Float.NaN,Float.NaN,.3f,Float.NaN,Float.NaN,Float.NaN,Float.NaN,Float.NaN,Float.NaN,Float.NaN},
                    (float[])h.getDatasetByPath("/calldata/GP").getDataFlat());
        }
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("1 GP"));
    }
    @Test void partialEdgeChunksRoundTripAtBothAxes() throws Exception {
        var names=new ArrayList<String>();
        for (int s=0;s<65;s++) names.add("S"+s);
        Path file=dir.resolve("chunks.vcf");
        try (var w=Files.newBufferedWriter(file)) {
            w.write(HEADER+String.join("\t",names)+"\n");
            for (int i=1;i<=1025;i++) {
                w.write("X\t"+i+"\t.\tA\tC\t.\tPASS\t.\tGT");
                for (int s=0;s<65;s++) w.write(i==1025 && s==64 ? "\t1|0" : "\t0/0");
                w.write("\n");
            }
        }
        assertEquals(0,run(file,"out"));
        try (var h=new HdfFile(dir.resolve("out/genotypes.h5"))) {
            var gt=h.getDatasetByPath("/calldata/GT");
            assertArrayEquals(new int[]{1025,65,2},gt.getDimensions());
            assertArrayEquals(new byte[]{0,0,0,0,0,0,1,0},
                    (byte[])gt.getDataFlat(new long[]{1023,63,0},new int[]{2,2,2}));
        }
    }
    @Test void longAllelesAreLosslessWhenTotalFixedWidthMetadataExceedsTwoGiB() throws Exception {
        String ref="A".repeat(274), alt="T".repeat(271);
        String row="3\t64071\t.\t"+ref+"\t"+alt+"\t.\tPASS\t.\tGT\t1|0";
        var widths=new ScikitAllelWriter.Widths();
        widths.see(row);
        assertTrue((long)3726943*3*widths.alt>Integer.MAX_VALUE);
        assertEquals(1024,ScikitAllelWriter.chunkRows(3726943,6,widths));
        Path f=dir.resolve("long.vcf");
        Files.writeString(f,HEADER+"S\n"+row+"\n");
        assertEquals(0,run(f,"long"));
        try (var h=new HdfFile(dir.resolve("long/genotypes.h5"))) {
            assertArrayEquals(new String[]{ref},(String[])h.getDatasetByPath("/variants/REF").getDataFlat());
            assertArrayEquals(new String[]{alt,"",""},(String[])h.getDatasetByPath("/variants/ALT").getDataFlat());
            assertFalse(h.getDatasetByPath("/variants/ALT").getFilters().isEmpty());
        }
    }
    @Test void emptyRegionAndErrorsHaveExplicitProductsAndStatus() throws Exception {
        Path file=dir.resolve("s.vcf");
        Files.writeString(file,HEADER+"S\n1\t2\t.\tA\tC\t.\tPASS\t.\tGT\t1/1\n");
        assertEquals(0,run(file,"empty","--region","X"));
        assertFalse(Files.exists(dir.resolve("empty/genotypes.h5")));
        assertTrue(Files.exists(dir.resolve("empty/WARNINGS.md")));
        assertEquals(3,run(dir.resolve("unavailable"),"missing"));
        assertEquals(2,run(file,"fields","--fields","PL"));
        Files.writeString(file,HEADER+"S\n1\t2\t.\tA\tC\t.\tPASS\t.\tGT\t0/5\n");
        assertEquals(2,run(file,"invalid"));
        assertFalse(Files.exists(dir.resolve("invalid/genotypes.h5")));
    }
}
