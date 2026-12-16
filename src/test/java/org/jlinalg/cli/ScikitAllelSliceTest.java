/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import io.jhdf.HdfFile;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ScikitAllelSliceTest {
    @TempDir Path dir;

    private Path fixture(String name, boolean chromosomes, Object gt, Object gp) {
        Path path=dir.resolve(name+".h5");
        try (var h=HdfFile.write(path)) {
            var g=h.putGroup("calls");
            g.putDataset("samples",new String[]{"C","A","B"});
            var v=g.putGroup("variants");
            if (chromosomes) v.putDataset("CHROM",new String[]{"2","1","1","2"});
            v.putDataset("POS",new int[]{70,50,50,10});
            var c=g.putGroup("calldata");
            c.putDataset("GT",gt);
            c.putDataset("GP",gp);
        }
        return path;
    }
    private int run(Path file,String dest,String... flags) {
        var args=new ArrayList<>(List.of("slice","--input",file.toString(),"--out",dir.resolve(dest).toString(),"--group","calls"));
        args.addAll(Arrays.asList(flags));
        return ScikitAllelSlice.run(args.toArray(String[]::new),System.out,System.err);
    }

    @Test void slicePreservesRanksRepeatsSourceOrderAndPartialMissingValues() throws Exception {
        byte[][][] gt=new byte[4][3][2];
        gt[1][2]=new byte[]{-1,2};
        gt[2][0]=new byte[]{1,0};
        float[][][] gp=new float[4][3][3];
        gp[1][2]=new float[]{Float.NaN,0.2f,0.1f};
        Path h=fixture("calls",true,gt,gp);
        Path ids=dir.resolve("ids");
        Files.writeString(ids,"B\nC\n");
        assertEquals(0,run(h,"result","--fields","GP,GT","--region","1:50-50","--samples",ids.toString()));
        var rows=Files.readAllLines(dir.resolve("result/calls.tsv"));
        assertEquals(List.of("variant_index\tchromosome\tposition\tsample_index\tsample\tGP\tGT",
            "1\t1\t50\t0\tC\t0.0,0.0,0.0\t0,0","1\t1\t50\t2\tB\tNaN,0.2,0.1\t-1,2",
            "2\t1\t50\t0\tC\t0.0,0.0,0.0\t1,0","2\t1\t50\t2\tB\t0.0,0.0,0.0\t0,0"),rows);
        assertEquals(List.of("sample_index\tsample","0\tC","2\tB"),Files.readAllLines(dir.resolve("result/samples.tsv")));
        assertEquals(3,Files.readAllLines(dir.resolve("result/variants.tsv")).size());
        assertEquals(0,run(h,"empty","--region","chr1:51-51"));
        assertEquals(1,Files.readAllLines(dir.resolve("empty/calls.tsv")).size());
        assertTrue(Files.exists(dir.resolve("empty/WARNINGS.md")));
    }
    @Test void declaredSingleContigIsExplicitAndHaploidStorageRetainsRank() throws Exception {
        long[][] gt=new long[4][3];
        gt[0]=new long[]{2,0,-1};
        Path h=fixture("unknown",false,gt,new double[4][3]);
        assertEquals(2,run(h,"unlabelled"));
        assertFalse(Files.exists(dir.resolve("unlabelled/calls.tsv")));
        assertEquals(0,run(h,"declared","--region","2:70-70","--chromosome-if-absent","2","--fields","GT,GP"));
        assertEquals("0\t2\t70\t0\tC\t2\t0.0",Files.readAllLines(dir.resolve("declared/calls.tsv")).get(1));
        assertTrue(Files.readString(dir.resolve("declared/WARNINGS.md")).contains("supplied"));
        assertEquals(2,run(h,"inverted","--region","2:22-11","--chromosome-if-absent","2"));
    }
    @Test void invalidAxesAndDtypesDoNotPublishPartialProducts() throws Exception {
        Path shortGt=fixture("short",true,new int[3][3][2],new double[4][3][3]);
        assertEquals(2,run(shortGt,"shape"));
        Path floatGt=fixture("float",true,new double[4][3][2],new byte[4][3][3]);
        assertEquals(2,run(floatGt,"dtype"));
        assertEquals(2,run(floatGt,"gp-type","--fields","GP"));
        byte[][] gt=new byte[4][3];
        gt[2][2]=-2;
        assertEquals(2,run(fixture("bad",true,gt,new float[4][3]),"allele"));
        for (String dest:List.of("shape","dtype","gp-type","allele")) {
            assertFalse(Files.exists(dir.resolve(dest+"/calls.tsv")));
            assertTrue(Files.readString(dir.resolve(dest+"/analysis-status.json")).contains("failed"));
        }
    }
    @Test void missingFilesUnknownSamplesAndRepeatedSamplesHaveActionableStatus() throws Exception {
        Path f=fixture("valid",true,new int[4][3][2],new float[4][3][3]);
        assertEquals(3,run(dir.resolve("missing.h5"),"skip"));
        assertEquals(3,run(f,"no-ids","--samples",dir.resolve("unmounted").toString()));
        Path ids=dir.resolve("selection");
        Files.writeString(ids,"X\n");
        assertEquals(2,run(f,"unknown","--samples",ids.toString()));
        Files.writeString(ids,"B\nB\n");
        assertEquals(2,run(f,"duplicate","--samples",ids.toString()));
        assertEquals(2,run(f,"redundant-chrom","--chromosome-if-absent","1"));
        assertEquals(2,run(f,"unknown-field","--fields","DP"));
    }
}
