/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.BitSet;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SmeNativeCliTest {
    @TempDir Path directory;
    private static final int[][] RAW = {
        {0,2,1,2,1,0,0,1}, {1,0,2,2,1,0,1,2}, {2,1,0,1,2,0,1,0},
        {1,1,0,0,2,2,0,1}, {2,0,0,2,2,1,0,2}, {0,1,1,2,1,1,0,2}
    };
    private static final double[] Y = {-1.2,.4,2.4,-.6,-1.4,.6,-1.3,1.1};
    private static final double[][] Z = {{.1,.9,0,-1.2,1.5,-.7,-1.9,.5},{2.2,.6,1.5,-.8,1.8,-1.2,.1,2.1}};

    private void writePanel() throws Exception {
        StringBuilder fam = new StringBuilder(), bim = new StringBuilder(), phenotype = new StringBuilder("FID IID Trait\n");
        for (int i = 0; i < Y.length; i++) {
            fam.append(i+1).append(" 1 0 0 0 -9\n");
            int reversed = Y.length - i - 1;
            phenotype.append(reversed+1).append(".0 99 ").append(Y[reversed]).append('\n');
        }
        var bed = new ByteArrayOutputStream();
        bed.write(new byte[]{0x6c,0x1b,1});
        int[] bits = {0,2,3};
        for (int i = 0; i < RAW.length; i++) {
            bim.append("1\tv").append(i).append("\t0\t").append(i+1).append("\tA\tC\n");
            for (int j = 0; j < RAW[i].length; j += 4) {
                int packed = 0;
                for (int k = 0; k < 4; k++) packed |= bits[RAW[i][j+k]] << (2*k);
                bed.write(packed);
            }
        }
        Files.write(directory.resolve("x.bed"),bed.toByteArray());
        Files.writeString(directory.resolve("x.bim"),bim);
        Files.writeString(directory.resolve("x.fam"),fam);
        Files.writeString(directory.resolve("y.pheno"),phenotype);
    }

    private static SmePartnerMask.Selection mask(int divisor) {
        var set = new BitSet(); set.set(2); set.set(4);
        return new SmePartnerMask.Selection(set,divisor,0);
    }

    @Test void sourceEquationsMatchIndependentDenseRIncludingUnconstrainedNegativeVarianceComponent() throws Exception {
        writePanel();
        var panel = SmeInputs.read(directory.resolve("x"),directory.resolve("y.pheno"),"Trait","fid");
        var exact = new SmeMoments(panel.x(),panel.y(),null).fit(0,mask(2));
        assertEquals(-.12977839111179695, exact.vc()[1], 1e-12);
        assertEquals(.03878185304028849, exact.samplingVariance()[1],1e-12);
        assertEquals(-.07711161342845721,exact.pve()[1],1e-12);
        assertEquals(.74505342773945316,exact.p()[1],1e-12);
        var mc = new SmeMoments(panel.x(),panel.y(),Z).fit(0,mask(3));
        assertEquals(-.5304191323591629,mc.vc()[1],1e-12);
        assertEquals(.2770280264307539,mc.samplingVariance()[1],1e-12);
        assertEquals(.8432152707374881,mc.p()[1],1e-12);
        assertEquals(-.1909614271479357,mc.pve()[1],1e-12);
        double[] centered = {-3.125,1.875,2.875,-.125,-3.125,-1.125,1.875,.875};
        var undefined = new SmeMoments(panel.x(),centered,Z).fit(0,mask(2));
        assertEquals(-.01595258,undefined.samplingVariance()[1],1e-8);
        assertEquals("NEGATIVE_INTERACTION_SAMPLING_VARIANCE",undefined.status());
        assertTrue(Double.isNaN(undefined.p()[1]));
        double[][] orthogonal = new double[Y.length][Y.length];
        for (int i=0;i<Y.length;i++) orthogonal[i][i]=Math.sqrt(Y.length);
        assertArrayEquals(exact.vc(), new SmeMoments(panel.x(),panel.y(),orthogonal).fit(0,mask(2)).vc(), 1e-11);
    }

    @Test void publishedMaskOrderCountsSelfBeforeClearingAndAppliesExclusion() throws Exception {
        var path = directory.resolve("mask.h5");
        try (var h = HdfFile.write(path)) {
            h.putGroup("gxg").putDataset("0",new int[]{0,2,2,3,4,25});
            h.putGroup("ld").putDataset("0",new int[]{3});
        }
        try (var mask = new SmePartnerMask(path,6,"gxg","ld")) {
            var selection=mask.select(0);
            assertEquals(List.of(2,4),selection.partners().stream().boxed().toList());
            assertEquals(3,selection.divisor());
            assertEquals(1,selection.ignoredOutOfRange());
            assertThrows(java.io.IOException.class,()->mask.select(1));
        }
        try (var mask = new SmePartnerMask(null,6,"gxg","ld")) {
            assertEquals(5,mask.select(0).divisor());
        }
        assertThrows(java.io.IOException.class,()->new SmePartnerMask(path,6,"bad","other"));
    }

    @Test void cliAlignsFidAndReportsOneSidedEffectAndAllComponents() throws Exception {
        writePanel();
        Path mask = directory.resolve("mask.h5");
        try (var h=HdfFile.write(mask)) {h.putGroup("gxg").putDataset("0",new int[]{2,4});}
        Files.writeString(directory.resolve("ids"),"v0\n");
        var s = new PrintStream(new ByteArrayOutputStream());
        var out = directory.resolve("out");
        assertEquals(0,SmeNativeCli.run(new String[]{"--bfile",directory.resolve("x").toString(),"--phenotypes",
                directory.resolve("y.pheno").toString(),"--sample-key","fid","--mask",mask.toString(),"--variants",
                directory.resolve("ids").toString(),"--out",out.toString()},s,s));
        var values=Files.readAllLines(out.resolve("results.tsv")).get(1).split("\t");
        assertArrayEquals(new String[]{"v0","1","1","1"}, Arrays.copyOf(values,4));
        assertEquals(.74505342773945316,Double.parseDouble(values[4]),1e-12);
        assertEquals(4,Files.readAllLines(out.resolve("components.tsv")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Exact traces"));
    }

    @Test void distinguishesMissingPhenotypesFromObservedZeroAndRejectsInvalidJoin() throws Exception {
        writePanel();
        Path phenotypes=directory.resolve("y.pheno");
        StringBuilder rows=new StringBuilder("FID IID Trait\n");
        String[] vals={"0","NA","-9","2","1","4","0","5"};
        for(int i=0;i<vals.length;i++) rows.append(i+1).append(" 1 ").append(vals[i]).append('\n');
        Files.writeString(phenotypes,rows);
        var panel=SmeInputs.read(directory.resolve("x"),phenotypes,"Trait","fid-iid");
        assertArrayEquals(new int[]{0,3,4,5,6,7},panel.included());
        assertArrayEquals(new double[]{0,0,-1,2,0,3},panel.y(),1e-12);
        assertEquals(2,panel.zeroPhenotypes());
        Files.writeString(phenotypes,rows.toString().replace("7 1 0","7 2 0"));
        assertThrows(java.io.IOException.class,()->SmeInputs.read(directory.resolve("x"),phenotypes,"Trait","fid-iid"));
        assertEquals("NO_ACTIVE_PARTNERS",new SmeMoments(panel.x(),panel.y(),null)
                .fit(0,new SmePartnerMask.Selection(new BitSet(),1,0)).status());
    }
    @Test void literalFidsTakePrecedenceAndNumericAliasesMustBeUnique() throws Exception {
        var participants = List.of(
                new org.jlinalg.genetics.PlinkBedDataset.Sample("1", "a", true, 0),
                new org.jlinalg.genetics.PlinkBedDataset.Sample("1.0", "b", true, 0),
                new org.jlinalg.genetics.PlinkBedDataset.Sample("2", "c", true, 0));
        Path table = directory.resolve("sample-keys.tsv");
        Files.writeString(table, "FID IID trait\n2.00 c 30\n1.0 b 20\n1 a 10\n");
        var data = SmeInputs.readSamples(table, participants, "fid", false, "trait");
        assertArrayEquals(new double[]{10, 20, 30}, data.rows()[0], 0);
        assertEquals(1, data.matchedAliasCount());
        Files.writeString(table, "FID IID trait\n1.00 b 20\n1 a 10\n2 c 30\n");
        var failure = assertThrows(java.io.IOException.class,
                () -> SmeInputs.readSamples(table, participants, "fid", false, "trait"));
        assertTrue(failure.getMessage().contains("ambiguous"));
    }
}
