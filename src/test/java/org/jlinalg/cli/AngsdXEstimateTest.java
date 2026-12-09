/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.DataOutputStream;
import java.nio.ByteBuffer;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.HexFormat;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AngsdXEstimateTest {
    @TempDir Path dir;
    private static AngsdXInput.Filters filters() {
        return new AngsdXInput.Filters(0,1000,0.05,2,200,false);
    }

    @Test void panelUsesStrandFirstPassingDuplicateAndDistanceToNextSite() throws Exception {
        Path p=dir.resolve("panel");
        Files.writeString(p,"position base frequency strand other\n20 A 0.2 + G\n26 A 0.3 - C\n"
                +"26 C 0.6 + G\n36 C 0.8 + T\n60 G 0.01 + C\n");
        var m=AngsdXInput.panel(p,filters());
        assertEquals(List.of(new AngsdXInput.Marker(26,3,2,0.3),new AngsdXInput.Marker(36,1,3,0.8)),m);
        assertEquals(1,AngsdXInput.panel(p,new AngsdXInput.Filters(0,1000,0.05,2,200,true)).size());
    }

    @Test void countsUseOneBasedRecordsAndRequireAllEightPassingFlanks() throws Exception {
        Path p=dir.resolve("x.icnts.gz");
        try (var f=new DataOutputStream(new GZIPOutputStream(Files.newOutputStream(p)))) {
            for (int marker:new int[]{10,30}) for (int offset=-4;offset<=4;offset++) {
                int[] row={marker+offset+1,2,0,0,0};
                if (offset==0) {row[2]=2;row[1]=1;}
                if (marker==30 && offset==2) row[1]=1;
                for (int v:row) f.writeInt(Integer.reverseBytes(v));
            }
        }
        var panel=List.of(new AngsdXInput.Marker(10,1,0,0.25),new AngsdXInput.Marker(30,1,0,0.25));
        var r=AngsdXInput.read(p,panel,filters(),7,null);
        assertEquals(18,r.countRows());assertEquals(17,r.depthPassing());assertEquals(1,r.sites().size());
        var first=r.sites().get(0);
        assertEquals(10,first.position());assertEquals(1,first.major());assertEquals(3,first.depth());
        assertEquals(16,first.flankDepth());assertEquals(1,first.errors());assertEquals(0.75,first.nonMajorFrequency());
    }

    @Test void uncertaintyUsesTheHistoricalReversedMomentDenominator() throws Exception {
        var sites=List.of(new AngsdXInput.Site(20,0,10,2,80,4,1,1,0.8),
                new AngsdXInput.Site(60,2,20,2,40,3,0,1,0.5),
                new AngsdXInput.Site(90,1,10,0,60,2,0,0,0.4));
        var r=AngsdXModel.fit(sites,0,2,false);
        assertEquals(0.05,r.flankRate(),1e-14);
        assertEquals((0.1-0.05)/(1.7/3-0.05),r.estimates().get(0).moments(),1e-14);
        double[] omitted=new double[]{(0.1/3-0.05)/(0.9/3*(1-4*0.05/3)),
                (0.2/3-6.0/140)/(1.2/3*(1-4*(6.0/140)/3)),
                (0.3/3-7.0/120)/(1.3/3*(1-4*(7.0/120)/3))};
        double mean=java.util.Arrays.stream(omitted).average().orElseThrow();
        double expected=Math.sqrt(2.0/3*java.util.Arrays.stream(omitted).map(x->(x-mean)*(x-mean)).sum());
        assertEquals(expected,r.estimates().get(0).momentsSe(),1e-12);
        assertEquals(-1,r.estimates().get(0).mlSe());
        assertEquals(4,r.estimates().size());
    }

    @Test void logBinomialsMatchTheLinuxAngsdOracleForEveryDefaultDepthAndErrorCount() throws Exception {
        // SHA-256 of big-endian binary64 values from fet.c's expression with glibc 2.39 lgamma.
        var digest=MessageDigest.getInstance("SHA-256");
        var bytes=ByteBuffer.allocate(Double.BYTES);
        for (int depth=0;depth<=200;depth++) {
            for (int errors=0;errors<=depth;errors++) {
                bytes.putDouble(0,AngsdLogBinomial.logChoose(depth,errors));
                digest.update(bytes.array());
            }
        }
        assertEquals("da848ca067ec7e1e3ae0ac899156d04fef5867fd21b3ed8e36b5daa8d9065873",
                HexFormat.of().formatHex(digest.digest()));
    }

    @Test void logBinomialSupportsHigherDepthsAndSparseOrBalancedErrors() {
        assertEquals(0x1.4f28f8ec44900p+6,AngsdLogBinomial.logChoose(1000,17));
        assertEquals(0x1.b0f5578424c68p+12,AngsdLogBinomial.logChoose(10001,5000));
        assertEquals(0x1.ba18a99900000p+3,AngsdLogBinomial.logChoose(1000000,1));
        assertEquals(0x1.0cfe601162000p+12,AngsdLogBinomial.logChoose(1000000,501));
        assertEquals(0x1.4a84b10fc7ba0p+29,AngsdLogBinomial.logChoose(1000000000,500000000));
        assertEquals(0x1.0beeeb59d0000p+20,AngsdLogBinomial.logChoose(2147483646,100000));
    }

    @Test void optimizerCanReachAValidNegativeEstimateAndEmptyDataAreExplicit() throws Exception {
        double x=AngsdXBrent.minimum(v->(v+0.025)*(v+0.025),0.499999,1e-4);
        assertEquals(-0.025,x,1e-8);
        for (var r:AngsdXModel.fit(List.of(),100,2,false).estimates()) {
            assertTrue(Double.isNaN(r.moments()));assertTrue(Double.isNaN(r.mlSe()));
        }
    }
}
