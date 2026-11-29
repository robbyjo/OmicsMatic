package org.jlinalg.singlecell;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.util.function.DoubleSupplier;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.singlecell.ScDblFinderMath.*;

/** Binary reference populations returned by complete unchanged original R functions. */
class ScDblFinderOriginalMathTest {
    private ByteBuffer read(String name) throws IOException {
        try(var in=getClass().getResourceAsStream("/org/jlinalg/singlecell/scdblfinder/"+name+".f64")) {
            assertNotNull(in,"Missing complete original R reference "+name);
            byte[] raw=in.readAllBytes(); assertEquals(0,raw.length%8);
            return ByteBuffer.wrap(raw).order(ByteOrder.LITTLE_ENDIAN);
        }
    }
    private int integer(ByteBuffer b) {double n=b.getDouble();assertEquals((int)n,n);return(int)n;}
    private long[] counts(ByteBuffer b,int n) {long[] x=new long[n];for(int i=0;i<n;i++){double d=b.getDouble();x[i]=(long)d;assertEquals(x[i],d);}return x;}
    private double[] vector(ByteBuffer b,int n) {double[] x=new double[n];for(int i=0;i<n;i++)x[i]=b.getDouble();return x;}
    private void compare(double expected,DoubleSupplier actual) {
        if(!Double.isFinite(expected)) assertThrows(ArithmeticException.class,actual::getAsDouble);
        else assertEquals(expected,actual.getAsDouble(),3e-14*Math.abs(expected)+32*Math.ulp(expected));
    }

    @Test void allOriginalThresholdDiagnosticsAndUndefinedResultsAreChecked() throws Exception {
        var b=read("thresholds");int rows=integer(b);assertEquals(327,rows);
        int checked=0;
        for(int row=0;row<rows;row++) {
            int n=integer(b);double threshold=b.getDouble(),expectedFN=b.getDouble();int m=integer(b);
            boolean[] real=new boolean[n];for(int i=0;i<n;i++)real[i]=integer(b)==1;
            double[] scores=vector(b,n),expected=vector(b,m);
            compare(b.getDouble(),()->falseNegativeRate(real,scores,threshold,expectedFN));
            compare(b.getDouble(),()->falseDiscoveryRate(real,scores,threshold));
            compare(b.getDouble(),()->falsePositiveRate(real,scores,threshold));
            compare(b.getDouble(),()->expectedDeviation(real,scores,expected,threshold));
            checked+=4;
        }
        assertEquals(1308,checked);assertFalse(b.hasRemaining());
    }

    @Test void allOriginalWholeClusterPopulationsAndPairLabelsAreChecked() throws Exception {
        var b=read("cluster-counts");int rows=integer(b);assertEquals(230,rows);
        int comparisons=0;
        for(int row=0;row<rows;row++) {
            int n=integer(b);double rawRate=b.getDouble(),per1k=b.getDouble();boolean heterotypic=integer(b)==1;
            long[] sizes=counts(b,n);compare(b.getDouble(),()->homotypicProportion(sizes,1_000_000));comparisons++;
            int m=integer(b);var actual=expectedDoublets(sizes,Double.isNaN(rawRate)?null:rawRate,per1k,heterotypic,1_000_000);
            assertEquals(m,actual.size());
            for(int i=0;i<m;i++) {
                var pair=actual.get(i);assertEquals(integer(b),pair.first());assertEquals(integer(b),pair.second());
                compare(b.getDouble(),pair::expected);comparisons+=3;
            }
        }
        assertTrue(comparisons>5000);assertFalse(b.hasRemaining());
        System.out.println("SCDBLFINDER_ORIGINAL_CLUSTER_VALUES "+comparisons);
    }

    @Test void allOriginalSampleWeightedRatesAreChecked() throws Exception {
        var b=read("global-rates");int rows=integer(b);assertEquals(205,rows);
        for(int row=0;row<rows;row++) {
            int n=integer(b),m=integer(b);double per1k=b.getDouble();long[] sizes=counts(b,n);
            double[] rates=m==-1?null:vector(b,m);compare(b.getDouble(),()->globalDoubletRate(sizes,rates,per1k));
        }
        assertFalse(b.hasRemaining());
    }

    @Test void allOriginalExplicitAndDefaultNeighborhoodsAreChecked() throws Exception {
        var b=read("neighbors");int rows=integer(b);assertEquals(421,rows);int values=0;
        for(int row=0;row<rows;row++) {
            int n=integer(b),m=integer(b);int[] k=m==-1?null:new int[m];
            if(k!=null)for(int i=0;i<m;i++)k[i]=integer(b);
            int length=integer(b);int[] actual=neighborCounts(n,k);assertEquals(length,actual.length);
            for(int i=0;i<length;i++){assertEquals(integer(b),actual[i]);values++;}
        }
        assertFalse(b.hasRemaining());System.out.println("SCDBLFINDER_ORIGINAL_NEIGHBOR_VALUES "+values);
    }
}
