package org.jlinalg.genetics;
import java.io.*;
import java.nio.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.genetics.MungeSumstatsMath.*;

/** Complete binary populations captured from unchanged original R functions. */
class MungeSumstatsOriginalMathTest {
    double[] read(String name,int columns)throws IOException {
        try(var in=getClass().getResourceAsStream("/org/jlinalg/genetics/mungesumstats/"+name+".f64")){
            assertNotNull(in,"Missing retained original R control "+name);byte[] raw=in.readAllBytes();assertEquals(0,raw.length%(8*columns));var b=ByteBuffer.wrap(raw).order(ByteOrder.LITTLE_ENDIAN);double[] x=new double[raw.length/8];for(int i=0;i<x.length;i++)x[i]=b.getDouble();return x;
        }
    }
    @Test void completeOriginalSamplePopulationsAgreeWithoutDecimalRoundTrip()throws Exception {
        int comparisons=0;
        for(String pop:new String[]{"basic","ties","zero","random"})for(SampleSize method:SampleSize.values()){
            double[] data=read("sample-"+pop+"-"+method.name().toLowerCase(java.util.Locale.ROOT),3);int n=data.length/3;double[] ca=new double[n],co=new double[n];
            for(int i=0;i<n;i++){ca[i]=data[3*i];co[i]=data[3*i+1];}
            int[] observed=sampleSizes(ca,co,method);for(int i=0;i<n;i++){assertEquals(data[3*i+2],observed[i],pop+"/"+method+"/"+i);comparisons++;}
        }
        assertEquals(16420,comparisons);
    }
    @Test void allOriginalSignedInverseTailsAndBetaRatiosAgree()throws Exception {
        int checked=0;
        for(String mode:new String[]{"p","beta"}){double[] data=read("z-from-"+mode,3);for(int i=0;i<data.length;i+=3){double actual=mode.equals("p")?zFromP(data[i],data[i+1]):zFromBeta(data[i],data[i+1]);double expected=data[i+2];assertEquals(expected,actual,2e-12*Math.abs(expected)+64*Math.ulp(expected));checked++;}}
        assertEquals(32,checked);
    }
    @Test void originalReferenceDirectedEffectSwapsAgreeOnAllSixColumns()throws Exception {
        Effect[] fields={Effect.BETA,Effect.OR,Effect.LOG_ODDS,Effect.SIGNED_SUMSTAT,Effect.Z,Effect.FRQ};double[] before=read("allele-swap-input",6),after=read("allele-swap-output",6);assertEquals(before.length,after.length);assertEquals(24,before.length);
        for(int row=0;row<4;row++)for(int j=0;j<6;j++){int index=row*6+j;double expected=(row==0||row==2)?flippedEffect(before[index],fields[j]):before[index];assertEquals(after[index],expected,16*Math.ulp(expected));}
    }
    @Test void all1053OriginalIntegerTieGroupsKeepRWideMeanBeforeTruncation()throws Exception {
        double[] data=read("integer-tied-groups",9);assertEquals(1053*9,data.length);int checked=0;
        for(int group=0;group<1053;group++){
            double[] cases=new double[3],controls=new double[3];int start=group*9;
            for(int i=0;i<3;i++){cases[i]=data[start+3*i];controls[i]=data[start+3*i+1];}
            int[] observed=sampleSizes(cases,controls,SampleSize.LDSC);
            for(int i=0;i<3;i++){assertEquals(data[start+3*i+2],observed[i],"Whole original integer-tie group "+group+" row "+i);checked++;}
        }
        assertEquals(3159,checked);
        assertEquals(Double.longBitsToDouble(0x3fd5555555555556L),MungeSumstatsMean.fractions(new double[]{.1,.4,.5},3));
        assertArrayEquals(new int[]{2,11,14},sampleSizes(new double[]{1,4,5},new double[]{9,6,5},SampleSize.LDSC));
    }
}
