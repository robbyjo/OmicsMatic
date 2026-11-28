/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.io.CleanupMode;
import static org.junit.jupiter.api.Assertions.*;

class CaddPredictAllJoinTest {
    @TempDir(cleanup=CleanupMode.NEVER) Path directory;
    static final String COPYRIGHT="##CADD synthetic source-v1.6";
    static final String HEADER="#Chrom\tPos\tRef\tAlt\tRawScore\tPHRED\n";
    int serial;
    static CaddPredictAllJoin.Limits limits(){return new CaddPredictAllJoin.Limits(20000000,20000000,128000000,10000,20000,1048576,128);}
    CaddPredictAllJoin.Result join(String header,List<String> data,String pre,CaddPredictAllJoin.Limits limits)throws IOException {
        Path input=directory.resolve("novel-"+serial+".tsv"),prescored=directory.resolve("pre-"+serial+".tsv"),out=directory.resolve("join-"+(serial++));
        Files.writeString(input,header+String.join("\n",data)+(data.isEmpty()?"":"\n"),StandardCharsets.ISO_8859_1);Files.writeString(prescored,pre,StandardCharsets.US_ASCII);
        return CaddPredictAllJoin.join(input,prescored,COPYRIGHT,out,limits,()->{});
    }
    String text(CaddPredictAllJoin.Result result)throws IOException{return Files.readString(result.plaintext(),StandardCharsets.ISO_8859_1);}
    @Test void exactChromosomeNumericAlleleAndWholeLineFallbackOrder()throws Exception {
        var input=List.of("2\t10\tA\tC\t1\t2","2\t2\tA\tG\t1\t2","2\t2\tA\tC\t1\t2","10\t2\tG\tA\t1\t2","2\t02\tA\tC\t1\t2");
        var result=join(HEADER,input,"## Prescored variant file\n",limits());
        var expected=List.of(input.get(3),input.get(4),input.get(2),input.get(1),input.get(0));
        assertEquals(COPYRIGHT+"\n"+HEADER+String.join("\n",expected)+"\n",text(result));assertEquals(5,result.rows());assertEquals(Files.size(result.plaintext()),result.outputBytes());
    }
    @Test void opaqueNonAsciiAnnotationBytesRemainLiteral()throws Exception {
        String header="#Chrom\tPos\tRef\tAlt\tGene\tRawScore\tPHRED\n";
        var data=List.of("1\t1\tA\tC\tÿ\t1\t2","1\t1\tA\tC\té\t1\t2","1\t1\tA\tC\tz\t1\t2");
        assertEquals(COPYRIGHT+"\n"+header+data.get(2)+"\n"+data.get(1)+"\n"+data.get(0)+"\n",text(join(header,data,"## Prescored variant file\n",limits())));
    }
    @Test void exactDuplicatesAndExplicitEmptyPopulationArePreserved()throws Exception {
        String row="1\t1\tA\tC\t1\t2";var duplicate=join(HEADER,List.of(row,row),"## Prescored variant file\n",limits());
        assertEquals(2,duplicate.rows());assertEquals(COPYRIGHT+"\n"+HEADER+row+"\n"+row+"\n",text(duplicate));
        var empty=join(HEADER,List.of(),"## Prescored variant file\n",limits());assertEquals(0,empty.rows());assertEquals(COPYRIGHT+"\n"+HEADER,text(empty));
    }
    @Test void coordinatesBeyondDoubleAndLongPrecisionAreNeverRoundedForSorting()throws Exception {
        var data=List.of("1\t92233720368547758081234567\tA\tC\t1\t2","1\t9007199254740993\tA\tC\t1\t2","1\t9007199254740992\tA\tC\t1\t2");
        assertEquals(COPYRIGHT+"\n"+HEADER+data.get(2)+"\n"+data.get(1)+"\n"+data.get(0)+"\n",text(join(HEADER,data,"## Prescored variant file\n",limits())));
    }
    @Test void cachedRowsAndMalformedSourceSchemasAdmitNoResult() {
        assertThrows(IOException.class,()->join(HEADER,List.of("1\t1\tA\tC\t1\t2"),"## Prescored variant file\n1\t1\tA\tC\t1\t2\n",limits()));
        for(String line:List.of("1\tNaN\tA\tC\t1\t2","1\t1.0\tA\tC\t1\t2","1\t1\tA\tC\t1","chr 1\t1\tA\tC\t1\t2"))assertThrows(IOException.class,()->join(HEADER,List.of(line),"## Prescored variant file\n",limits()));
    }
    @Test void wholeSourceRowAndOutputBoundsFailRatherThanDroppingRows() {
        var rows=List.of("1\t1\tA\tC\t1\t2","1\t2\tA\tC\t1\t2");
        var source=new CaddPredictAllJoin.Limits(5,200000,200000,100,20000,1048576,128);
        var output=new CaddPredictAllJoin.Limits(200000,5,200000,100,20000,1048576,128);
        var count=new CaddPredictAllJoin.Limits(200000,200000,200000,1,20000,1048576,128);
        for(var bound:List.of(source,output,count))assertThrows(IOException.class,()->join(HEADER,rows,"## Prescored variant file\n",bound));
    }
    @Test void externalMergeKeepsEveryWholeRowAndRefusesInsufficientRunCapacity()throws Exception {
        String gene="x".repeat(1000),header="#Chrom\tPos\tRef\tAlt\tGene\tRawScore\tPHRED\n";var rows=new ArrayList<String>();
        for(int i=3000;i>0;i--)rows.add("1\t"+i+"\tA\tC\t"+gene+i+"\t1\t2");
        var result=join(header,rows,"## Prescored variant file\n",limits());assertEquals(3000,result.rows());var actual=text(result).split("\n",-1);
        for(int i=1;i<=3000;i++)assertEquals("1\t"+i+"\tA\tC\t"+gene+i+"\t1\t2",actual[i+1]);
        var few=new CaddPredictAllJoin.Limits(20000000,20000000,128000000,10000,20000,1048576,2);
        assertThrows(IOException.class,()->join(header,rows,"## Prescored variant file\n",few));
    }
    @Test void unterminatedSourceTailIsRetainedAsAnError()throws Exception {
        Path novel=directory.resolve("unterminated.tsv"),pre=directory.resolve("pre.tsv");Files.writeString(novel,HEADER+"1\t1\tA\tC\t1\t2",StandardCharsets.ISO_8859_1);Files.writeString(pre,"## Prescored variant file\n");
        assertThrows(IOException.class,()->CaddPredictAllJoin.join(novel,pre,COPYRIGHT,directory.resolve("new"),limits(),()->{}));
    }
}
