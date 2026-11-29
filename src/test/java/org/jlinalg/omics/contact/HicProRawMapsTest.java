/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics.contact;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.omics.contact.HicProContactAudit.*;
class HicProRawMapsTest {
    private static final Limits LIMITS=new Limits(100,1000,1000,1024,100000);
    private static Map<String,Long> refs(){var m=new LinkedHashMap<String,Long>();m.put("chr2",1999L);m.put("chr1",5L);return m;}
    private static String pairs(){return "r1\tchr2\t1\t+\tchr2\t1000\t-\tNA\n"+"r2\tchr2\t1001\t-\tchr1\t5\t+\tNA\n";}
    private static Matrix matrix()throws IOException{return HicProRawMaps.inspect(new StringReader(pairs()),refs(),List.of(1000L),Set.of("r1","r2"),LIMITS).matrices().get(0);}
    private static String bed(){return "chr2\t0\t1000\t1\nchr2\t1000\t2000\t2\nchr1\t0\t5\t3\n";}
    private static String pixels(){return "1\t1\t1\n2\t3\t1\n";}
    @Test void originalUpperPixelsUseOneBasedEndpointsAndCompleteGenomeOrder()throws Exception {var m=matrix();assertEquals(3,m.bins());assertEquals(Map.of(key(0,0),1L,key(1,2),1L),m.pixels());assertEquals("chr2",m.chromosomes().get(0).name());}
    @Test void preservesOriginalBedTailOverrunInsteadOfRepairingIt()throws Exception {assertEquals(new HicProRawMaps.Verified(3,2,2,1),HicProRawMaps.verify(matrix(),new StringReader(bed()),new StringReader(pixels()),LIMITS));assertThrows(IOException.class,()->HicProRawMaps.verify(matrix(),new StringReader(bed().replace("1000\t2000","1000\t1999")),new StringReader(pixels()),LIMITS));}
    @Test void wholeChromosomesShorterThanResolutionHaveTheirOwnOriginalWidth()throws Exception {var m=HicProRawMaps.inspect(new StringReader("r c 5 + c 1 -\n"),Map.of("c",5L),List.of(1000L),null,LIMITS).matrices().get(0);assertEquals(1,m.bins());assertEquals(0,HicProRawMaps.verify(m,new StringReader("c\t0\t5\t1\n"),new StringReader("1\t1\t1\n"),LIMITS).sourceBedTailOverruns());}
    @Test void duplicateReadIdsRemainRepeatedContactContributions()throws Exception {var m=HicProRawMaps.inspect(new StringReader(pairs()+pairs()),refs(),List.of(1000L),null,LIMITS).matrices().get(0);assertEquals(4,m.pairs());assertEquals(2L,m.pixels().get(key(0,0)));}
    @Test void everyResolutionUsesAllPairsWithoutSelectingAChromosomeSubset()throws Exception {var result=HicProRawMaps.inspect(new StringReader(pairs()),refs(),List.of(1000L,2000L),null,LIMITS);assertEquals(2,result.matrices().size());for(var m:result.matrices())assertEquals(2,m.pairs());assertEquals(2,result.matrices().get(1).bins());}
    @Test void changedDroppedDuplicatedAndReorderedRowsAreRefused()throws Exception {for(String data:List.of(pixels().replace("2\t3\t1","2\t3\t2"),"1\t1\t1\n",pixels()+"2\t3\t1\n","2\t3\t1\n1\t1\t1\n"))assertThrows(IOException.class,()->HicProRawMaps.verify(matrix(),new StringReader(bed()),new StringReader(data),LIMITS));}
    @Test void idsCoordinatesAndMembershipAreLiteral(){for(String data:List.of(pairs().replace("chr2","2"),pairs().replace("chr1\t5","chr1\t6")))assertThrows(IOException.class,()->HicProRawMaps.inspect(new StringReader(data),refs(),List.of(1000L),null,LIMITS));assertThrows(IOException.class,()->HicProRawMaps.inspect(new StringReader(pairs()),refs(),List.of(1000L),Set.of("r1"),LIMITS));}
    @Test void sourceZeroIdsAndCorrectedOrIncompleteBinPopulationsDoNotPass()throws Exception {assertThrows(IOException.class,()->HicProRawMaps.verify(matrix(),new StringReader(bed().replace("1000\t1","1000\t0")),new StringReader(pixels()),LIMITS));assertThrows(IOException.class,()->HicProRawMaps.verify(matrix(),new StringReader(bed()+bed()),new StringReader(pixels()),LIMITS));}
    @Test void wholeStreamAndPixelCapacitiesNeverTruncate(){for(var cap:List.of(new Limits(1,1000,1000,1024,100000),new Limits(100,1000,1,1024,100000),new Limits(100,1000,1000,1024,10),new Limits(100,2,1000,1024,100000)))assertThrows(IOException.class,()->HicProRawMaps.inspect(new StringReader(pairs()),refs(),List.of(1000L),null,cap));}
}
