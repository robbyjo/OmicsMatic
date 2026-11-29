package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
class HicProRowsTest {
    @TempDir Path temporary;
    Path write(String name,String text)throws IOException{Path p=temporary.resolve(name);Files.writeString(p,text);return p;}
    @Test void completeMultisetsPreserveDuplicateMultiplicity()throws Exception{
        var c=HicProDataTest.capacity();Path a=write("a","id2\nid1\nid1\n"),b=write("b","id1\nid2\nid1\n");HicProRows.compare(a,b,temporary.resolve("same"),c,()->{});Path fewer=write("fewer","id1\nid2\n");assertThrows(IOException.class,()->HicProRows.compare(a,fewer,temporary.resolve("fewer-work"),c,()->{}));
    }
    @Test void selectedRowsCannotInventAnIdOrDuplicateAnExistingMember()throws Exception{
        var c=HicProDataTest.capacity();Path a=write("a","id1\nid2\nid2\n");HicProRows.subset(a,write("good","id2\nid2\n"),temporary.resolve("pass"),c,()->{});assertThrows(IOException.class,()->HicProRows.subset(a,write("bad","id1\nid1\n"),temporary.resolve("fail"),c,()->{}));
    }
    @Test void hierarchyMergesMoreThanThirtyTwoRunsWithoutDroppingRows()throws Exception{
        Path a=temporary.resolve("large");try(var out=Files.newBufferedWriter(a)){for(int i=330001;i>0;i--)out.write("key"+(i%113)+"\n");}Path output=temporary.resolve("distinct");assertEquals(113,HicProRows.distinct(a,output,temporary.resolve("runs"),HicProDataTest.capacity(),()->{}));assertEquals(113,Files.readAllLines(output).size());assertTrue(Files.isRegularFile(temporary.resolve("runs/merge-0000-00000000.tsv")));
    }
    @Test void declaredCapacityRejectsTheWholeInputInsteadOfTakingAPrefix()throws Exception{
        var c=HicProDataTest.capacity();var tiny=new HicProRequest.Capacity(c.fileBytes(),c.decodedBytes(),c.lineBytes(),1,c.fragments(),c.bins(),c.pixels(),c.bundleBytes(),c.bundleMembers());assertThrows(IOException.class,()->HicProRows.sort(write("a","a\nb\nc\n"),temporary.resolve("runs"),tiny,()->{}));assertTrue(Files.isRegularFile(temporary.resolve("a")));
    }
}
