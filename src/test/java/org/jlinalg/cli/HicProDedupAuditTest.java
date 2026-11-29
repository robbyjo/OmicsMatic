package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
class HicProDedupAuditTest {
    @TempDir Path temporary;
    Path write(String name,String text)throws IOException{Path p=temporary.resolve(name);Files.writeString(p,text);return p;}
    static String row(String id,String strand,int pos){return id+"\tchr1\t"+pos+"\t"+strand+"\tchr2\t20\t-\tNA\tNA\tNA\t40\t40\t\n";}
    @Test void sourceCoordinateKeyIgnoresStrandButRequiresAnOriginalRow()throws Exception{
        Path all=write("all",row("a","+",10)+row("b","-",10)+row("c","+",11));var r=HicProDedupAudit.run(List.of(all),write("selected",row("b","-",10)+row("c","+",11)),true,temporary.resolve("audit"),HicProDataTest.capacity(),()->{});assertEquals(1L,r.get("removed_rows"));assertEquals(false,r.get("exact_GNU_version_sort_order_independently_recomputed"));
    }
    @Test void fabricatedRepresentativeOrMissingCoordinateFails()throws Exception{
        Path all=write("all",row("a","+",10)+row("b","-",10)+row("c","+",11));int i=0;for(String rows:List.of(row("unknown","+",10)+row("c","+",11),row("a","+",10),row("a","+",10)+row("b","-",10)+row("c","+",11))){Path p=write("s"+i,rows),work=temporary.resolve("work"+i++);assertThrows(IOException.class,()->HicProDedupAudit.run(List.of(all),p,true,work,HicProDataTest.capacity(),()->{}));}
    }
    @Test void noRemovalRequiresTheCompleteRowMultiset()throws Exception{
        Path all=write("all",row("a","+",10)+row("b","-",10));assertThrows(IOException.class,()->HicProDedupAudit.run(List.of(all),write("s",row("a","+",10)),false,temporary.resolve("audit"),HicProDataTest.capacity(),()->{}));
    }
}
