/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FacsDivaCliTest {
    @TempDir Path dir;
    private String gate(String name,String parent,int n) {
        return "<gate fullname='"+(parent.isEmpty()?name:parent+"\\"+name)+"' type='"+(parent.isEmpty()?"EventSource_Classifier":"Region_Classifier")+"'><name>"+
                name+"</name><enabled>false</enabled><num_events>"+n+"</num_events>"+(parent.isEmpty()?"":"<parent>"+parent+"</parent>")+"</gate>";
    }
    private Path xml(String gates) throws Exception {
        Path x=dir.resolve("test.xml");
        Files.writeString(x,"<bdfacs version='6'><experiment name='E'><specimen name='S'><tube name='T'><data_filename>x.fcs</data_filename><gates>"+
                gates+"</gates></tube></specimen></experiment></bdfacs>");
        return x;
    }
    private int counts(Path x) {
        return FacsDivaCli.run(new String[]{"--method","counts","--experiment",x.toString(),"--out",dir.resolve("out").toString()},System.out,System.err);
    }
    @Test void resolvesParentsRegardlessOfOrderAndRetainsDisabledCounts() throws Exception {
        Path x=xml(gate("B","All Events\\A",1)+gate("All Events","",8)+gate("A","All Events",2));
        assertEquals(0,counts(x));
        String s=Files.readString(dir.resolve("out/results/populations.tsv"));
        assertTrue(s.contains("All Events\\A\\B\tAll Events\\A\tRegion_Classifier\tfalse\t1\t50.0\t12.5"));
    }
    @Test void emptyParentsHaveMissingPercentages() throws Exception {
        assertEquals(0,counts(xml(gate("All Events","",0)+gate("A","All Events",0))));
        assertTrue(Files.readString(dir.resolve("out/results/populations.tsv")).contains("\t0\tNA\tNA"));
        assertTrue(Files.isRegularFile(dir.resolve("out/WARNINGS.md")));
    }
    @Test void rejectsConflictingHierarchyAndWithholdsResults() throws Exception {
        assertEquals(2,counts(xml(gate("All Events","",1)+gate("A","All Events",2))));
        assertFalse(Files.exists(dir.resolve("out/results")));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("inconsistent count"));
    }
}
