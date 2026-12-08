/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PopvOntologyTest {
    @TempDir Path dir;

    private Path ontology() throws IOException {
        Path p=dir.resolve("test.obo");
        Files.writeString(p,"format-version: 1.2\n" + term("CL:0","cell") + term("CL:1","A {source=unit} ! omitted comment","CL:0")
                + term("CL:2","B","CL:1") + term("CL:3","C","CL:1","CL:2") + term("CL:4","D","CL:0")
                + term("CL:5","E","CL:2") + term("CL:6","separate") + term("GO:0","other ontology"));
        return p;
    }

    private String term(String id,String name,String... parents){
        String s="\n[Term]\nid: "+id+"\nname: "+name+"\n";
        for(String p: parents) s+="is_a: "+p+" ! parent\n";
        return s;
    }

    @Test void shortestRootAndAllUniqueAncestorsInDiamond() throws Exception {
        var g=PopvOntology.read(ontology());
        assertEquals(2,g.depth("C"));
        assertEquals(Set.of("A","B","cell"),g.ancestors("C"));
        assertEquals(Set.of("A","B"),g.parents("C"));
        assertEquals(Set.of(),g.ancestors("cell"));
        assertFalse(g.contains("other ontology"));
        assertTrue(g.contains("A"));
        assertThrows(IOException.class,()->g.depth("separate"));
    }

    @Test void matchesReleaseLocalPrecedenceAndSignedFineDistances() throws Exception {
        Path t=dir.resolve("labels.tsv");
        Files.writeString(t,"cell_id\tpredicted\ttruth\nexact\tC\tC\nshared\tB\tC\nparent\tA\tB\nchild\tB\tA\nup\tcell\tE\ndown\tE\tcell\nfar\tD\tE\nunknown\tother\tother\n");
        var warnings=new ArrayList<String>();
        PopvOntology.run(Map.of("labels",t.toString(),"ontology",ontology().toString()),dir,new HashMap<>(),warnings);
        String rows=Files.readString(dir.resolve("relationships.tsv"));
        assertTrue(rows.contains("shared\tB\tC\t0\tsibling\t0\tOK"));
        assertTrue(rows.contains("parent\tA\tB\t0\tparent\t0\tOK"));
        assertTrue(rows.contains("child\tB\tA\t0\tchild\t0\tOK"));
        assertTrue(rows.contains("up\tcell\tE\t0\tno match\t2\tOK"));
        assertTrue(rows.contains("down\tE\tcell\t0\tno match\t-2\tOK"));
        assertTrue(rows.contains("far\tD\tE\t0\tno match\t4_sib\tOK"));
        assertTrue(rows.contains("unknown\tother\tother\t1\texact\t0\tEXACT_OUTSIDE_ONTOLOGY"));
        assertFalse(warnings.isEmpty());
    }

    @Test void reportRetainsUnknownAndDisconnectedTermsAndBoundaries() throws Exception {
        Path o=ontology(), t=dir.resolve("labels.tsv");
        Files.writeString(t,"cell_id\tpredicted\ttruth\nx\tB\tb\ny\tA\tseparate\nz\t\t\n");
        Map<String,String> opts=new HashMap<>(Map.of("labels",t.toString(),"ontology",o.toString()));
        assertThrows(IOException.class,()->PopvOntology.run(opts,dir,new HashMap<>(),new ArrayList<>()));
        opts.put("unknown","report");
        PopvOntology.run(opts,dir,new HashMap<>(),new ArrayList<>());
        String rows=Files.readString(dir.resolve("relationships.tsv"));
        assertTrue(rows.contains("x\tB\tb\t1\tNA\tNA\tUNKNOWN"));
        assertTrue(rows.contains("y\tA\tseparate\t0\tno match\tNA\tDISCONNECTED"));
        assertTrue(rows.contains("z\t\t\t0\tNA\tNA\tUNKNOWN"));
        Files.writeString(o,term("CL:a","a","CL:b")+term("CL:b","b","CL:a"));
        assertThrows(IOException.class,()->PopvOntology.read(o));
    }
}
