package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.nio.file.*;
import java.util.*;
import java.io.IOException;
import static org.junit.jupiter.api.Assertions.*;

class HyprcolocCredibleSetTest {
    @TempDir Path work;
    List<String> sets(String table,String target) throws IOException {
        Path f=Files.writeString(work.resolve("input.tsv"),table);
        var warnings=new ArrayList<String>();
        HyprcolocCredibleSet.run(Map.of("scores",f.toString(),"threshold",target),work,new HashMap<>(),warnings);
        return warnings;
    }
    @Test void includesCrossingSnpAndKeepsStableTies() throws IOException {
        sets("iteration\tvariant\tprobability\n1\tz\t0.35\n1\ty\t0.35\n1\ta\t0.3\n","0.7");
        List<String> members=Files.readAllLines(work.resolve("credible-sets.tsv"));
        assertEquals(3,members.size());assertEquals("z",members.get(1).split("\t")[3]);assertEquals("y",members.get(2).split("\t")[3]);
    }
    @Test void distinguishesLociAndReportsInsufficientReleasedMass() throws IOException {
        var w=sets("snps\tColocalizedCluster\tFinemappingPr\tLocus\nrs1\t1\t0.96\tg\nrs1\t1\t0.51\th\n",".95");
        assertEquals(1,w.size());var groups=Files.readAllLines(work.resolve("clusters.tsv"));
        assertTrue(groups.get(1).endsWith("true"));assertTrue(groups.get(2).endsWith("0.51\t0.51\tfalse"));
    }
    @Test void rejectsDuplicateAndImpossibleMass() {
        String h="iteration\tvariant\tprobability\n1\tx\t0.6\n";
        assertTrue(assertThrows(IOException.class,()->sets(h+"1\tx\t0.3\n",".95")).getMessage().contains("Duplicate"));
        assertTrue(assertThrows(IOException.class,()->sets(h+"1\ty\t0.5\n",".95")).getMessage().contains("exceed"));
    }
}
