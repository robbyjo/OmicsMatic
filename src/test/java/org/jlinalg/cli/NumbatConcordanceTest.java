/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class NumbatConcordanceTest {
    @TempDir Path dir;
    private Path table(String name,String rows) throws IOException {
        return Files.writeString(dir.resolve(name), "CHROM\tseg_start\tseg_end\tcnv_state\n"+rows);
    }
    private String result(Path truth,Path calls,String gaps,String state) throws Exception {
        var o=Map.of("truth",truth.toString(),"calls",calls.toString(),"gaps",gaps,"state",state);
        NumbatConcordance.run(o,dir,new HashMap<>(),new ArrayList<>());
        return Files.readAllLines(dir.resolve("summary.tsv")).get(1);
    }
    @Test void reducesAndMasksInclusiveRangesWithChromosomeSpecificCoordinates() throws Exception {
        Path t=table("t","1\t1\t10\tdel\n1\t5\t20\tdel\n2\t5\t5\tneu\n");
        Path c=table("c","1\t10\t25\tamp\n2\t5\t5\tloh\n");
        Path gaps=Files.writeString(dir.resolve("g"),"CHROM\tstart\tend\n1\t12\t16\n");
        assertEquals("16\t12\t7\t21\t"+7d/12+"\t"+7d/16+"\t"+7d/21,result(t,c,gaps.toString(),"all"));
        assertEquals("20\t0\t0\t20\tNaN\t0.0\t0.0",result(t,c,"none","del"));
    }
    @Test void preservesUndefinedEmptyRangeRatiosAndRejectsReversedCoordinates() throws Exception {
        Path t=table("t","1\t4\t4\tneu\n"), c=table("c","1\t5\t5\tneu\n");
        assertEquals("0\t0\t0\t0\tNaN\tNaN\tNaN",result(t,c,"none","nonneutral"));
        Path bad=table("bad","1\t8\t6\tamp\n");
        assertThrows(IOException.class,()->result(t,bad,"none","all"));
    }
}
