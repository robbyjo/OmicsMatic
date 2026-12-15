package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.io.IOException;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ComplexHeatmapCorrelationsTest {
    @TempDir Path root;
    static final String HEADER="dx\tassay\tID\testimate\tFDR\tcrossDis_cat\n";
    String row(String dx,String gene,String effect,String q,String shared) {
        return String.join("\t",dx,"A",gene,effect,q,shared)+"\n";
    }
    List<String> prepare(String data,Map<String,String> options) throws IOException {
        var opts=new HashMap<>(options);opts.put("assay","A");
        opts.put("input",Files.writeString(root.resolve("input.tsv"),data).toString());
        var warnings=new ArrayList<String>();
        ComplexHeatmapCorrelations.run(opts,root,new HashMap<>(),warnings);
        return warnings;
    }
    @Test void reranksCommonGenesAndRetainsCountDenominators() throws Exception {
        String data=HEADER+row("X","a","1",".001","non-shared")+row("X","b","1",".05","non-shared")
            +row("X","c","4",".08","non-shared")+row("X","d","-9",".01","shared")
            +row("Y","c","-2",".01","non-shared")+row("Y","b","3",".01","non-shared")
            +row("Y","a","3",".1","non-shared")+row("Y","d","-90",".001","shared");
        assertTrue(prepare(data,Map.of()).isEmpty());
        String[] first=Files.readAllLines(root.resolve("raw.tsv")).get(1).split("\t");
        assertEquals(-1,Double.parseDouble(first[2]),1e-13);
        assertEquals("X\t1\t2",Files.readAllLines(root.resolve("annotations.tsv")).get(1));
        assertTrue(Files.readAllLines(root.resolve("pairs.tsv")).get(2).startsWith("X\tY\t3\t3\t"));
    }
    @Test void zeroFillsUndefinedOnlyInDisplayMatrix() throws Exception {
        String data=HEADER+row("X","a","1",".01","non-shared")+row("X","b","2",".01","non-shared")
            +row("Y","a","9",".11","non-shared")+row("Y","b","8",".12","non-shared");
        assertFalse(prepare(data,Map.of("genes","both-significant")).isEmpty());
        assertTrue(Files.readAllLines(root.resolve("raw.tsv")).get(1).endsWith("\tNA"));
        assertTrue(Files.readAllLines(root.resolve("matrix.tsv")).get(1).endsWith("\t0.0"));
    }
    @Test void externalSharedGeneListOverridesRowLabels() throws Exception {
        Path list=Files.writeString(root.resolve("exclude.txt"),"a\n");
        String data=HEADER+row("X","a","0","1","non-shared")+row("X","b","1","1","shared")
            +row("X","c","2","1","shared")+row("Y","b","2","1","shared")+row("Y","c","4","1","shared");
        prepare(data,Map.of("shared-genes",list.toString()));
        assertTrue(Files.readAllLines(root.resolve("pairs.tsv")).get(2).startsWith("X\tY\t2\t2\t"));
    }
}
