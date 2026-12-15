package org.jlinalg.cli;
import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ComplexHeatmapCellsTest {
    @TempDir Path root;
    static final String HEADER="cell_id\tphenotype\tpatient\tgroup\tarea\tneighbors\tm1\tm2\n";
    Map<String,Object> prepare(String rows,Map<String,String> extra,List<String> warnings) throws IOException {
        var opts=new HashMap<>(extra);
        opts.put("input",Files.writeString(root.resolve("cells.tsv"),rows).toString());
        var m=new HashMap<String,Object>();ComplexHeatmapCells.run(opts,root,m,warnings);return m;
    }
    @Test void usesEqualPhenotypeWeightsAndCountsContributingPatients() throws Exception {
        String data=HEADER+"a\tFirst\tp1\tDF\t2\t0\t0\t1\n"+
                "b\tFirst\tp1\tR\t4\t2\t2\t3\n"+"c\tSecond\tp2\tR\t5\t4\t5\t6\n";
        var m=prepare(data,Map.of(),new ArrayList<>());
        assertEquals(3,m.get("input_cells"));
        assertEquals("First\t1.0\t2.0",Files.readAllLines(root.resolve("means.tsv")).get(1));
        assertEquals("First\tFirst\t2\t1\t3.0\t1.0\t0.5\t0.5",Files.readAllLines(root.resolve("annotations.tsv")).get(1));
        assertEquals(-Math.sqrt(0.5),Double.parseDouble(Files.readAllLines(root.resolve("matrix.tsv")).get(1).split("\t")[1]),1e-14);
    }
    @Test void preservesMissingAndConstantMarkerOutcomes() throws Exception {
        var warnings=new ArrayList<String>();
        prepare(HEADER+"a\tFirst\tp1\tDF\tNA\t0\tNA\t2\n"+"b\tSecond\tp2\tR\t4\t1\t8\t2\n",Map.of(),warnings);
        assertFalse(warnings.isEmpty());assertEquals("First\tNA\tNA",Files.readAllLines(root.resolve("matrix.tsv")).get(1));
        assertEquals("Second\t8.0\t2.0",Files.readAllLines(root.resolve("means.tsv")).get(2));
    }
    @Test void countsLeftEndpointsAndPreservesSpecifiedFactorOrder() throws Exception {
        var edges=Files.writeString(root.resolve("edges.tsv"),"from\tto\na\tb\na\tb\na\ta\n");
        var order=Files.writeString(root.resolve("order.txt"),"Y\nX\n");
        var levels=Files.writeString(root.resolve("groups.txt"),"R\nDF\nOther\n");
        String data=HEADER.replace("\tneighbors","")+"a\tX\tp\tR\t1\t0\t0\nb\tY\tp\tDF\t1\t1\t1\n";
        prepare(data,Map.of("edges",edges.toString(),"phenotype-order",order.toString(),"group-order",levels.toString()),new ArrayList<>());
        var a=Files.readAllLines(root.resolve("annotations.tsv"));assertTrue(a.get(0).endsWith("R\tDF\tOther"));
        assertTrue(a.get(1).startsWith("Y\tY\t"));assertEquals("X\tX\t1\t1\t1.0\t3.0\t1.0\t0.0\t0.0",a.get(2));
    }
}
