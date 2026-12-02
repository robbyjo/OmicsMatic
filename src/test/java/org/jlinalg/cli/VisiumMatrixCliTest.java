/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class VisiumMatrixCliTest {
    @TempDir Path root;

    private List<String> setup() throws IOException {
        for (var e : Map.of("m","%%MatrixMarket matrix coordinate integer general\n3 3 4\n2 2 4\n1 1 4\n3 1 2\n1 2 9\n",
                "g","g1\tone\tGene Expression\ng2\ttwo\tGene Expression\ng3\tthree\tGene Expression\n","b","01\n02\n03\n",
                "p","02,0,1,1,14,30\n01,1,2,2,24,51\n03,1,0,0,30,60\n","s","{\"tissue_hires_scalef\":0.5,\"tissue_lowres_scalef\":0.1}",
                "probe","#probe_set_file_format=1.0\ngene_id,included,probe_id\ng1,false,p1\ng1,true,p2\ng2,false,p3\ng3,true,p4\n").entrySet())
            Files.writeString(root.resolve(e.getKey()),e.getValue());
        return new ArrayList<>(List.of("--matrix",root.resolve("m").toString(),"--features",root.resolve("g").toString(),"--barcodes",root.resolve("b").toString(),
                "--positions",root.resolve("p").toString(),"--scalefactors",root.resolve("s").toString(),"--out",root.resolve("out").toString()));
    }
    private int run(List<String> options,String... extra) {
        options.addAll(List.of(extra));
        try (var log=new PrintStream(new ByteArrayOutputStream())) {return VisiumMatrixCli.run(options.toArray(String[]::new),log,log);}
    }
    @Test void probeSelectionUsesAllIncludedProbesAndKeepsZeroSpots() throws Exception {
        assertEquals(0,run(setup(),"--input-state","raw","--assay","probe","--probe-set",root.resolve("probe").toString()));
        var path=root.resolve("out/results");
        assertTrue(Files.readString(path.resolve("spots.tsv")).contains("01\t1\t2\t2\t24.0\t51.0\t12.0\t25.5"));
        assertTrue(Files.readString(path.resolve("feature-summary.tsv")).contains("g1\tone\t4\t1\t1.0"));
        try (var r=VisiumInputs.reader(path.resolve("filtered_feature_bc_matrix/matrix.mtx.gz"))) {
            assertEquals(List.of("%%MatrixMarket matrix coordinate integer general","2 2 2","1 1 4","2 1 2"),r.lines().toList());
        }
    }
    @Test void duplicateCoordinateFailsWithoutPublishingPartialCounts() throws Exception {
        var args=setup();Files.writeString(root.resolve("m"),"%%MatrixMarket matrix coordinate integer general\n3 3 2\n1 2 1\n1 2 2\n");
        assertEquals(2,run(args,"--input-state","raw","--assay","polya"));
        assertFalse(Files.exists(root.resolve("out/results")));
        assertTrue(Files.readString(root.resolve("out/WARNINGS.md")).contains("Repeated matrix coordinate"));
    }
    @Test void rawProbeRequiresIndependentPanel() throws Exception {
        assertEquals(2,run(setup(),"--input-state","raw","--assay","probe"));
        assertTrue(Files.readString(root.resolve("out/WARNINGS.md")).contains("--probe-set"));
    }
    @Test void filteredInputRejectsOffTissueBarcodes() throws Exception {
        assertEquals(2,run(setup(),"--input-state","filtered","--assay","probe"));
        assertTrue(Files.readString(root.resolve("out/WARNINGS.md")).contains("off-tissue"));
    }
    @Test void coordinateHeadersCanBeReorderedAndQcCanYieldZeroColumns() throws Exception {
        var args=setup();
        Files.writeString(root.resolve("p"),"array_col,barcode,in_tissue,pxl_col_in_fullres,pxl_row_in_fullres,array_row\n1,01,1,20,10,2\n2,02,1,22,11,3\n2,03,1,33,12,4\n");
        assertEquals(0,run(args,"--input-state","filtered","--assay","polya","--min-counts","20"));
        assertTrue(Files.readString(root.resolve("out/WARNINGS.md")).contains("No spots passed"));
        try (var r=VisiumInputs.reader(root.resolve("out/results/filtered_feature_bc_matrix/matrix.mtx.gz"))) {
            assertEquals(List.of("%%MatrixMarket matrix coordinate integer general","3 0 0"),r.lines().toList());
        }
    }
}
