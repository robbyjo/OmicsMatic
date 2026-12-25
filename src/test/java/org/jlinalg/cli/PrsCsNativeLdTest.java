/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import io.jhdf.HdfFile;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.PrsCsMath;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PrsCsNativeLdTest {
    @TempDir Path root;

    private PrsCsInputs.Prepared prepare(Path folder, List<Integer> chromosomes,
                                         long cells, int blocks) throws Exception {
        var request=new PrsCsInputs.Request(folder.resolve("beta-se.txt"),folder.resolve("target.bim"),
                folder.resolve("ldblk_1kg_eur"),"1kg",chromosomes,"beta-se",20000,
                "exclude-with-warning","allow-upstream-with-warning","allow-complement-with-warning",
                "require-match",PrsCsMath.PValuePolicy.ERROR);
        var limits=new PrsCsInputs.Limits(100,1000,1048576,1048576,4096,cells,100,blocks,1048576,10000);
        return PrsCsInputs.prepare(request,limits,Files.createTempDirectory(root,"stage"));
    }

    @Test void pinnedTwoChromosomePanelMatchesEveryIndependentlySuppliedLdCellAfterOrientation() throws Exception {
        var panel=prepare(PrsCsInputsTest.fixture(root),List.of(1,22),136,6);
        List<?> expected;
        try (var stream=getClass().getResourceAsStream("/org/jlinalg/genetics/prscs-reference/independent-inputs.json")) {
            assertNotNull(stream);
            var data=(Map<?,?>)SimpleJson.parse(new String(stream.readAllBytes(),StandardCharsets.UTF_8));
            expected=(List<?>)data.get("blocks");
        }
        var diagnostics=new LinkedHashMap<String,Object>();
        int flipped=0;
        for (int chr:List.of(1,22)) {
            var matrices=PrsCsNativeLd.read(panel,chr,1e-6,diagnostics);
            int block=0;
            for (Object raw:expected) {
                var entry=(Map<?,?>)raw;
                if (((Number)entry.get("chromosome")).intValue()!=chr) continue;
                List<?> ids=(List<?>)entry.get("identifiers"), matrix=(List<?>)entry.get("matrix");
                var selected=new ArrayList<Integer>();
                for (int i=0; i<ids.size(); i++) if (panel.byId().containsKey(ids.get(i))) selected.add(i);
                if (selected.isEmpty()) continue;
                var ld=matrices.get(block++);
                assertEquals(selected.size(),ld.length);
                for (int i=0; i<ld.length; i++) for (int j=0; j<ld.length; j++) {
                    int a=selected.get(i), b=selected.get(j);
                    int sign=panel.byId().get(ids.get(a)).referenceSign()*panel.byId().get(ids.get(b)).referenceSign();
                    double value=((Number)((List<?>)matrix.get(a)).get(b)).doubleValue();
                    assertEquals(value*sign,ld[i][j],1e-14);
                    if (value!=0 && sign<0) flipped++;
                }
            }
            assertEquals(block,matrices.size());
        }
        assertTrue(flipped>0);
        assertEquals(6L,diagnostics.get("source_blocks"));
        assertEquals(28L,diagnostics.get("source_snp_entries"));
        assertEquals(136L,diagnostics.get("source_ld_cells"));
        assertEquals(74L,diagnostics.get("selected_ld_cells"));
    }

    @Test void sourceCellsAndBlockLimitsAccumulateEvenAcrossCallsAndFailuresPreservePriorCounts() throws Exception {
        var data=PrsCsInputsTest.fixture(root);
        for (var panel:List.of(prepare(data,List.of(1,22),135,6),prepare(data,List.of(1,22),136,5))) {
            var diagnostics=new LinkedHashMap<String,Object>();
            PrsCsNativeLd.read(panel,1,1e-6,diagnostics);
            var prior=Map.copyOf(diagnostics);
            assertThrows(IOException.class,()->PrsCsNativeLd.read(panel,22,1e-6,diagnostics));
            assertEquals(prior,diagnostics);
        }
    }

    private PrsCsInputs.Prepared custom(String[] names, double[][] ld) throws Exception {
        Path folder=Files.createTempDirectory(root,"example");
        Path ref=Files.createDirectory(folder.resolve("ldblk_1kg_eur"));
        Files.writeString(ref.resolve("snpinfo_1kg_hm3"),"CHR SNP BP A1 A2 MAF\n1 x 100 A C .4\n1 y 200 A C .3\n");
        Files.writeString(folder.resolve("beta-se.txt"),"SNP A1 A2 BETA SE\nx A C .3 .1\ny A C .2 .1\n");
        Files.writeString(folder.resolve("target.bim"),"1 x 0 100 C A\n1 y 0 200 A C\n");
        try (var file=HdfFile.write(ref.resolve("ldblk_1kg_chr1.hdf5"))) {
            var skipped=file.putGroup("blk_1");
            skipped.putDataset("snplist",new String[]{"unused"});
            skipped.putDataset("ldblk",new double[][]{{1}});
            var block=file.putGroup("blk_2");
            block.putDataset("snplist",names);
            block.putDataset("ldblk",ld);
        }
        return prepare(folder,List.of(1),100,2);
    }

    @Test void skipsUnselectedBlocksAndDoesNotProjectOrSymmetrize() throws Exception {
        var panel=custom(new String[]{"x","y"},new double[][]{{1,.2},{.200001,1}});
        var stats=new LinkedHashMap<String,Object>();
        var ld=PrsCsNativeLd.read(panel,1,.00001,stats);
        assertEquals(2L,stats.get("source_blocks"));
        assertEquals(1L,stats.get("selected_blocks"));
        assertEquals(1,ld.size());
        assertEquals(-.2,ld.get(0)[0][1]);
        assertEquals(-.200001,ld.get(0)[1][0]);
        assertThrows(IOException.class,()->PrsCsNativeLd.read(panel,1,0,new HashMap<>()));
        Files.writeString(panel.sources().get("reference_chr_1"),"changed");
        assertThrows(IOException.class,()->PrsCsNativeLd.read(panel,1,.00001,new HashMap<>()));
    }

    @Test void refusesDuplicatesWrongOrderIncompleteSelectionAndInvalidCorrelations() throws Exception {
        for (String[] ids:List.of(new String[]{"x","x"},new String[]{"y","x"},new String[]{"x","z"},
                new String[]{"unused","x"},new String[]{"x"})) {
            var panel=custom(ids,new double[][]{{1,.1},{.1,1}});
            assertThrows(IOException.class,()->PrsCsNativeLd.read(panel,1,1e-6,new HashMap<>()));
        }
        for (double[][] bad:List.of(new double[][]{{1,1.1},{1.1,1}},new double[][]{{1,0},{.1,1}},
                new double[][]{{1,Double.NaN},{Double.NaN,1}},new double[][]{{1,.1},{.1,.99}},
                new double[][]{{1},{1}})) {
            var panel=custom(new String[]{"x","y"},bad);
            assertThrows(IOException.class,()->PrsCsNativeLd.read(panel,1,1e-6,new HashMap<>()));
        }
    }
}
