/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class OncoKbSelectSimTest {
    @TempDir Path dir;
    private Map<String,String> inputs() throws Exception {
        var o = new HashMap<String,String>();
        Map<String,String> data = Map.of(
            "genes","gene\nB\nA\nC\n",
            "catalogue","gene\tmut\nA\tV2\nOutside\tP5\n",
            "panels","SEQ_ASSAY_ID\tHugo_Symbol\nQ\tA\nQ\tB\nQ\tExtra\nR\tC\n",
            "samples","SAMPLE_ID\tCENTER\tSEQ_ASSAY_ID\nx0\tN\tQ\nx1\tN\tQ\nx2\tN\tQ\nx3\tN\tQ\nnone\tN\tQ\na\tZ\tR\n",
            "maf","Tumor_Sample_Barcode\tHugo_Symbol\tVariant_Classification\tHGVSp_Short\n"+
                "x0\tA\tSilent\tp.V2Q\nx1\tB\tSplice_Region\t\nx2\tA\tMissense_Mutation\tp.V2X\n"+
                "x2\tA\tMissense_Mutation\tp.V2Y\nx3\tOutside\tNovel_Class\tp.P5K\n"+
                "a\tC\tIn_Frame_Ins\t\noffRoster\tA\tMissense_Mutation\tp.V2Q\n");
        for (var e : data.entrySet()) {
            Path f=dir.resolve(e.getKey()+".tsv");Files.writeString(f,e.getValue());o.put(e.getKey(),f.toString());
        }
        return o;
    }
    @Test void reproducesDenominatorPositionMatchingSeparateConsequencesAndPanelOrders() throws Exception {
        var o=inputs();Path out=Files.createDirectory(dir.resolve("out"));
        var manifest = new HashMap<String,Object>();
        var warnings = new ArrayList<String>();
        OncoKbSelectSim.run(o,out,manifest,warnings);
        assertEquals(1L,manifest.get("maf_rows_without_metadata"));
        assertEquals(1,manifest.get("maf_samples_without_metadata"));
        assertEquals(1,warnings.size());
        assertEquals(List.of("sample\tB\tA","x2\t0\t1","x3\t0\t0","x0\t0\t0","x1\t0\t0"),
                Files.readAllLines(out.resolve("panel-001/missense.tsv")));
        assertEquals(List.of("sample\tB\tA","x2\t0\t0","x3\t0\t0","x0\t0\t0","x1\t1\t0"),
                Files.readAllLines(out.resolve("panel-001/truncating.tsv")));
        assertEquals(List.of("sample\tC","a\t1"),Files.readAllLines(out.resolve("panel-002/truncating.tsv")));
        assertEquals(List.of("sample\treason","none\tNO_MAF_ROW"),Files.readAllLines(out.resolve("excluded-samples.tsv")));
        assertTrue(Files.readAllLines(out.resolve("tmb.tsv")).contains("x2\t2\t0"));
    }
    @Test void checksMissingLookupAndConflictingAssignments() throws Exception {
        var o=inputs();Path out=Files.createDirectory(dir.resolve("out"));
        String lookup=o.remove("catalogue");
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->OncoKbSelectSim.run(o,out,new HashMap<>(),new ArrayList<>()));
        o.put("catalogue",lookup);
        Files.writeString(Path.of(o.get("samples")),"SAMPLE_ID\tCENTER\tSEQ_ASSAY_ID\na\tN\tQ\na\tZ\tR\n");
        assertThrows(java.io.IOException.class,()->OncoKbSelectSim.run(o,out,new HashMap<>(),new ArrayList<>()));
    }
    @Test void usesLiteralSubstringsIncludingNonstandardProteinTokens() {
        assertEquals("V600",OncoKbSelectSim.position("p.V600E"));
        assertEquals("V600",OncoKbSelectSim.position("p.V600K"));
        assertEquals("600",OncoKbSelectSim.position("AV600K"));
        assertEquals("V600*",OncoKbSelectSim.position("p.V600*"));
        assertEquals("",OncoKbSelectSim.position("NA"));
    }
}
