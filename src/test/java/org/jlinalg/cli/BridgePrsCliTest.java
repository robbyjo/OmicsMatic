/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BridgePrsCliTest {
    @TempDir Path dir;

    @Test void orderedPopulationManifestsRetainRelativePathsAndValidation() throws Exception {
        Path config=manifest("EUR","AFR");
        var pops=BridgePrsInputs.populations(config);
        assertEquals(List.of("EUR","AFR"),pops.stream().map(BridgePrsInputs.Population::name).toList());
        assertNull(pops.get(0).validation());
        assertEquals(dir.resolve("valid.txt"),pops.get(1).validation());
        assertEquals(dir.resolve("discover prefix"),pops.get(0).summary());
    }
    @Test void malformedOrRepeatedPopulationFailsExplicitly() throws Exception {
        Path config=manifest("EUR","EUR");
        assertThrows(IOException.class,()->BridgePrsInputs.populations(config));
        Files.writeString(config,"population\tbfile\nEUR\tchr\n");
        assertThrows(IOException.class,()->BridgePrsInputs.populations(config));
        assertThrows(IOException.class,()->BridgePrsInputs.suffix(Map.of("summary-suffix","../file")));
        assertThrows(IOException.class,()->BridgePrsInputs.token("-bad","phenotype"));
    }
    @Test void completeModelAndValidationProduceOriginalProductCounts() throws Exception {
        var pops=BridgePrsInputs.populations(manifest("EUR","AFR"));
        products();var result=new LinkedHashMap<String,Object>();var warnings=new ArrayList<String>();
        BridgePrsResults.inspect(dir,pops,BridgePrsOriginal.release("0.1"),result,warnings);
        assertTrue(warnings.isEmpty());
        assertEquals(Map.of("variant_weights",2L,"validation_predictions",1L),result.get("products"));
    }
    @Test void datedNovemberComparisonChecksItsOriginalColumnLabels() throws Exception {
        var pops=BridgePrsInputs.populations(manifest("EUR","AFR"));products();
        Path scores=dir.resolve("original/AFR_weighted_combined_preds.dat");
        var november=BridgePrsOriginal.release("2023-11-13");
        assertThrows(IOException.class,()->BridgePrsResults.inspect(dir,pops,november,new LinkedHashMap<>(),new ArrayList<>()));
        Files.writeString(scores,Files.readString(scores).replace(BridgePrsOriginal.release("0.1").scoreHeader(),november.scoreHeader()));
        BridgePrsResults.inspect(dir,pops,november,new LinkedHashMap<>(),new ArrayList<>());
        assertThrows(IOException.class,()->BridgePrsOriginal.release("latest"));
    }
    @Test void zeroExitWithPriorRFailureDoesNotAdmitLaterOutputs() throws Exception {
        var pops=BridgePrsInputs.populations(manifest("EUR","AFR"));products();
        Files.writeString(dir.resolve("runtime.log"),"Earlier stage\nExecution halted\nContinuing\n");
        assertThrows(IOException.class,()->BridgePrsResults.inspect(dir,pops,BridgePrsOriginal.release("0.1"),new LinkedHashMap<>(),new ArrayList<>()));
    }
    @Test void incompleteModelAndInvalidWeightsFail() throws Exception {
        var pops=BridgePrsInputs.populations(manifest("EUR","AFR"));products();
        Path weights=dir.resolve("original/AFR_weighted_combined_snp_weights.dat");
        Files.writeString(weights,"snp effect.allele ref.allele effect\nrs3 T G NaN\n");
        assertThrows(IOException.class,()->BridgePrsResults.inspect(dir,pops,BridgePrsOriginal.release("0.1"),new LinkedHashMap<>(),new ArrayList<>()));
        Files.delete(weights);
        assertThrows(IOException.class,()->BridgePrsResults.inspect(dir,pops,BridgePrsOriginal.release("0.1"),new LinkedHashMap<>(),new ArrayList<>()));
    }
    @Test void absentBootstrapBoundsAreVisibleAndPreserved() throws Exception {
        var pops=BridgePrsInputs.populations(manifest("EUR","AFR"));products();
        Path summary=dir.resolve("original/AFR_weighted_combined_var_explained.txt");
        Files.writeString(summary,Files.readString(summary).replace("Weighted,1,.5,.2,.7", "Weighted,1,.5,NA,NA"));
        var warnings=new ArrayList<String>();
        BridgePrsResults.inspect(dir,pops,BridgePrsOriginal.release("0.1"),new LinkedHashMap<>(),warnings);
        assertEquals(2,warnings.size());assertTrue(Files.readString(summary).contains("NA,NA"));
    }
    @Test void missingPopulationInputsSkipWithRecoveryAndNoModel() throws Exception {
        var stream=new PrintStream(new ByteArrayOutputStream());
        assertEquals(3,BridgePrsCli.run(new String[]{"run","--out",dir.resolve("out").toString(),"--populations",
                dir.resolve("absent").toString(),"--phenotype","y"},stream,stream));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(dir.resolve("out/original")));
    }
    private Path manifest(String first,String second) throws IOException {
        Path path=dir.resolve("populations.tsv");
        Files.writeString(path,BridgePrsInputs.HEADER+"\n"+first+"\tdiscover prefix\tqc\tb\tld\tids\ttest\t\n"
                +second+"\ttarget\tqc\tb\tld\tids\ttarget.txt\tvalid.txt\n");
        return path;
    }
    private void products() throws IOException {
        Path d=Files.createDirectory(dir.resolve("original"));
        Files.writeString(dir.resolve("runtime.log"),"completed\n");
        for (String prefix:List.of("EUR_stage1","AFR_stage1","AFR_stage2")) {
            Files.writeString(d.resolve(prefix+"_best_model_params.dat"),"parameters\n");
            Files.writeString(d.resolve(prefix+"_best_pred_test.dat"),"IID,PRS\n1,0.4\n");
        }
        Files.writeString(d.resolve("AFR_weighted_combined_snp_weights.dat"),
                "snp effect.allele ref.allele effect\nrs1 A C 0.25\nrs2 T G -0.1\n");
        Files.writeString(d.resolve("AFR_weighted_combined_preds.dat"),
                "--- pheno prs.Stage1 prs.Stage2 prs.Stages1+2 prs.weighted\nid 1 .35 .45 .55 .5\n");
        Files.writeString(d.resolve("AFR_weighted_combined_var_explained.txt"),
                "---,Prob,Est,2.5%,97.5%,cv.dev,cv.dev.sd\nStage1,.2,.3,.1,.5,.6,.2\nStage2,.3,.4,.2,.6,.5,.1\n"
                        + "Stage1+2,.5,.6,.2,.8,.4,.1\nWeighted,1,.5,.2,.7,1,1\n");
    }
}
