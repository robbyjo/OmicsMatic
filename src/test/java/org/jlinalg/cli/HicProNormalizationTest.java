package org.jlinalg.cli;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
class HicProNormalizationTest {
    @org.junit.jupiter.api.io.TempDir java.nio.file.Path temporary;
    static Map<String,Object> report(boolean converged){return HicProRequestTest.map("schema_version",1,"original_iced_version","0.5.10","converged",converged,"source_break_iteration",converged?22:null,"source_last_logged_iteration",converged?21:99,"source_last_logged_bias_change",converged?"0.14065495526866184":"3.8780754698415803e+30","max_iterations","100","epsilon","0.1","filter_low_count_fraction","0.02","filter_high_count_fraction","0","base",1,"remove_all_zeros_loci",true,"original_api_replay",true,"independent_native_ICE_refit",false);}
    @Test void nonconvergenceIsNotInferredAwayBySuccessfulSourceExit()throws Exception{assertFalse(HicProNormalization.validateReport(report(false),HicProDataTest.dnase()));assertTrue(HicProNormalization.validateReport(report(true),HicProDataTest.dnase()));}
    @Test void modelChangesEditionSubstitutionAndInconsistentBreakAreRefused()throws Exception{
        for(var entry:Map.of("epsilon","0.2","max_iterations","200","original_iced_version","latest","source_break_iteration",100).entrySet()){var r=report(true);r.put(entry.getKey(),entry.getValue());assertThrows(IOException.class,()->HicProNormalization.validateReport(r,HicProDataTest.dnase()));}var r=report(false);r.put("source_break_iteration",22);assertThrows(IOException.class,()->HicProNormalization.validateReport(r,HicProDataTest.dnase()));
    }
    @Test void workerIsPackagedAndCallsTheOriginalWholeApiWithoutSourcePatches()throws Exception{String script=NextflowFiles.utf8(HicProNormalization.worker());assertTrue(script.contains("iced.normalization.ICE_normalization("));assertTrue(script.contains("load_counts(source, base=1)"));assertTrue(script.contains("original_api_replay=True"));}
    @Test void completeSourceIterationLogMustSupportTheSavedConvergenceFlag()throws Exception{
        var r=report(true);r.put("source_break_iteration",1);r.put("source_last_logged_iteration",null);r.put("source_last_logged_bias_change",null);var log=temporary.resolve("stdout");java.nio.file.Files.writeString(log,"Matrix is triangular superior\nbreak at iteration 1\n");HicProNormalization.validateLog(log,r,HicProDataTest.dnase(),HicProDataTest.capacity(),()->{});java.nio.file.Files.writeString(log,"Matrix is triangular superior\n");assertThrows(IOException.class,()->HicProNormalization.validateLog(log,r,HicProDataTest.dnase(),HicProDataTest.capacity(),()->{}));
    }
    @Test void exhaustionRequiresEverySourceIterationWithoutTruncation()throws Exception{
        var settings=HicProRequestTest.science();settings.put("max_iterations",4);var science=HicProRequest.science(settings);var r=report(false);r.put("max_iterations","4");r.put("source_last_logged_iteration",3);r.put("source_last_logged_bias_change","nan");var log=temporary.resolve("stdout");java.nio.file.Files.writeString(log,"Matrix is triangular superior\nICE at iteration 1 4.0\nICE at iteration 2 2.0\nICE at iteration 3 nan\n");HicProNormalization.validateLog(log,r,science,HicProDataTest.capacity(),()->{});java.nio.file.Files.writeString(log,"Matrix is triangular superior\nICE at iteration 3 nan\n");assertThrows(IOException.class,()->HicProNormalization.validateLog(log,r,science,HicProDataTest.capacity(),()->{}));
    }
}
