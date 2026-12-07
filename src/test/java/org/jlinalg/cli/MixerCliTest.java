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

class MixerCliTest {
    @TempDir Path temp;
    private static final String MODEL = """
            {"analysis":"univariate","params":{"pi":0.02,"sig2_beta":0.04,"sig2_zero":1.1},
             "options":{"analysis":"fit1","num_snp":100,"num_tag":58,"sum_weights":50.5,"totalhet":24},
             "ci":{"pi":{"point_estimate":0.02},"h2":{"point_estimate":0.0192},"nc@p9":{"point_estimate":0.638},
                   "sig2_beta":{"point_estimate":0.04},"sig2_zero":{"point_estimate":1.1}},
             "optimize":[["diffevo-fast",{"success":false,"message":"iteration limit"}]],
             "inft_optimize":[["infinitesimal",{"success":true}]]}
            """;
    @Test void retainsSourcePointEstimatesAndFailedStageWarning() throws Exception {
        var model = Files.writeString(temp.resolve("model.json"),MODEL);
        var warnings = new ArrayList<String>();
        var evidence = new LinkedHashMap<String,Object>();
        Path table=temp.resolve("results.tsv");
        MixerOriginalResults.publish(model, table, "fit1", warnings, evidence);
        assertEquals(5,evidence.get("statistics"));
        assertTrue(Files.readString(table).contains("nc@p9\tpoint_estimate\t0.638"));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("iteration limit")));
        assertThrows(IOException.class, () -> MixerOriginalResults.checkLoadable(model,"bivariate"));
    }
    @Test void streamsNonfiniteDiagnosticValuesAndRequiresRequestedTestCurves() throws Exception {
        String base=MODEL.strip().replace("\"fit1\"","\"test1\"");
        Path file=Files.writeString(temp.resolve("test.json"),base);
        var warnings=new ArrayList<String>();
        Path table=temp.resolve("table.tsv");
        assertThrows(IOException.class,()->MixerOriginalResults.publish(file,table,"test1",warnings,new LinkedHashMap<>()));
        Files.writeString(file,base.substring(0,base.length()-1) + ",\"power\":{\"svec\":[0.1,0.3]},\"qqplot\":{\"data\":[1,NaN]},\"qqplot_bins\":[]}");
        warnings.clear();
        MixerOriginalResults.publish(file,table,"test1",warnings,new LinkedHashMap<>());
        assertTrue(warnings.stream().anyMatch(x->x.contains("1 non-finite diagnostic")));
    }
    @Test void invalidMixtureOrEmptyAnalysisCannotPublish() throws Exception {
        Path file=temp.resolve("failed.json");
        Path table=temp.resolve("results");
        for (String bad : List.of(MODEL.replace("\"pi\":0.02","\"pi\":1.6"),
                MODEL.replace("\"num_tag\":58","\"num_tag\":0"), MODEL.replace("\"sig2_beta\":0.04","\"sig2_beta\":NaN"),
                MODEL.replace("\"fit1\"","\"test1\""),MODEL.replace("\"h2\":","\"other\":"))) {
            Files.writeString(file,bad);
            assertThrows(IOException.class,()->MixerOriginalResults.publish(file,table,"fit1",new ArrayList<>(),new LinkedHashMap<>()));
            assertFalse(Files.exists(table));
        }
    }
    @Test void requiresBivariateParametersAndCorrectLoadableDimension() throws Exception {
        Path model=Files.writeString(temp.resolve("fit.json"),MODEL);
        Path bim=Files.writeString(temp.resolve("ref.1.bim"),"test\n");
        Path ld=Files.writeString(temp.resolve("ref.1.ld"),"test\n");
        Path trait=Files.writeString(temp.resolve("trait"),"SNP A1 A2 N Z\n");
        var opts=new LinkedHashMap<>(Map.of("trait1-file",trait.toString(),"trait2-file",trait.toString(),"chr2use","1",
                "bim-file",bim.toString().replace(".1.",".@."),"ld-file",ld.toString().replace(".1.",".@.")));
        assertThrows(IllegalArgumentException.class,()->MixerOriginalInputs.arguments("fit2",opts,new LinkedHashMap<>()));
        opts.put("trait1-params",model.toString());opts.put("trait2-params-file",model.toString());
        var args=MixerOriginalInputs.arguments("fit2",opts,new LinkedHashMap<>());
        assertTrue(args.contains("--trait1-params-file")); assertTrue(args.contains("--trait2-params-file"));
        opts.remove("trait1-params");opts.remove("trait2-params-file");opts.put("load-params",model.toString());
        assertThrows(IOException.class,()->MixerOriginalInputs.arguments("test2",opts,new LinkedHashMap<>()));
    }
    @Test void chromosomeOrderAndUnsupportedOptionsAreExplicit() throws Exception {
        assertEquals(List.of(5,1,2,3),MixerOriginalInputs.chromosomes("5,1-3"));
        for (String bad:List.of("1-3,2","3-1","X","1,")) assertThrows(IOException.class,()->MixerOriginalInputs.chromosomes(bad));
        assertThrows(IOException.class,()->MixerOriginalInputs.arguments("test1",Map.of("fit-sequence","diffevo"),new LinkedHashMap<>()));
        assertThrows(IOException.class,()->MixerOriginalInputs.arguments("fit1",Map.of("trait2-file","extra"),new LinkedHashMap<>()));
    }
    @Test void missingReferenceSkipsAndAnExistingResultsDirectoryIsPreserved() throws Exception {
        var buffer=new ByteArrayOutputStream();var out=new PrintStream(buffer);
        Path dest=temp.resolve("results");
        String[] args={"fit1","--trait1-file","absent-trait","--chr2use","1","--bim-file",temp.resolve("absent-bim").toString(),
                "--ld-file","absent-ld","--out",dest.toString()};
        assertEquals(3,MixerCli.run(args,out,out));
        String warning=Files.readString(dest.resolve("WARNINGS.md"));
        assertTrue(warning.contains("SKIP3"));assertTrue(buffer.toString().contains("absent-bim"));
        assertFalse(Files.exists(dest.resolve("original/model.json")));assertFalse(Files.exists(dest.resolve("results.tsv")));
        assertEquals(2,MixerCli.run(args,out,out));assertEquals(warning,Files.readString(dest.resolve("WARNINGS.md")));
    }
    @Test void helpContainsOriginalAndNativeCommands() {
        var b=new ByteArrayOutputStream();var out=new PrintStream(b);
        assertEquals(0,MixerCli.run(new String[]{"--help"},out,out));
        for (String op:List.of("fit1","fit2","test1","test2","architecture","combine","eligibility","overlap"))
            assertTrue(b.toString().contains("mixer "+op),op);
    }
}
