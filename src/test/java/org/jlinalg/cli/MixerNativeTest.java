/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import com.google.gson.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MixerNativeTest {
    @TempDir Path dir;
    private static final String UNI="""
            {"analysis":"univariate","params":{"pi":0.1,"sig2_beta":0.002,"sig2_zero":1.1},
             "options":{"num_snp":1000,"totalhet":200,"trait1_file":"d.sumstats.gz"},
             "ci":{"pi":{"point_estimate":0.1},"nc":{"point_estimate":100}},
             "inft_optimize":[["inf",{"AIC":14,"BIC":17}]],"optimize":[["fit",{"AIC":10,"BIC":15}]]}
            """;
    private static final String BI="""
            {"analysis":"bivariate","params":{"pi":[0.2,0.1,0.1],"sig2_beta":[0.01,0.02],
             "sig2_zero":[1.0,1.01],"rho_beta":-0.5,"rho_zero":0.12},
             "options":{"num_snp":1000,"totalhet":200,"sum_weights":100},
             "ci":{"rho_beta":{"point_estimate":-0.5},"pi12":{"point_estimate":0.1}},
             "optimize":[["brute1",{"grid":[-2,0,2],"Jout":[22,19,25]}],["brent1",{"fun":18}]]}
            """;
    private String write(String name,String data) throws IOException {return Files.writeString(dir.resolve(name),data).toString();}
    private int run(String op,String destination,String... opts) {
        var args=new ArrayList<>(List.of(op,"--out",dir.resolve(destination).toString()));
        args.addAll(List.of(opts));
        try (var quiet=new PrintStream(OutputStream.nullOutputStream())) {
            return MixerNative.run(args.toArray(String[]::new),quiet,quiet);
        }
    }
    private static JsonObject json(String text){return JsonParser.parseString(text).getAsJsonObject();}

    @Test void derivesCountsHeritabilityAndSignedOverlapFromTheOriginalParameterization() {
        var uni=MixerArchitecture.derive(json(UNI));
        assertEquals(100,uni.get("nc"));assertEquals(31.9,uni.get("nc@p9"),1e-13);assertEquals(.04,uni.get("h2"),1e-14);
        var bi=MixerArchitecture.derive(json(BI));
        assertEquals(38,bi.size());
        assertEquals(.4,bi.get("dice"),1e-15);
        assertEquals(-.5*.1/Math.sqrt(.3*.2),bi.get("rg"),1e-15);
        assertEquals(1.0/3,bi.get("fraction_concordant_within_shared"),1e-15);
        assertEquals(95.7,bi.get("nc1u@p9"),1e-13);assertEquals(.8,bi.get("h2_T2"),1e-14);
        assertThrows(IllegalArgumentException.class,()->MixerArchitecture.derive(json(BI.replace("[0.2,0.1,0.1]","[0.8,0.4,0.1]"))));
    }

    @Test void combinesReplicatePointEstimatesUsingPopulationDeviationAndFlagsMissingInputs() throws Exception {
        write("a.json",UNI);write("b.json",UNI.replace("\"point_estimate\":0.1","\"point_estimate\":0.3"));
        assertEquals(0,run("combine","out","--inputs",write("manifest","a.json\nmissing.json\nb.json\n")));
        var data=MixerCombine.read(dir.resolve("out/combined.json"));
        var stats=data.getAsJsonObject("ci").getAsJsonObject("pi");
        assertEquals(.2,stats.get("mean").getAsDouble(),1e-15);
        assertEquals(.1,stats.get("std").getAsDouble(),1e-15);
        assertEquals(4,data.getAsJsonObject("modelselection").get("mixture_vs_inft_AIC").getAsDouble());
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("missing.json"));
    }

    @Test void combinesLikelihoodBoundsAndRetainsNullFitStatisticsForTestStage() throws Exception {
        write("bi.json",BI);
        assertEquals(0,run("combine","b","--inputs",write("cases","bi.json\n")));
        var data=MixerCombine.read(dir.resolve("b/combined.json"));
        var sel=data.getAsJsonObject("modelselection");
        assertEquals(6,sel.get("best_vs_min_AIC").getAsDouble());
        assertEquals(14-Math.log(100),sel.get("best_vs_max_BIC").getAsDouble(),1e-14);
        var grid=data.getAsJsonArray("likelihood").get(0).getAsJsonArray().get(0).getAsJsonArray();
        assertEquals(.319*1000*(.05+.5*(.2-.05)),grid.get(1).getAsDouble(),1e-12);
        var test=json(BI);test.remove("optimize");write("test.json",test.toString());
        assertEquals(0,run("combine","test","--inputs",write("cases","test.json\n")));
        var actual=MixerCombine.read(dir.resolve("test/combined.json"));
        assertTrue(actual.getAsJsonObject("modelselection").get("best_vs_max_AIC").isJsonNull());
        assertFalse(actual.has("likelihood"));
    }

    @Test void replicateCurvesPreserveShapeAndOriginalPowerCurves() {
        var a=json(UNI);a.add("power",json("{\"nvec\":[1,2],\"svec\":[0.1,0.2]}"));
        var b=a.deepCopy();b.getAsJsonObject("power").add("svec",JsonParser.parseString("[0.3,0.4]"));
        var out=new JsonObject();MixerCurves.combine(List.of(a,b),true,out);
        assertEquals(2,out.getAsJsonArray("power_ci").size());
        assertEquals(.2,out.getAsJsonObject("power").getAsJsonArray("svec").get(0).getAsDouble(),1e-15);
        b.getAsJsonObject("power").add("svec",new JsonArray());
        assertThrows(IllegalArgumentException.class,()->MixerCurves.combine(List.of(a,b),true,new JsonObject()));
    }

    @Test void publishedRoundedProductsExplicitExceptionsAndStrictCutoffAreDistinct() throws Exception {
        String table="trait\tn_eff\th2\treported_product\toverride_reason\nAN\t46300\t0.26\t11800\tAuthor exception\nT\t120000\t0.1\t\t\n";
        assertEquals(0,run("eligibility","eligible","--input",write("traits",table)));
        var rows=Files.readAllLines(dir.resolve("eligible/eligibility.tsv"));
        assertTrue(rows.get(1).endsWith("12038.0\t11800\t11800.0\t12000.0\tfalse\ttrue\tAuthor exception"));
        assertTrue(rows.get(2).endsWith("false\tfalse\t"));
        assertTrue(Files.readString(dir.resolve("eligible/WARNINGS.md")).contains("published product"));
    }

    @Test void symmetricPairsUndefinedMarginsAndDiagnosticStatuses() throws Exception {
        String h="trait1\ttrait2\tunique1\tunique2\tshared\trho_beta\n";
        assertEquals(0,run("overlap","deg","--input",write("pairs",h+"A\tB\t0\t1\t0\t1\n")));
        assertTrue(Files.readString(dir.resolve("deg/overlap.tsv")).contains("NaN"));
        assertEquals(2,run("overlap","bad","--input",write("pairs",h+"A\tB\t2\t1\t0\t0\nB\tA\t1\t2\t0\t0\n")));
        assertFalse(Files.exists(dir.resolve("bad/overlap.tsv")));
        assertEquals(3,run("architecture","missing","--input",dir.resolve("absent.json").toString()));
    }
}
