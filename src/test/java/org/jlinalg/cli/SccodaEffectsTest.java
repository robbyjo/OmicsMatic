/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import static org.junit.jupiter.api.Assertions.*;

class SccodaEffectsTest {
    @TempDir Path dir;
    private static final String FULL="covariate\tcell_type\tintercept\tinclusion_probability\tmean_nonzero\tmean_sample_total\n";
    private static final String BASE="covariate\tcell_type\tintercept\tmean_sample_total\n";

    private Path input(String name,String data) throws IOException {
        return Files.writeString(dir.resolve(name),data);
    }

    @Test void strictExpectedFdrFloorAndFallback() {
        var exact=SccodaEffects.threshold(new double[]{0.75, 1.0},0.125);
        assertEquals(1.0,exact.applied());
        assertFalse(exact.fallback());
        var floor=SccodaEffects.threshold(new double[]{0.9501,0.9509},0.0492);
        assertEquals(0.9509,floor.candidate());
        assertEquals(0.950,floor.applied());
        assertEquals(0.0491,floor.estimatedFdr(),1e-15);
        assertTrue(SccodaEffects.threshold(new double[]{0,1},0).fallback());
        assertTrue(SccodaEffects.threshold(new double[]{0,0},0.05).fallback());
    }

    @Test void conditionalDrawMeansAndSignedCancellationAcrossCovariates() throws IOException {
        Path stats = input("stats.tsv",BASE+"x\tA\t0\t40\nx\tB\t0\t40\ny\tA\t0\t40\ny\tB\t0\t40\n");
        Path draws = input("draws.tsv","covariate\tcell_type\tdraw_0\tdraw_1\tdraw_2\tdraw_3\n"
                +"x\tA\t0.001\t-0.001\tnan\t0\nx\tB\t2\t-2\t2\t-2\ny\tA\t0\t0\t0\t0\ny\tB\t1\t1\t1\t1\n");
        var fit = SccodaEffects.calculate(stats,draws,0.05,"A");
        assertEquals(4,fit.draws());
        assertEquals(1,fit.nonfiniteDraws());
        assertEquals(List.of(0.,1.,0.,1.),fit.effects().stream().map(e -> e.input().inclusion()).toList());
        assertEquals(List.of(false,false,false,true),fit.effects().stream().map(SccodaEffects.Effect::credible).toList());
        var changed=fit.effects().get(3);
        assertEquals(20,changed.baseline());
        assertEquals(40*Math.E/(1+Math.E),changed.expected(),1e-13);
        assertEquals(Math.log(changed.expected()/20)/Math.log(2),changed.logFold(),1e-15);
        assertThrows(IOException.class,() -> SccodaEffects.calculate(stats,draws,0.05,"B"));
    }

    @Test void numpyCutoffCanSelectAdditionalRowsAfterTruncation() throws IOException {
        Path file=input("inputs.tsv",FULL+"c\tref\t0\t0\t0\t30\nc\ts1\t0\t0.9501\t1\t30\nc\ts2\t0\t0.9509\t-1\t30\n");
        var evaluated=SccodaEffects.calculate(file,null,0.0492,"ref");
        assertEquals(List.of(false,true,true),evaluated.effects().stream().map(SccodaEffects.Effect::credible).toList());
        assertEquals(30,evaluated.effects().stream().mapToDouble(SccodaEffects.Effect::expected).sum(),1e-13);
        var none = SccodaEffects.calculate(file,null,0.001,"ref");
        assertTrue(none.threshold().fallback());
        assertTrue(none.effects().stream().noneMatch(SccodaEffects.Effect::credible));
    }

    @Test void nonfiniteRowsFollowOriginalSeriesAndCredibilityRules() throws IOException {
        Path data=input("nan.tsv",FULL+"x\tone\tNaN\t1\tNaN\t20\nx\ttwo\t0\t1\t0\t20\n");
        var rows=SccodaEffects.calculate(data,null,0.0,null).effects();
        assertTrue(rows.get(0).credible());
        assertTrue(Double.isNaN(rows.get(0).expected()));
        assertEquals(20,rows.get(1).baseline()); assertEquals(20,rows.get(1).expected());
        assertEquals(0,rows.get(1).logFold());
        Path zero=input("zero.tsv",FULL+"x\ttype\t0\t0\t0\t0\n");
        var e=SccodaEffects.calculate(zero,null,0.05,null).effects().get(0);
        assertEquals(0.,e.expected());assertTrue(Double.isNaN(e.logFold()));
    }

    @Test void rejectsIncompleteProductAndWrongDrawAxis() throws IOException {
        Path incomplete=input("incomplete.tsv",FULL+"x\tA\t0\t1\t1\t10\nx\tB\t0\t0\t0\t10\ny\tA\t0\t1\t1\t10\n");
        assertThrows(IOException.class,() -> SccodaEffects.calculate(incomplete,null,0.05,null));
        Path data=input("one.tsv",FULL+"x\tA\t0\t1\t1\t10\n");
        Path reordered=input("reordered.tsv","covariate\tcell_type\tdraw_1\nx\tA\t1\n");
        assertThrows(IOException.class,() -> SccodaEffects.calculate(data,reordered,0.05,null));
        Path disagree=input("disagree.tsv","covariate\tcell_type\tdraw_0\nx\tA\t2\n");
        assertThrows(IOException.class,() -> SccodaEffects.calculate(data,disagree,0.05,null));
    }

    @Test void cliPublishesSummariesWarningsAndFailedOrSkippedManifests() throws IOException {
        Path data=input("table.tsv",FULL+"condition\tβ\t0\t0.25\t3\t10\n");
        try (var stream=new PrintStream(new ByteArrayOutputStream())) {
            for (var state:List.of("ok","skip","fail")) {
                Path output=dir.resolve(state);
                int code=SccodaEffectsCli.run(new String[]{"--statistics",state.equals("skip")?dir.resolve("absent").toString():data.toString(),
                        "--fdr",state.equals("fail")?"2":"0.01","--out",output.toString()},stream,stream);
                assertTrue(Files.exists(output.resolve("manifest.yaml"))); assertTrue(Files.exists(output.resolve("WARNINGS.md")));
                assertEquals(state.equals("ok")?0:state.equals("skip")?3:2,code);
                assertEquals(state.equals("ok"),Files.exists(output.resolve("results/effects.tsv")));
                if(code==0) {
                    assertTrue(Files.readString(output.resolve("results/effects.tsv")).contains("condition\tβ\t0.0\t0.25\t3.0\t0.0\tfalse"));
                    assertTrue(Files.readString(output.resolve("results/threshold.tsv")).contains("1.0\ttrue"));
                }
            }
        }
    }

    @Test void preservesDiagnosticallyRejectedFitsAndVerifiesTheirStatistics() throws Exception {
        Path stats = input("effect-statistics.tsv",FULL+"Condition\tReference\t0\t0\t0\t10\nCondition\tOther\t0\t1\t2\t10\n");
        Path fitReport = stats.resolveSibling("run.json");
        String message = "UNREPORTABLE FIT. No draws accepted. Rerun with adjusted step size and compare independent chains.";
        String sourceReport = "{\"inference_status\":\"unreportable\",\"warnings\":[\""+message+"\"],\"outputs_sha256\":{\"effect-statistics.tsv\":\""
                +FollowupSupport.hash(stats)+"\"}}";
        Files.writeString(fitReport,sourceReport);
        Path out = stats.resolveSibling("reported-failure");
        assertEquals(0,SccodaEffectsCli.run(new String[]{"--statistics",stats.toString(),"--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(message));
        assertTrue(Files.readString(out.resolve("results/effects.tsv")).contains("Other"));

        Files.writeString(stats,Files.readString(stats).replace("Other","Changed"));
        Path mismatch = stats.resolveSibling("mismatched-statistics");
        assertEquals(2,SccodaEffectsCli.run(new String[]{"--statistics",stats.toString(),"--out",mismatch.toString()},System.out,System.err));
        assertTrue(Files.readString(mismatch.resolve("WARNINGS.md")).contains("SHA-256 differs"));
        assertFalse(Files.exists(mismatch.resolve("results")));
    }

    @Test void recognizesStuckChainsFromEarlierFitReports() throws Exception {
        Path stats = input("effect-statistics.tsv",FULL+"Condition\tReference\t0\t0\t0\t10\nCondition\tOther\t0\t1\t2\t10\n");
        Path report = stats.resolveSibling("run.json");
        String ending = ",\"outputs_sha256\":{\"effect-statistics.tsv\":\""+FollowupSupport.hash(stats)+"\"}}";
        String[] sampling = {"{\"acceptance_rate\":0,\"retained_draws\":4,\"divergences\":0}",
                "{\"acceptance_rate\":0.5,\"retained_draws\":4,\"divergences\":4}",
                "{\"acceptance_rate\":0.8,\"retained_draws\":4,\"divergences\":0}"};
        for (int i=0; i<sampling.length; i++) {
            Files.writeString(report,"{\"sampling\":"+sampling[i]+ending);
            Path out = stats.resolveSibling("legacy-"+i);
            assertEquals(0,SccodaEffectsCli.run(new String[]{"--statistics",stats.toString(),"--out",out.toString()},System.out,System.err));
            assertEquals(i<2,Files.exists(out.resolve("WARNINGS.md")));
            if (i<2) assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("UNREPORTABLE FIT."));
        }
    }
}
