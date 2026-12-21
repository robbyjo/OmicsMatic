/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LineModelsCliTest {
    @TempDir Path tmp;
    private int sequence;
    private static final String TRAITS = "TRAIT\tX\tX_SE\tY\tY_SE\n";
    private static final String INPUT = TRAITS + "a\t0.13\t0.03\t0.21\t0.04\n"
            + "b\t0.15\t0.02\t0.25\t0.05\n";
    private static final String MODELS = "MODEL\tSCALE\tSLOPE\tCOR\tPRIOR\n"
            + "full\t0.2\t2\t0.999\t1\n"
            + "none\t0.1\t0.5\t0.975\t2\n";
    private static final String STUDY = "TRAIT\tFEMALE\tFEMALE_SE\tMALE\tMALE_SE\tREGION\n";
    private static final String X = "a\t0.013\t0.002\t0.021\t0.004\tX\n"
            + "b\t0.015\t0.003\t0.027\t0.005\tX\n";
    private static final String AUTO = "b\t0.18\t0.02\t0.25\t0.05\tautosome\n"
            + "a\t0.13\t0.03\t0.21\t0.04\tautosome\n";

    private String file(String data) throws IOException {
        Path p=tmp.resolve("input-"+ ++sequence +".tsv");
        if (data!=null) Files.writeString(p,data);
        return p.toString();
    }

    private static String invoke(int expected,String... args) {
        var bytes=new ByteArrayOutputStream();
        try (var stream=new PrintStream(bytes,true,StandardCharsets.UTF_8)) {
            int code=LineModelsCli.run(args,stream,stream);
            assertEquals(expected,code,()->List.of(args)+" "+bytes.toString(StandardCharsets.UTF_8));
        }
        return bytes.toString(StandardCharsets.UTF_8);
    }

    private void reject(int expected,String op,String input,String models,String... options) throws IOException {
        Path dest=tmp.resolve("result-"+ ++sequence);
        var args=new ArrayList<>(List.of(op,"--input",file(input),"--out",dest.toString()));
        if (op.equals("fit")) args.addAll(List.of("--models",file(models)));
        args.addAll(List.of(options));
        String log=invoke(expected,args.toArray(String[]::new));
        String marker=expected==3 ? "SKIP3" : "FAIL2";
        assertTrue(log.contains(marker),log);
        // Invalid switches can be rejected before the output transaction starts.
        if (expected==2 && !Files.exists(dest)) return;
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertFalse(Files.exists(dest.resolve("work")));
        try (var files=Files.list(dest)) {
            assertFalse(files.anyMatch(p->p.toString().endsWith(".tsv")),"Partial result table admitted");
        }
    }

    @Test void helpDescribesBothModes() {
        String text=invoke(0,"--help");
        for (String key:List.of("fit","r051","--input","--models","--scales","--training"))
            assertTrue(text.contains(key),text);
    }

    @Test void missingFilesSkipAnalysis() throws IOException {
        reject(3,"fit",null,MODELS);
        reject(3,"fit",INPUT,null);
        reject(3,"r051",null,null);
    }

    @Test void emptyInputTablesSkipAnalysis() throws IOException {
        reject(3,"fit",TRAITS,MODELS);
        reject(3,"fit",INPUT,MODELS.substring(0,MODELS.indexOf('\n')+1));
        reject(3,"r051",STUDY,null);
    }

    @Test void malformedHeaderAndNonfiniteEstimatesFail() throws IOException {
        reject(2,"fit",INPUT.replace("X_SE","SE"),MODELS);
        reject(2,"fit",INPUT.replace("0.25","NaN"),MODELS);
        reject(2,"fit",INPUT,MODELS.replace("SLOPE","ANGLE"));
    }

    @Test void standardErrorsMustBePositiveInBothDimensions() throws IOException {
        reject(2,"fit",INPUT.replace("0.03","0"),MODELS);
        reject(2,"fit",INPUT.replace("0.05","-0.05"),MODELS);
        reject(2,"r051",STUDY+X+AUTO.replace("0.04","0"),null);
    }

    @Test void repeatedTraitsAndRepeatedModelNamesFail() throws IOException {
        reject(2,"fit",INPUT.replace("b\t","a\t"),MODELS);
        reject(2,"fit",INPUT,MODELS.replace("none\t","full\t"));
    }

    @Test void observationErrorCorrelationExcludesBothEndpoints() throws IOException {
        for (String r:List.of("-1","1","1.01","NaN"))
            reject(2,"fit",INPUT,MODELS,"--error-correlation",r);
    }

    @Test void modelCorrelationsMustBeBetweenZeroAndOne() throws IOException {
        reject(2,"fit",INPUT,MODELS.replace("0.999","-0.01"));
        reject(2,"fit",INPUT,MODELS.replace("0.975","1.01"));
    }

    @Test void negativeAndAllZeroPriorsFail() throws IOException {
        reject(2,"fit",INPUT,MODELS.replace("\t1\n","\t-1\n"));
        reject(2,"fit",INPUT,MODELS.replace("\t1\n","\t0\n").replace("\t2\n","\t0\n"));
    }

    @Test void negativeFixedScaleAndZeroOptimizedScaleFail() throws IOException {
        reject(2,"fit",INPUT,MODELS.replace("0.2\t","-0.2\t"));
        for (String mode:List.of("shared","separate","two-stage"))
            reject(2,"fit",INPUT,MODELS.replace("0.2\t","0\t"),"--scales",mode);
    }

    @Test void invalidScaleModeOrIterationLimitFails() throws IOException {
        reject(2,"fit",INPUT,MODELS,"--scales","unknown");
        reject(2,"fit",INPUT,MODELS,"--scales","shared","--max-iterations","0");
    }

    @Test void missingStudyRegionFails() throws IOException {
        reject(2,"r051",STUDY+X,null);
        reject(2,"r051",STUDY+AUTO,null);
    }

    @Test void studyRequiresHeritabilityFractions() throws IOException {
        reject(2,"r051",STUDY+X.replace("0.013","1.3")+AUTO,null);
        reject(2,"r051",STUDY+X+AUTO.replace("0.21","-0.21"),null);
    }

    @Test void mismatchedStudyTraitsFailEvenWhenCountsAgree() throws IOException {
        reject(2,"r051",STUDY+X+AUTO.replace("b\t","c\t"),null);
    }

    @Test void repeatedTraitWithinOneRegionFails() throws IOException {
        reject(2,"r051",STUDY+X+AUTO+"a\t0.023\t0.002\t0.022\t0.004\tX\n",null);
    }

    @Test void unknownRegionOrTrainingOptionFails() throws IOException {
        reject(2,"r051",STUDY+X+AUTO.replace("autosome","unknown"),null);
        reject(2,"r051",STUDY+X+AUTO,null,"--training","unknown");
    }

    @Test void unknownSwitchIsNotIgnored() throws IOException {
        reject(2,"fit",INPUT,MODELS,"--unknown-flag","true");
    }
}
