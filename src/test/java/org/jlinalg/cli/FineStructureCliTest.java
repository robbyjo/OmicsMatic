/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import com.google.gson.JsonParser;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class FineStructureCliTest {
    @TempDir Path dir;
    private static final List<String> LABELS = List.of("A","B");
    private static final String MATRIX = "Recipient A B\nA 0 2\nB 3 0\n";
    private static final String REGIONS = "Recipient num.regions A B\nA 8 0 1\nB 7 1 0\n";

    @Test void runtimeIsOptionalForHelpAndMissingRuntimePublishesRecoveryOnly() throws Exception {
        Path input = Files.writeString(dir.resolve("counts matrix.txt"),MATRIX);
        Path out = dir.resolve("result");
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(0,FineStructureCli.run(new String[]{"--help"},stream,stream));
            assertEquals(3,FineStructureCli.run(new String[]{"mcmc-original","--release","4.1.1",
                "--counts",input.toString(),"--runtime-dir",dir.resolve("absent").toString(),"--out",out.toString()},stream,stream));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Missing original executable"));
            assertEquals(3,JsonParser.parseString(Files.readString(out.resolve("analysis-status.json"))).getAsJsonObject().get("exit_code").getAsInt());
            assertFalse(Files.exists(out.resolve("mcmc.xml")));
            assertEquals(2,FineStructureCli.run(new String[]{"mcmc-original","--release","4.1.1","--counts",input.toString(),"--out",out.toString()},stream,stream));
        }
        assertEquals(MATRIX,Files.readString(input));
    }

    @Test void recordsCompleteInputPrefixesAndRejectsDuplicatedPainting() throws Exception {
        Path list = Files.writeString(dir.resolve("prefix list"),"chrom 1\n");
        for (String ext : FineStructureOriginal.MATRIX_SUFFIXES) Files.writeString(dir.resolve("chrom 1"+ext),MATRIX);
        var run = FineStructureOriginal.prepare("combine-original",Map.of("paintings",list.toString()));
        assertEquals(6,run.hashes().size());
        assertEquals(List.of("fs","combine","-o",dir.resolve("combined").toString(),dir.resolve("chrom 1").toString()),
            run.arguments(Path.of("fs"),dir));
        Files.writeString(list,"chrom 1\n./chrom 1\n");
        assertThrows(IOException.class,() -> FineStructureOriginal.prepare("combine-original",Map.of("paintings",list.toString())));
    }

    @Test void preservesLinkedEmArgsAndPaperMcmcScheduleWithoutShellEvaluation() throws Exception {
        Path input = Files.writeString(dir.resolve("human; data"),MATRIX);
        var paint = new HashMap<>(Map.of("release","4.1.1","phase",input.toString(),"ids",input.toString(),"recomb",
            input.toString(),"em-iterations","10","estimate-ne","true","estimate-mutation","true","seed","5","mutation","0"));
        FineStructureCli.validate("paint-original",paint);
        var args = FineStructureOriginal.prepare("paint-original",paint).arguments(Path.of("fs"),dir);
        assertEquals(List.of("fs","cp","-g",input.toString(),"-t",input.toString(),"-a","0","0","-r",input.toString(),
            "-M","0","-i","10","-S","5","-in","-iM","-o",dir.resolve("paint").toString()),args);
        paint.put("unlinked","true");
        assertThrows(IllegalArgumentException.class,() -> FineStructureCli.validate("paint-original",paint));
        var mcmc = Map.of("counts",input.toString(),"burnin","100000","iterations","2000000","thin","10000");
        assertEquals(List.of("fs","fs","-X","-Y","-x","100000","-y","2000000","-z","10000",
            input.toString(),dir.resolve("mcmc.xml").toString()),FineStructureOriginal.prepare("mcmc-original",mcmc).arguments(Path.of("fs"),dir));
    }

    @Test void interpretsRealVersionTokensAndRejectsAmbiguousRuntime() throws Exception {
        assertEquals("4.0.1",FineStructureOriginal.readVersion("fineSTRUCTURE 4.0.1\nfs build date unknown\n"));
        assertEquals("4.1.1",FineStructureOriginal.readVersion("fs version: 4.1.1\n"));
        assertThrows(IOException.class,() -> FineStructureOriginal.readVersion("built 2022-04-01\n"));
    }

    @Test void selectsStandaloneHistoricalExtractorsAndIndependentReleaseSemantics() throws Exception {
        Path counts = Files.writeString(dir.resolve("inputs"),MATRIX);
        Path state = Files.writeString(dir.resolve("state.xml"),trace());
        var opts = Map.of("counts",counts.toString(),"state",state.toString(),"release","0.0.2","extract","copying");
        FineStructureCli.validate("extract-original",opts);
        var cmd = FineStructureOriginal.prepare("extract-original",opts).arguments(Path.of("finestructure"),dir);
        assertEquals(List.of("finestructure","-X","-Y","-e","X2",counts.toString(),state.toString(),dir.resolve("X2.csv").toString()),cmd);
        var mcmc = Map.of("counts",counts.toString(),"release","0.0.2","iterations","4","thin","2");
        var args = FineStructureOriginal.prepare("mcmc-original",mcmc).arguments(Path.of("finestructure"),dir);
        assertEquals(List.of("finestructure","-m","oMCMC","-X","-Y","-y","4","-z","2",counts.toString(),dir.resolve("mcmc.xml").toString()),args);
        assertThrows(IllegalArgumentException.class,()->FineStructureCli.validate("paint-original",Map.of("release","0.0.2","phase","a","ids","b","recomb","c")));
        Files.writeString(dir.resolve("X2.csv"),"relXmat,0, 1\n0,0,0.8\n1,0.3,0\n");
        assertEquals(4L,FineStructureOutputs.validate("extract-original",dir,LABELS,opts,new ArrayList<>()).get("values"));
        Files.writeString(dir.resolve("X2.csv"),"relXmat,0\n0,0\n");
        assertThrows(IOException.class,()->FineStructureOutputs.validate("extract-original",dir,LABELS,opts,new ArrayList<>()));
    }

    @Test void standalonePainterUsesOriginalRostersUncompressedPathsAndBareEmNames() throws Exception {
        Path input = Files.writeString(dir.resolve("input"),MATRIX);
        Map<String,String> opts = new HashMap<>(Map.of("release","chromopainterv2","phase",input.toString(),
            "ids",input.toString(),"recomb",input.toString(),"populations",input.toString(),"recipient-first","2",
            "recipient-last","10","samples","0"));
        FineStructureCli.validate("paint-original",opts);
        assertEquals(List.of("ChromoPainterv2","-g",input.toString(),"-t",input.toString(),"-f",input.toString(),"2","10",
            "-r",input.toString(),"-s","0","-o","paint"),FineStructureOriginal.prepare("paint-original",opts)
                .arguments(Path.of("ChromoPainterv2"),dir));
        opts.put("seed","5");
        assertThrows(IllegalArgumentException.class,()->FineStructureCli.validate("paint-original",opts));
        opts.remove("seed");
        matrices("paint");
        Files.writeString(dir.resolve("paint.priorprobs.out"),MATRIX);
        Files.writeString(dir.resolve("paint.EMprobs.out"),"A\n0 -4 -4 15 0.01\nB\n0 -3 -5 15 0.01\n");
        Files.writeString(dir.resolve("paint.samples.out"),"EM_iter = 0, nsamples = 0\nHAP 1 A\nHAP 2 A\nHAP 1 B\nHAP 2 B\n");
        try (var gz = new java.util.zip.GZIPOutputStream(Files.newOutputStream(dir.resolve("paint.copyprobsperlocus.out.gz")))) {
            gz.finish();
        }
        assertEquals(4L,FineStructureOutputs.validate("paint-original",dir,List.of(),opts,new ArrayList<>()).get("recorded_haplotypes"));
        Files.writeString(dir.resolve("paint.samples.out"),"EM_iter = 0\nHAP 1 A\n");
        assertThrows(IOException.class,()->FineStructureOutputs.validate("paint-original",dir,List.of(),opts,new ArrayList<>()));
    }

    @Test void standaloneCombinerRejectsUnsupportedIdsAndChecksItsOwnIdentity() throws Exception {
        Path list = Files.writeString(dir.resolve("prefixes"),"chrom\n");
        for (String ext : FineStructureOriginal.MATRIX_SUFFIXES) Files.writeString(dir.resolve("chrom"+ext),MATRIX);
        var options = new HashMap<>(Map.of("release","chromocombine-0.0.4","paintings",list.toString()));
        FineStructureCli.validate("combine-original",options);
        assertEquals(List.of("chromocombine","-o",dir.resolve("combined").toString(),dir.resolve("chrom").toString()),
            FineStructureOriginal.prepare("combine-original",options).arguments(Path.of("chromocombine"),dir));
        options.put("ids",list.toString());
        assertThrows(IllegalArgumentException.class,()->FineStructureCli.validate("combine-original",options));
        String help = "Usage: chromocombine [OPTIONS] -o  Set the output file root";
        assertEquals("qualified-executable",FineStructureStandaloneRuntime.identity("chromocombine-0.0.4",dir.resolve("bin/chromocombine"),
            FineStructureStandaloneRuntime.COMBINE_BINARY,help,0).get("binding"));
        assertThrows(IOException.class,()->FineStructureStandaloneRuntime.identity("chromocombine-0.0.4",dir.resolve("bin/chromocombine"),
            "1234",help,0));
    }

    private static String iteration(int state) {
        return "<Iteration><Pop>(A)(B)</Pop><Posterior>-12.6</Posterior><K>2</K><Number>"+state+"</Number></Iteration>";
    }

    private static String trace() {
        return "<outputFile><header><runtype>MCMC</runtype><burnin>5</burnin><mcmclength>4</mcmclength><skip>2</skip></header>"
            + iteration(0)+iteration(2)+iteration(4)+"</outputFile>";
    }

    @Test void requiresFinitePosteriorCompleteMembershipAndOriginalSamplingSchedule() throws Exception {
        Path f = dir.resolve("mcmc.xml");
        Files.writeString(f,trace());
        assertEquals(3L,FineStructureOutputs.mcmc(f,LABELS,Map.of("thin","2")).get("saved_iterations"));
        for (String invalid : List.of(trace().replace("-12.6","1e999"),trace().replace("<K>2","<K>1"),
                trace().replace("(A)(B)","(A)(A)"),trace().replace("<Number>2","<Number>1"),
                trace().replace(iteration(2)+iteration(4),""))) {
            Files.writeString(f,invalid);
            assertThrows(IOException.class,() -> FineStructureOutputs.mcmc(f,LABELS,Map.of()));
        }
        Files.writeString(f,trace());
        assertThrows(IOException.class,() -> FineStructureOutputs.mcmc(f,LABELS,Map.of("burnin","7")));
    }

    @Test void validatesOriginalTreeAgainstBothMembershipAndItsNewickTips() throws Exception {
        String tree = "<outputFile><Iteration><Pop>(A,B)</Pop></Iteration><Tree>(B:1,A:2):0;</Tree></outputFile>";
        Path f = Files.writeString(dir.resolve("tree.xml"),tree);
        assertEquals(2,FineStructureOutputs.tree(f,LABELS).get("newick_tips"));
        Files.writeString(f,tree.replace("A:2","C:2"));
        assertThrows(IOException.class,() -> FineStructureOutputs.tree(f,LABELS));
        Files.writeString(f,"<!DOCTYPE outputFile SYSTEM \"file:///missing-test-sentinel\">" + tree);
        assertThrows(IOException.class,() -> FineStructureOutputs.tree(f,LABELS));
    }

    private void matrices(String prefix) throws IOException {
        for (String ext : FineStructureOriginal.MATRIX_SUFFIXES) {
            String text = ext.contains("region") ? REGIONS : MATRIX;
            if (ext.equals(".chunkcounts.out") && prefix.equals("combined")) text = "#Cfactor 0.55\n" + text;
            Files.writeString(dir.resolve(prefix+ext),text);
        }
    }

    @Test void combiningRequiresCompleteMatchingAxesAndUsableCalibration() throws Exception {
        matrices("combined");
        assertEquals(0.55,FineStructureOutputs.validate("combine-original",dir,List.of(),Map.of(),new ArrayList<>()).get("cfactor"));
        Files.writeString(dir.resolve("combined.regionchunkcounts.out"),REGIONS.replace("num.regions A B","num.regions B A"));
        assertThrows(IOException.class,() -> FineStructureOutputs.validate("combine-original",dir,List.of(),Map.of(),new ArrayList<>()));
        matrices("combined");
        Files.writeString(dir.resolve("combined.chunkcounts.out"),"#Cfactor NaN\n"+MATRIX);
        assertThrows(IOException.class,() -> FineStructureOutputs.validate("combine-original",dir,List.of(),Map.of(),new ArrayList<>()));
    }

    @Test void originalPaintingNeedsAnEmTrajectoryForEveryRecipient() throws Exception {
        matrices("paint");
        Files.writeString(dir.resolve("paint.prop.out"),MATRIX);
        try (var compressed = new java.util.zip.GZIPOutputStream(Files.newOutputStream(dir.resolve("paint.samples.out.gz")))) {
            compressed.write("EM_iter = 2\n".getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        Path em = dir.resolve("paint.EMprobs.out");
        String path = "0 -15 -14 20000 0.001\n1 -14 -13 19570 0.0008\n";
        Files.writeString(em,"EMPAR for A\n"+path+"EMPAR for B\n"+path);
        assertEquals(4L,FineStructureOutputs.validate("paint-original",dir,List.of(),Map.of("em-iterations","1"),new ArrayList<>()).get("em_records"));
        Files.writeString(em,"EMPAR for A\n"+path+"EMPAR for B\n");
        assertThrows(IOException.class,() -> FineStructureOutputs.validate("paint-original",dir,List.of(),Map.of("em-iterations","1"),new ArrayList<>()));
    }
}
