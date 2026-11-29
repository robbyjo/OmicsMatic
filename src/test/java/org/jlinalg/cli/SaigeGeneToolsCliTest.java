package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SaigeGeneToolsCliTest {
    @TempDir Path temp;
    static Map<String,Object> recipe() {
        var root=new LinkedHashMap<String,Object>();root.put("version",1);root.put("operation","gene");
        root.put("model_bundle","absent-model");root.put("genotypes","absent-genotypes");root.put("genotype_coding","diploid-autosomal-plink-bed");
        root.put("assembly","controlled synthetic example");root.put("chromosome","1");root.put("allele_order","alt-first");
        root.put("cohort",Map.of("extra_genotyped_samples","allow-with-ledger"));
        root.put("qc",Map.of("min_maf",0,"min_mac",.5,"max_missing",.15,"imputation","best_guess","invalid_marker_policy","error","dosage_zero_cutoff",0,"dosage_zero_max_mac",10));
        root.put("method",Map.of("test","skato","spa_cutoff",2,"resampling_max_mac",4,"non_estimable","retain-with-ledger"));
        root.put("groups",Map.of("file","original.groups","annotation_masks",List.of("A;B","A","B"),"max_mafs",List.of(.001,.01,.5),"collapse_max_mac",10,"weights","beta-1-25","min_burden_mac",5,"unmatched_members","error"));
        var resources=new LinkedHashMap<String,Object>();
        for(var row:Map.of("threads",1,"variants_per_chunk",10000,"groups_per_chunk",200,"covariance_markers_per_chunk",100,"max_samples",10000,"max_variants",10000,"max_input_bytes",100000000,"max_genotype_cells",100000000,"max_model_cells",10000000,"max_result_bytes",10000000).entrySet())resources.put(row.getKey(),row.getValue());
        resources.put("max_groups",100);resources.put("max_variant_occurrences",10000);resources.put("max_group_genotype_cells",1000000);resources.put("max_audit_genotype_cells",100000000);
        root.put("resources",resources);return root;
    }
    private Path write(Map<String,Object> recipe) throws Exception {
        Path p=Files.createTempFile(temp,"recipe-",".json");Files.writeString(p,RegenieRuntime.json(recipe));return p;
    }
    private int run(String... args) {return SaigeGeneToolsCli.run(args,new PrintStream(new ByteArrayOutputStream()),new PrintStream(new ByteArrayOutputStream()));}
    @Test void typedGeneRecipePreservesActualQcAndNeutralStructuralPreparation() throws Exception {
        var spec=SaigeGeneInputs.read(write(recipe()));assertEquals(.5,spec.masks().minimumMac());assertEquals(.15,spec.masks().maximumMissing());
        assertEquals(0,spec.structural().minMac());assertEquals(1,spec.structural().maxMissing());assertFalse(spec.structural().fast());
        assertEquals(List.of("A;B","A","B"),spec.masks().annotations());assertFalse(spec.burden());assertEquals(200,spec.groupsPerChunk());
    }
    @Test void missingRuntimeSkipsWithProminentRecoveryAndNoResults() throws Exception {
        Path out=temp.resolve("missing-runtime");assertEquals(3,run("--recipe",write(recipe()).toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("ANALYSIS SKIPPED"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Required action"));
        assertTrue(Files.exists(out.resolve("partial/supplied-recipe.json")));assertFalse(Files.exists(out.resolve("results.json")));
    }
    @Test void invalidRecipeFailsAndRetainsExactCause() throws Exception {
        var recipe=recipe();recipe.put("script","arbitrary.R");Path out=temp.resolve("invalid");
        assertEquals(2,run("--recipe",write(recipe).toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("ANALYSIS FAILED"));assertFalse(Files.exists(out.resolve("results.json")));
    }
    @Test void unknownOperationsAndChromosomeAliasesRefused() throws Exception {
        for(String name:List.of("single","conditional","gene;system('x')")) {var r=recipe();r.put("operation",name);assertThrows(Exception.class,()->SaigeGeneInputs.read(write(r)));}
        var r=recipe();r.put("chromosome","chr1");assertThrows(Exception.class,()->SaigeGeneInputs.read(write(r)));
    }
    @Test void optionsFileSupportsLiteralUnicodeAndDoesNotAllowArbitraryCommands() throws Exception {
        Path recipe=write(recipe()),options=temp.resolve("options.json"),out=temp.resolve("測試 output");
        Files.writeString(options,RegenieRuntime.json(Map.of("recipe",recipe.toString(),"out",out.toString())));
        assertEquals(3,run("--options-file",options.toString()));assertTrue(Files.exists(out.resolve("WARNINGS.md")));
        Files.writeString(options,"{\"script\":\"arbitrary.R\"}");assertEquals(2,run("--options-file",options.toString()));
    }
    @Test void existingOutputIsNeverOverwritten() throws Exception {
        Path out=Files.createDirectory(temp.resolve("exists")),unique=out.resolve("unique.txt");Files.writeString(unique,"preserve exact bytes");
        assertEquals(2,run("--recipe",write(recipe()).toString(),"--out",out.toString()));assertEquals("preserve exact bytes",Files.readString(unique));
    }
    @Test void helpNamesScientificScopeAndDistinctExitCodes() {
        assertEquals(0,run("--help"));assertTrue(SaigeGeneToolsCli.help().contains("membership/count"));assertTrue(SaigeGeneToolsCli.help().contains("exit3 SKIP"));
    }
    @Test void nativeVerificationRefusesIncompleteEvidenceWithoutLaunchingR() throws Exception {
        Path saved=Files.createDirectory(temp.resolve("incomplete-evidence")),scratch=temp.resolve("native-check");
        Files.writeString(saved.resolve("supplied-recipe.json"),RegenieRuntime.json(recipe()));
        assertEquals(2,run("--verify",saved.toString(),"--scratch",scratch.toString()));
        assertTrue(Files.readString(scratch.resolve("FAILURE.json")).contains("FAIL2_NO_NATIVE_GENE_EVIDENCE_ADMISSION"));
        assertFalse(Files.exists(scratch.resolve("COMPLETED.json")));assertFalse(Files.exists(saved.resolve("gene.stdout")));
    }
    @Test void existingNativeScratchRemainsIntact() throws Exception {
        Path saved=Files.createDirectory(temp.resolve("saved")),scratch=Files.createDirectory(temp.resolve("existing-scratch"));
        Path unique=scratch.resolve("unique.txt");Files.writeString(unique,"preserve");
        assertEquals(2,run("--verify",saved.toString(),"--scratch",scratch.toString()));assertEquals("preserve",Files.readString(unique));
    }
    @Test void nativeVerificationDoesNotAcceptSourceExecutionFlags() throws Exception {
        assertEquals(2,run("--verify",temp.toString(),"--scratch",temp.resolve("scratch").toString(),"--home","arbitrary"));
        assertFalse(Files.exists(temp.resolve("scratch")));
    }
    @Test void globalCommandDispatchesTheTypedGeneHelp() {
        var bytes=new ByteArrayOutputStream();var error=new ByteArrayOutputStream();
        assertEquals(0,JLinAlgCli.run(new String[]{"saige-gene-tools","--help"},new PrintStream(bytes),new PrintStream(error)));
        assertTrue(bytes.toString(java.nio.charset.StandardCharsets.UTF_8).contains("Native verification needs no R/Linux"));
        assertEquals(0,error.size());
    }
}
