/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class WarpExomeCliTest {
    @TempDir Path dir;

    private WarpExomeSource source(String release, String entry) throws IOException {
        return new WarpExomeSource(Map.of("release", release, "entry", entry));
    }

    @Test void releasesIncludeOriginalRootLicenseImportsAndAllTaskEntries() throws Exception {
        for (String version : List.of("3.0.0", "3.0.4")) {
            for (String entry : List.of("exome","bam-to-gvcf","scatter","contamination-resources",
                    "check-contamination","haplotype-caller","merge-vcfs")) {
                var source = source(version,entry);
                var destination = dir.resolve(version).resolve(entry);
                assertTrue(Files.readString(source.unpack(destination)).contains("workflow "+source.workflow+" {"));
                assertTrue(Files.isRegularFile(destination.resolve("LICENSE")));
                assertTrue(Files.isRegularFile(destination.resolve("tasks/broad/BamProcessing.wdl")));
            }
        }
        assertThrows(IOException.class, () -> source("3.0.5","scatter"));
    }

    @Test void resolvesPathsOnlyForFileValuesAndRejectsMissingOrMisspelledFields() throws Exception {
        var source = source("3.0.4","merge-vcfs");
        Path file = Files.writeString(dir.resolve("a.vcf"),"VCF test data");
        var spec = JsonParser.parseString("""
                {"WarpTask.input_vcfs":["a.vcf","gs://bucket/b.vcf"],
                 "WarpTask.input_vcfs_indexes":[],"WarpTask.output_vcf_name":"a.vcf",
                 "WarpTask.preemptible_tries":0}
                """).getAsJsonObject();
        Path input = dir.resolve("inputs.json");
        WarpExomeData.write(input,spec);
        Map<String,String> hashes = new LinkedHashMap<>();
        var bound = WarpExomeData.inputs(source,input,hashes,new ArrayList<>());
        var paths = bound.getAsJsonArray("WarpTask.input_vcfs");
        assertEquals(file.toString(),paths.get(0).getAsString());
        assertEquals("gs://bucket/b.vcf",paths.get(1).getAsString());
        assertEquals("a.vcf",bound.get("WarpTask.output_vcf_name").getAsString());
        assertEquals(Map.of(file.toString(),FollowupSupport.hash(file)),hashes);
        spec.addProperty("WarpTask.output_typo",1);
        WarpExomeData.write(input,spec);
        assertThrows(IOException.class, () -> WarpExomeData.inputs(source,input,hashes,new ArrayList<>()));
        spec.remove("WarpTask.output_typo");
        spec.remove("WarpTask.input_vcfs_indexes");
        WarpExomeData.write(input,spec);
        assertThrows(IOException.class, () -> WarpExomeData.inputs(source,input,hashes,new ArrayList<>()));
    }

    @Test void stockD5327QualityMetricOverridesResolveThroughBothReleasedSubworkflows() throws Exception {
        String base = "ExomeGermlineSingleSample.AggregatedBamQC.";
        for (String version : List.of("3.0.0", "3.0.4")) {
            var root = source(version, "exome");
            for (String call : List.of("CollectReadgroupBamQualityMetrics", "CollectAggregationMetrics")) {
                assertEquals("Boolean",root.inputType((base+call+".collect_gc_bias_metrics").split("\\.")));
            }
            assertEquals("File?",root.inputType((base+"fingerprint_genotypes_file").split("\\.")));
        }
    }

    @Test void scatterFilesWithIdenticalNamesSurviveWorkDirectoryCleanup() throws Exception {
        var source = source("3.0.0","scatter");
        Path work = Files.createDirectory(dir.resolve("work"));
        for (String shard : List.of("0001","0002")) {
            Files.createDirectory(work.resolve(shard));
            Files.writeString(work.resolve(shard).resolve("scattered.interval_list"),shard);
        }
        var raw = JsonParser.parseString("""
                {"WarpTask.out":["0001/scattered.interval_list","0002/scattered.interval_list"],
                 "WarpTask.interval_count":2}
                """).getAsJsonObject();
        Path products = Files.createDirectory(dir.resolve("products"));
        var portable = WarpExomeData.outputs(source,work,products,raw,new ArrayList<>());
        var paths = portable.getAsJsonArray("WarpTask.out");
        assertEquals("0001",Files.readString(products.resolve(paths.get(0).getAsString())));
        assertEquals("0002",Files.readString(products.resolve(paths.get(1).getAsString())));
        raw.remove("WarpTask.interval_count");
        assertThrows(IOException.class, () -> WarpExomeData.outputs(source,work,products,raw,new ArrayList<>()));
    }

    @Test void unavailableEngineLeavesActionableSkipAndNoScientificProducts() throws Exception {
        var output = dir.resolve("attempt");
        var err = new ByteArrayOutputStream();
        int code = WarpExomeCli.run(new String[]{"validate-original","--release","3.0.4",
                "--womtool-jar",dir.resolve("missing.jar").toString(),"--out",output.toString()},
                System.out,new PrintStream(err));
        assertEquals(3,code);
        assertTrue(err.toString().contains("SKIP3"));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("--womtool-jar"));
        assertTrue(Files.isRegularFile(output.resolve("manifest.yaml")));
        assertFalse(Files.exists(output.resolve("outputs.json")));
        assertFalse(Files.exists(output.resolve("work")));
    }
}
