/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.tribble.index.IndexFactory;
import htsjdk.tribble.index.tabix.TabixFormat;
import htsjdk.variant.vcf.VCFCodec;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Impute5OriginalTest {
    @TempDir Path temp;
    private static final String SCHEMA = """
            ##fileformat=VCFv4.2
            ##contig=<ID=22,length=10000>
            ##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased call">
            ##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">
            ##FORMAT=<ID=AP,Number=2,Type=Float,Description="Haplotype ALT probabilities">
            ##FORMAT=<ID=GP,Number=G,Type=Float,Description="Genotype probabilities">
            """;

    private Path vcf(String name, String sample, String rows) throws Exception {
        Path file = temp.resolve(name + ".vcf.gz");
        try (var stream = new BlockCompressedOutputStream(file.toFile())) {
            stream.write((SCHEMA + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                    + sample + "\n" + rows).getBytes(StandardCharsets.UTF_8));
        }
        var index = IndexFactory.createTabixIndex(file, new VCFCodec(), TabixFormat.VCF, null);
        index.writeBasedOnFeaturePath(file);
        return file;
    }
    private static String typed(int pos, String allele, String gt) {
        return "22\t" + pos + "\t.\tA\t" + allele + "\t.\tPASS\t.\tGT\t" + gt + "\n";
    }
    private static String output(int pos, String allele, String ap, String gp) {
        return "22\t" + pos + "\t.\tA\t" + allele + "\t.\tPASS\t.\tGT:DS:AP:GP\t0|1:1:" + ap + ":" + gp + "\n";
    }
    private Map<String,String> options() throws Exception {
        var opts = new LinkedHashMap<String,String>();
        opts.put("target", vcf("target", "T", typed(80, "G", "0|1")).toString());
        opts.put("reference", vcf("panel", "R", typed(80,"G","0|1") + typed(120,"C","1|0")).toString());
        opts.put("region","22:100-140");
        opts.put("buffer-region","22:50-150");
        opts.put("threads","2");
        opts.put("map",Files.writeString(temp.resolve("map.txt"),"22 . 0 1\n22 . 1 10000\n").toString());
        opts.put("out-ap-field","true");
        opts.put("out-gp-field","true");
        return opts;
    }

    // Stand-in exercises process transport only. All scientific values are explicitly constructed.
    public static class Standin {
        public static void main(String[] args) throws Exception {
            if (args.length <= 3) { System.out.println("Version: IMPUTE5 v" + args[1] + " / command fixture"); return; }
            var actual = Arrays.asList(args).subList(2,args.length);
            if (!actual.containsAll(List.of("--g","--h","--o","--r","--m","--out-gp-field","--threads")))
                throw new IllegalArgumentException("Missing common source flags");
            if (args[1].equals("1.1.5")) {
                if (!actual.get(actual.indexOf("--h")+1).endsWith(".vcf.gz")
                        || !actual.get(actual.indexOf("--g")+1).endsWith(".vcf.gz")
                        || !actual.get(actual.indexOf("--r")+1).equals("22")
                        || !actual.get(actual.indexOf("--threads")+1).equals("25") || !actual.contains("--l")
                        || actual.contains("--out-ap-field") || actual.contains("--buffer-region"))
                    throw new IllegalArgumentException("Unexpected R037 command shape");
                Files.writeString(Path.of(actual.get(actual.indexOf("--l")+1)), "Fixture of the 1.1.5 log destination");
            } else if (!actual.containsAll(List.of("--out-ap-field","--buffer-region","22:50-150","22:100-140","2"))) {
                throw new IllegalArgumentException("Unexpected chunk flags");
            }
            Path out = Path.of(actual.get(actual.indexOf("--o")+1));
            Files.copy(Path.of(args[0]), out);
            Files.copy(Path.of(args[0]+".tbi"), Path.of(out+".tbi"));
            System.out.println("Warning: artificial transport fixture");
        }
    }
    private List<String> launcher(Path emitted, String version) throws Exception {
        Path classes = Path.of(Standin.class.getProtectionDomain().getCodeSource().getLocation().toURI());
        return List.of(Path.of(System.getProperty("java.home"), "bin", "java").toString(), "-cp",
                classes.toString(), Standin.class.getName(), emitted.toString(), version);
    }
    @Test void verifiesCoreBufferTargetAndReferenceAndPreservesOriginalBytes() throws Exception {
        var opts = options();
        Path emitted = vcf("mock", "T", output(120, "C", "0.1,0.9", "0.09,0.82,0.09"));
        var manifest = new LinkedHashMap<String,Object>();
        var warnings = new ArrayList<String>();
        Path dir = Files.createDirectory(temp.resolve("run"));
        Impute5Original.execute(opts, dir, manifest, warnings, launcher(emitted, "1.2.1"));
        assertEquals(-1, Files.mismatch(emitted, dir.resolve("imputed.vcf.gz")));
        assertEquals(1L, manifest.get("defined_AP_cells"));
        assertEquals(1L, manifest.get("shared_buffer_markers_exact_alleles"));
        assertEquals(1L, manifest.get("variants"));
        assertEquals("verified by indexed region retrieval", manifest.get("original_output_index"));
        assertFalse(warnings.isEmpty());
        assertFalse(Files.exists(dir.resolve("validation")));
    }
    @Test void retainedLegacyIndexAndTrueReleaseAreDistinct() throws Exception {
        var opts = options();
        Path panel = Files.writeString(temp.resolve("fixture.imp5"),"opaque fixture");
        opts.put("reference",panel.toString());
        opts.put("expected-version","1.1.4");
        Path emitted = vcf("mock","T",output(120,"C","0.2,0.8","0.16,0.68,0.16"));
        var launcher = launcher(emitted,"1.1.4");
        var dir = Files.createDirectory(temp.resolve("missing-index"));
        assertThrows(VariantScoreAnalysis.Unavailable.class,() ->
                Impute5Original.execute(opts,dir,new LinkedHashMap<>(),new ArrayList<>(),launcher));
        Files.writeString(Path.of(panel+".idx"),"opaque original index fixture");
        var manifest = new LinkedHashMap<String,Object>();
        Impute5Original.execute(opts, Files.createDirectory(temp.resolve("legacy")),manifest,new ArrayList<>(),launcher);
        assertTrue(manifest.get("reference_allele_validation").toString().contains("Opaque IMP5"));
        assertEquals("1.1.4",manifest.get("impute5_version"));
        opts.put("expected-version","1.2.1");
        assertThrows(VariantScoreAnalysis.Unavailable.class,() -> Impute5Original.execute(opts,
                Files.createDirectory(temp.resolve("wrongversion")),new LinkedHashMap<>(),new ArrayList<>(),launcher));
        assertThrows(VariantScoreAnalysis.Unavailable.class,() -> Impute5Original.execute(opts,
                Files.createDirectory(temp.resolve("prerelease")),new LinkedHashMap<>(),new ArrayList<>(),launcher(emitted,"1.2.1-rc1")));
    }

    @Test void r037WholeContigVcfGpFlagsMatchRecorded115Workflow() throws Exception {
        // TPMI-Taiwan/tpmi 4095899922ba9a49e1bf6727b55b6558a6ebac51, 2.2-Imputation/Imputation.sh.
        var opts = options();
        opts.put("region", "22");
        opts.remove("buffer-region");
        opts.remove("out-ap-field");
        opts.put("expected-version","1.1.5");
        opts.put("threads","25");
        Path emitted = vcf("imputed-r037", "T", "22\t120\t.\tA\tC\t.\tPASS\t.\tGT:DS:GP\t0|1:1:0.1,0.8,0.1\n");
        Path dir = Files.createDirectory(temp.resolve("r037"));
        var manifest = new LinkedHashMap<String,Object>();
        Impute5Original.execute(opts,dir,manifest,new ArrayList<>(),launcher(emitted,"1.1.5"));
        assertEquals("1.1.5",manifest.get("impute5_version"));
        assertEquals(1L,manifest.get("defined_GP_cells"));
        assertEquals(0L,manifest.get("defined_AP_cells"));
        assertTrue(Files.isRegularFile(dir.resolve("impute5.log")));
        assertEquals(-1,Files.mismatch(emitted,dir.resolve("imputed.vcf.gz")));
    }

    @Test void rejectsUnphasedAndIncompatibleRegionAndReferenceAlleles() throws Exception {
        var opts = options();
        Path emitted = vcf("mock","T",output(120,"G","0.2,0.8","0.16,0.68,0.16"));
        var launcher = launcher(emitted,"1.2.1");
        assertTrue(assertThrows(java.io.IOException.class,() -> Impute5Original.execute(opts,
                Files.createDirectory(temp.resolve("wrongallele")),new LinkedHashMap<>(),new ArrayList<>(),launcher))
                .getMessage().contains("REF/ALT"));
        opts.put("target",vcf("unphased","T",typed(80,"G","0/1")).toString());
        assertTrue(assertThrows(java.io.IOException.class,() -> Impute5Original.execute(opts,
                Files.createDirectory(temp.resolve("unphased")),new LinkedHashMap<>(),new ArrayList<>(),launcher))
                .getMessage().contains("phased"));
        opts.put("buffer-region","X");
        assertTrue(assertThrows(java.io.IOException.class,() -> Impute5Original.execute(opts,
                Files.createDirectory(temp.resolve("bounds")),new LinkedHashMap<>(),new ArrayList<>(),launcher))
                .getMessage().contains("buffer"));
    }

    @Test void malformedPosteriorsWrongSampleAndEmptyOutputRejected() throws Exception {
        var core = Impute5Original.Region.parse("22");
        for (var item : List.of(output(120,"C","-0.1,1","0,1,0"),output(120,"C","0.8","0,1,0"),
                output(120,"C","0,1","0.5,0.5,0.5"),"")) {
            var f = vcf("bad"+Math.abs(item.hashCode()),"T",item);
            assertThrows(java.io.IOException.class,() -> Impute5Original.inspect(f,List.of("T"),core,null,true,true,new LinkedHashMap<>()));
        }
        var other = vcf("other","unrelated",output(120,"C","0,1","0,1,0"));
        assertThrows(java.io.IOException.class,() -> Impute5Original.inspect(other,List.of("T"),core,null,true,true,new LinkedHashMap<>()));
    }

    @Test void missingRuntimePublishesSkipAndExistingDestinationIsUntouched() throws Exception {
        Path dir = temp.resolve("status");
        try (var messages = new PrintStream(new ByteArrayOutputStream())) {
            String[] args = {"impute-original", "--out",dir.toString()};
            assertEquals(3,Impute5Cli.run(args,messages,messages));
            assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("--executable"));
            assertEquals(2,Impute5Cli.run(args,messages,messages));
            assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("skipped"));
        }
    }
}
