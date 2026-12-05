/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class VarDictCliTest {
    @TempDir Path temp;

    private static VarDictCli.Settings settings(String mode, String... extra) {
        Map<String,String> opts = new HashMap<>(Map.of("mode", mode, "sample", "Tumor"));
        for (int i = 0; i < extra.length; i += 2) opts.put(extra[i], extra[i + 1]);
        return VarDictCli.Settings.parse(opts);
    }

    @Test void pairedUsesPairedFisherAndOrderedSamples() {
        var config = settings("paired", "normal-bam", "normal.bam", "normal-sample", "Normal");
        var command = config.caller(temp, Path.of("tumor.bam"), Path.of("normal.bam"), Path.of("ref.fa"), Path.of("targets.bed"));
        assertEquals("tumor.bam|normal.bam", command.get(command.indexOf("-b") + 1));
        assertEquals("Tumor", command.get(command.indexOf("-N") + 1));
        assertTrue(config.statistics("Rscript", temp).get(1).endsWith("testsomatic.R"));
        assertEquals(List.of("perl", temp.resolve("var2vcf_paired.pl").toString(), "-N", "Tumor|Normal", "-f", "0.01"),
                config.converter("perl", temp));
    }

    @Test void ampliconUsesSingleSampleStatisticsAndOverlapDefaults() {
        var config = settings("amplicon");
        var command = config.caller(temp, Path.of("source.bam"), null, Path.of("ref.fa"), Path.of("amplicons.bed"));
        assertEquals("10:0.95", command.get(command.indexOf("-a") + 1));
        assertTrue(config.statistics("Rscript",temp).get(1).endsWith("teststrandbias.R"));
        assertTrue(config.converter("perl",temp).contains("-E"));
    }

    @Test void p036CallerAndConverterUseDifferentExactThresholds() {
        var config = settings("single","profile","p036","threads","3");
        var caller = config.caller(temp, Path.of("a.bam"), null, Path.of("ref.fa"), Path.of("t.bed"));
        assertEquals(List.of("-f","0.000000000000001","-z","-c","1","-S","2","-E","3","-g","4","-p","-P","0",
                "-Q","10","-r","1","-m","9999","-th","3","t.bed"), caller.subList(caller.indexOf("-f"),caller.size()));
        assertEquals("Tumor.vardict.vcf.raw.gz",config.statistics("Rscript",temp).get(2));
        var converter = config.converter("perl",temp);
        assertEquals(List.of("-E","-f","0.0000000000000001","-r","1","-m","10","-p","1","-Q","10","-d","1","-v","1","-P","0"),
                converter.subList(4,converter.size()));
    }

    @Test void rejectsContradictoryOptionsAndReservedSampleSeparators() {
        assertThrows(IllegalArgumentException.class, () -> settings("single","profile","p036","min-af","0.1"));
        assertThrows(IllegalArgumentException.class, () -> settings("paired","profile","p036"));
        assertThrows(IllegalArgumentException.class, () -> settings("amplicon","normal-bam","n.bam"));
        assertThrows(IllegalArgumentException.class, () -> settings("paired","normal-sample","Tumor","normal-bam","n.bam"));
        assertThrows(IllegalArgumentException.class, () -> settings("paired","normal-sample","N"));
        assertThrows(IllegalArgumentException.class, () -> settings("single","sample","A|B"));
        assertThrows(IllegalArgumentException.class, () -> settings("single","min-af","NaN"));
    }

    @Test void validatesBedConventionsAndInsertBounds() throws Exception {
        var lengths = Map.of("chr1",100);
        Path file = temp.resolve("targets.bed");
        Files.writeString(file,"# header\nchr1\t0\t100\tT\n");
        assertEquals(1L,VarDictFiles.bed(file,false,lengths).intervals());
        assertThrows(IOException.class, () -> VarDictFiles.bed(file,true,lengths));
        Files.writeString(file,"chr1\t0\t100\tT\t0\t+\t1\t100\n");
        assertEquals(Set.of("chr1"),VarDictFiles.bed(file,true,lengths).contigs());
        assertThrows(IOException.class, () -> VarDictFiles.bed(file,false,lengths));
        for (String line : List.of("chr1\t1\t6\tT\t0\t+\t0\t3","chr1\t1\t6\tT\t0\t+\t2\t2","chr2\t1\t6\tT\t0\t+\t2\t3")) {
            Files.writeString(file,line+"\n");
            assertThrows(IOException.class, () -> VarDictFiles.bed(file,true,lengths));
        }
    }

    @Test void acceptsEmptyVcfAndValidCallsRejectsDamagedRecords() throws Exception {
        Path vcf = temp.resolve("calls.vcf");
        String header = "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTumor\n";
        Files.writeString(vcf,header);
        assertEquals(0,VarDictFiles.validateVcf(vcf,List.of("Tumor"),Map.of("chr1",10)));
        String record = "chr1\t3\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n";
        Files.writeString(vcf,header+record);
        assertEquals(1,VarDictFiles.validateVcf(vcf,List.of("Tumor"),Map.of("chr1",10)));
        assertThrows(IOException.class, () -> VarDictFiles.validateVcf(vcf,List.of("Normal"),Map.of("chr1",10)));
        assertThrows(IOException.class, () -> VarDictFiles.validateVcf(vcf,List.of("Tumor"),Map.of("chr1",2)));
        Files.writeString(vcf,header+record+"incomplete\n");
        assertThrows(IOException.class, () -> VarDictFiles.validateVcf(vcf,List.of("Tumor"),Map.of("chr1",10)));
    }

    @Test void missingInputsHaveActionableSkipWithoutVcfAndNoOverwrite() throws Exception {
        Path dest = temp.resolve("result");
        String[] opts = {"call","--out",dest.toString(),"--mode","single","--sample","T","--bed",temp.resolve("missing.bed").toString(),
                "--bam","a.bam","--reference","r.fa"};
        try (var output = new PrintStream(OutputStream.nullOutputStream())) {
            assertEquals(3,VarDictCli.run(opts,output,output));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("Supply a readable --bed"));
            assertFalse(Files.exists(dest.resolve("results")));
            assertEquals(2,VarDictCli.run(opts,output,output));
            assertTrue(Files.isRegularFile(dest.resolve("WARNINGS.md")));
        }
    }

    @Test void missingProgramIsSkippedAndMalformedStageCannotPublish() throws Exception {
        Path file = temp.resolve("source");
        Files.writeString(file,"dummy");
        assertThrows(VarDictFiles.Missing.class, () -> VarDictRelease.program(temp.resolve("missing-exe").toString()));
        assertThrows(VarDictFiles.Missing.class, () -> VarDictRelease.stage(List.of(temp.resolve("missing-exe").toString()),
                temp,file,temp.resolve("out"),temp.resolve("err"),5,new ArrayList<>()));
        assertThrows(VarDictFiles.Missing.class, () -> VarDictRelease.check(temp.resolve("missing")));
    }

    @Test void intermediateIdentitiesCoverExactBytesAndLastUnterminatedRow() throws Exception {
        Path file = Files.createFile(temp.resolve("table.tsv"));
        for (String text : List.of("", "a\tb\n", "x\ty\nsecond", "row\r\n")) {
            Files.writeString(file, text);
            var identity = VarDictCli.inspectTable(file);
            assertEquals(text.lines().count(), identity.rows());
            assertEquals(FollowupSupport.hash(file), identity.sha256());
        }
    }

    @Test void acceptsOnlyIdenticalAlternativeBamIndices() throws Exception {
        Path bam=Files.createFile(temp.resolve("x.bam"));
        Path one=temp.resolve("x.bai");
        Files.writeString(one,"a");
        Files.writeString(temp.resolve("x.bam.bai"),"a");
        assertEquals(one,VarDictFiles.Alignment.from(bam).index());
        Files.writeString(one,"b");
        assertThrows(IOException.class, () -> VarDictFiles.Alignment.from(bam));
    }
}
