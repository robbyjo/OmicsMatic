/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

final class T1kCliTest {
    @TempDir Path temp;
    private Path dest() { return temp.resolve("result"); }
    private Path file(String name, String data) throws IOException {
        return Files.writeString(temp.resolve(name),data);
    }
    private String read(String name) throws IOException {
        return Files.readString(dest().resolve(name));
    }
    private String invoke(int expected, String... args) {
        var bytes=new ByteArrayOutputStream();
        try (var output=new PrintStream(bytes)) {
            assertEquals(expected,T1kCli.run(args,output,output),bytes::toString);
        }
        return bytes.toString();
    }
    private void convert(int status, String row, String allele, String sample) throws IOException {
        invoke(status,"convert","--genotype",file("genotype file.tsv",row).toString(),
                "--allele",file("representative.tsv",allele).toString(),"--sample",sample,"--out",dest().toString());
    }

    @Test void helpAdvertisesInstallAndNativeModes() {
        String usage=invoke(0,"--help");
        assertTrue(usage.contains("t1k run"));
        assertTrue(usage.contains("t1k evaluate"));
        assertTrue(usage.contains("install_t1k.py"));
        assertTrue(usage.contains("SKIP3"));
        assertTrue(usage.contains("FAIL2"));
    }

    @Test void noRuntimeLeavesSkipAndNoCalls() throws IOException {
        assertTrue(invoke(3,"run","--runtime",temp.resolve("absent").toString(),"--out",dest().toString()).contains("SKIP3"));
        assertTrue(read("analysis-status.json").contains("skipped"));
        assertTrue(read("WARNINGS.md").contains("install_t1k.py"));
        assertFalse(Files.exists(dest().resolve("calls.tsv")));
    }

    @Test void missingRepresentativeTableSkips() throws IOException {
        invoke(3,"convert","--genotype",file("data","").toString(),"--sample","test","--out",dest().toString());
        assertTrue(read("WARNINGS.md").contains("--allele"));
    }

    @Test void convertsWithExactComparisonAndProvenance() throws IOException {
        convert(0,"KIR2DL1\t1\tKIR2DL1*001,KIR2DL1*002\t36.702270\t26\t.\t0\t-1\t\n",
                "KIR2DL1*0010101 26\n","DEMO");
        assertEquals("gene\tsample\talleles\nKIR2DL1\tDEMO\t0010101|002 26\t<MISSING> -1\n",read("predictions.tsv"));
        assertTrue(read("WARNINGS.md").contains("MISSING SLOTS"));
        assertTrue(read("WARNINGS.md").contains("AMBIGUITY"));
        assertTrue(read("manifest.yaml").contains("positive_slots: 1"));
        assertTrue(read("manifest.yaml").contains("input_sha256:"));
        assertTrue(read("manifest.yaml").contains("output_sha256:"));
        assertTrue(read("analysis-status.json").contains("completed"));
    }

    @Test void lowQualityCallsRetainedButNotCountedAsUsable() throws IOException {
        convert(0,"HLA-A\t1\tHLA-A*01:01\t1.1\t0\t.\t0\t-1\n","","DEMO");
        assertTrue(read("analysis-status.json").contains("no_result"));
        assertTrue(read("WARNINGS.md").contains("ZERO QUALITY"));
        assertTrue(read("WARNINGS.md").contains("NO_RESULT"));
        assertTrue(read("calls.tsv").contains("zero_quality"));
    }

    @Test void malformedInputLeavesNoResults() throws IOException {
        convert(2,"HLA-A\t1\tHLA-A*01:01\t1.1\t60\t.\t0\t-1\nbroken\n","","DEMO");
        assertTrue(read("analysis-status.json").contains("failed"));
        assertFalse(Files.exists(dest().resolve("predictions.tsv")));
        assertFalse(Files.exists(dest().resolve("calls.tsv")));
    }

    @Test void rejectsSampleSeparators() throws IOException {
        convert(2,"HLA-A\t0\t.\t0\t-1\t.\t0\t-1\n","","a\tb");
        assertTrue(read("WARNINGS.md").contains("--sample"));
    }

    @Test void leavesExistingFilesAlone() throws IOException {
        Files.createDirectory(dest());
        Files.writeString(dest().resolve("summary.tsv"),"existing");
        invoke(2,"evaluate","--out",dest().toString());
        assertEquals("existing",read("summary.tsv"));
    }

    @Test void nativeEvaluationDistinguishesUnobservedFromAbsent() throws IOException {
        Path table=file("input.tsv","gene\tsample\tbase\tpred\tqual\taccuracy\tbase_length\tavail\n"
                +"HLA-A\ta\t01:01\t<INPUT_MISSING>\t0\t0\tnan\tNA\n"
                +"KIR2DL1\tb\t<MISSING>\t<MISSING>\t-1\t0\tnan\tNA\n");
        invoke(0,"evaluate","--table",table.toString(),"--out",dest().toString());
        assertTrue(read("summary.tsv").contains("KIR\t1\t1\t"));
        assertTrue(read("manifest.yaml").contains("retained_rows: 1"));
        assertTrue(read("WARNINGS.md").contains("Excluded 1"));
    }

    @Test void hlaUsesExplicitDelimiterAndResolution() {
        var hla=T1kRuntime.arguments("hla");
        assertTrue(hla.subList(hla.size()-5,hla.size()).equals(List.of("hla-wgs","--alleleDigitUnits","15","--alleleDelimiter",":")));
        var kir=T1kRuntime.arguments("kir");
        assertEquals("kir-wgs",kir.get(kir.size()-1));
        assertFalse(kir.contains("--alleleDelimiter"));
        assertThrows(IllegalArgumentException.class,()->T1kRuntime.arguments("other"));
    }

    @Test void referenceGenesAndPanelsMustAgree() throws IOException {
        Path fasta=file("good",">HLA-A*01:01 2 0 1 3 4\nACTGN\n>HLA-A*02:01 1 0 3\nACTG\n");
        assertEquals(java.util.Set.of("HLA-A"),T1kRuntime.reference(fasta,"hla"));
        assertThrows(IOException.class,()->T1kRuntime.reference(fasta,"kir"));
        assertThrows(IllegalArgumentException.class,()->T1kRuntime.reference(fasta,"unknown"));
    }

    @ParameterizedTest
    @ValueSource(strings={"",">HLA-A*01:01\nACTG\n",">HLA-A*01:01 1 0 4\nACTG\n",">HLA-A*01:01 1 2 1\nACTG\n",
            ">HLA-A*01:01 1 0 3\nACTG\n>HLA-A*01:01 1 0 3\nACTG\n",">HLA-A*01:01 2 0 2 2 3\nACTG\n",
            ">HLA-A*01:01 1 0 3\nACTY\n",">HLA-A*01:01 3 0 1 2 3\nACTG\n"})
    void badIndexDoesNotReachUpstream(String data) throws IOException {
        Path fasta=file("bad",data);
        assertThrows(IOException.class,()->T1kRuntime.reference(fasta,"hla"));
    }
}
