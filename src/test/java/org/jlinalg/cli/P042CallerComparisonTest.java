/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class P042CallerComparisonTest {
    @TempDir Path root;
    Path m,s,out;
    private static final String HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final String MEASURE = "pair\tchrom\tpos\tref\talt\tcaller\tmq\ttumor_vaf\tpanel_af\n";
    private static final String M = "A\t1\t100\tA\tC\tMutect2\t15\t0.05\t0.01\n";
    private static final String S = "A\t1\t100\tA\tC\tStrelka2\t15\t0.05000000000000001\t0.01\n";
    private static final String MUT = "1\t100\t.\tA\tC\t.\tlow\tMQ=4\tAD:AF\t12,2:0.050\t88,1:.\n";
    private static final String SNV = "1\t100\t.\tA\tC\t.\tPASS\tMQ=52\tAU:CU:GU:TU\t30,31:0,2:0,0:0,0\t20,21:3,6:0,0:0,0\n";
    private static final String INDEL = "1\t100\t.\tAT\tA\t.\t.\t.\tTAR:TIR\t30,33:0,1\t19,29:2,4\n";

    @BeforeEach void setup() throws IOException {
        m=Files.writeString(root.resolve("M"),HEADER+"TUMOR\tNORMAL\n"+MUT
                +"1\t200\t.\tA\tT\t.\tPASS\t.\tAD:AF\t10,1:0.01\t88,0:.\n");
        s=Files.writeString(root.resolve("S"),HEADER+"NORMAL\tTUMOR\n"+SNV
                +"1\t100\t.\tA\tG\t.\tLowEVS\t.\tGU\t0,0\t4,6\n");
        out=root.resolve("result");
    }

    private String run(int code, String... options) throws Exception {
        var args=new ArrayList<>(List.of("compare","--pair","A","--assembly","GRCh38","--mutect2",m.toString(),
                "--strelka",s.toString(),"--out",out.toString()));
        args.addAll(List.of(options));
        var text=new ByteArrayOutputStream();
        try (var stream=new PrintStream(text)) {
            assertEquals(code,P042SomaticQcCli.run(args.toArray(String[]::new),stream,stream),text::toString);
        }
        String warnings=Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        if(code!=0) {
            assertTrue(warnings.contains(code==2?"FAIL2":"SKIP3"));
            try (var entries=Files.list(out)) {
                assertEquals(Set.of("analysis-status.json","WARNINGS.md","manifest.yaml"),
                        Set.copyOf(entries.map(p -> p.getFileName().toString()).toList()));
            }
        }
        return warnings;
    }
    private void measure(int code,String body) throws Exception {
        Path metrics=Files.writeString(root.resolve("measure"),MEASURE+body);
        run(code,"--metrics",metrics.toString());
    }
    private List<String> lines(String name) throws IOException {
        return Files.readAllLines(out.resolve(name+".tsv"));
    }

    @Test void literalKeysKeepDistinctAltsAndSeparateFilterFromDecision() throws Exception {
        measure(0,M+S);
        assertEquals(List.of("A\t1\t100\tA\tC\tBOTH\tlow\tPASS\tPASS\tFAIL",
                "A\t1\t100\tA\tG\tSTRELKA2_ONLY\t-\tLowEVS\t-\tUNASSESSABLE",
                "A\t1\t200\tA\tT\tMUTECT2_ONLY\tPASS\t-\tFAIL\t-"),lines("comparison").subList(1,4));
        assertEquals(List.of("Mutect2\t2\t1\t1\t1\t0","Strelka2\t2\t1\t0\t1\t1"),lines("summary").subList(1,3));
        assertEquals(Set.of("PASS\tFAIL\t1","-\tUNASSESSABLE\t1","FAIL\t-\t1"),
                Set.copyOf(lines("concordance").subList(1,4)));
        String details=lines("decisions").get(3);
        assertTrue(details.contains("Strelka2\tPASS\t3\t0\t15\t0.05000000000000001\t0.01"));
        assertTrue(details.endsWith("\tPASS\tPASS\tPASS\tFAIL\tPASS\tFAIL"));
    }
    @Test void siteMqAndAlleleCountsAreNotImputedMetrics() throws Exception {
        String warnings=run(0);
        assertTrue(warnings.contains("CancerVision") && warnings.contains("0.05") && warnings.contains("Missing"));
        assertTrue(lines("decisions").get(3).contains("\t3\t0\t-\t-\t-\tPASS\tPASS\tUNASSESSABLE"));
        assertTrue(lines("decisions").get(2).endsWith("\tFAIL"));
        assertTrue(lines("comparison").get(1).endsWith("\tUNASSESSABLE\tUNASSESSABLE"));
        String meta=Files.readString(out.resolve("manifest.yaml"));
        assertTrue(meta.contains(FollowupSupport.hash(s)) && meta.contains(FollowupSupport.hash(m)));
    }
    @Test void splitIndelStreamMatchesCombined() throws Exception {
        Path extra=Files.writeString(root.resolve("extra"),HEADER+"NORMAL\tTUMOR\n"+INDEL);
        run(0,"--strelka-indels",extra.toString());
        var joined=lines("comparison");
        assertTrue(joined.contains("A\t1\t100\tAT\tA\tSTRELKA2_ONLY\t-\t.\t-\tUNASSESSABLE"));
        out=root.resolve("combined");
        Files.writeString(s,INDEL,StandardOpenOption.APPEND);
        run(0);
        assertEquals(joined,lines("comparison"));
    }
    @Test void allFourSampleNamesAreConfigurable() throws Exception {
        Files.writeString(m,Files.readString(m).replace("TUMOR\tNORMAL","case1\tctrl1"));
        Files.writeString(s,Files.readString(s).replace("NORMAL\tTUMOR","ctrl2\tcase2"));
        run(0,"--mutect-tumor","case1","--mutect-normal","ctrl1","--strelka-tumor","case2","--strelka-normal","ctrl2");
        assertTrue(lines("comparison").get(1).contains("\tBOTH\t"));
    }
    @Test void noChromosomeAliasing() throws Exception {
        Files.writeString(s,Files.readString(s).replace("\n1\t","\nchr1\t"));
        assertTrue(run(0).contains("NO_RESULT"));
        assertEquals(5,lines("comparison").size());
    }
    @Test void reversedCanonicalSampleRolesFail() throws Exception {
        run(2,"--mutect-tumor","NORMAL","--mutect-normal","TUMOR");
    }
    @Test void swappedSourcesFailEvenWithMatchingSampleNames() throws Exception {
        Path tmp=m;
        m=s;
        s=tmp;
        run(2);
    }
    @Test void inconsistentSourceDeclarationFails() throws Exception {
        Files.writeString(s,Files.readString(s).replace("#CHROM","##source=Mutect2\n#CHROM"));
        run(2);
    }
    @Test void wrongRoles() throws Exception { run(2,"--mutect-normal","OTHER"); }
    @Test void duplicateMeasurements() throws Exception { measure(2,M+M); }
    @Test void measurementsFromWrongPair() throws Exception { measure(2,M.replace("A\t1\t","B\t1\t")); }
    @Test void unknownAlleleDiscardsPartialResults() throws Exception { measure(2,M+S.replace("100","999")); }
    @Test void inconsistentTumorAf() throws Exception { measure(2,M.replace("0.05","0.050000000000000001")); }
    @Test void invalidPanelFraction() throws Exception { measure(2,M.replace("0.01","1.01")); }
    @Test void missingStrelkaInput() throws Exception { Files.delete(s); run(3); }
    @Test void missingMeasurementsFile() throws Exception { run(3,"--metrics",root.resolve("absent").toString()); }
    @Test void duplicateFileAsOtherCaller() throws Exception { Files.copy(m,s,StandardCopyOption.REPLACE_EXISTING); run(2); }
    @Test void lateMalformedVariantLeavesNoTables() throws Exception {
        Files.writeString(s,"partial\n",StandardOpenOption.APPEND);
        run(2);
    }
}
